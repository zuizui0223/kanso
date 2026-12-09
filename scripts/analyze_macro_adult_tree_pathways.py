"""Raw FIA adult biomass pathways on fixed archived adjacent intervals."""
import argparse, hashlib, json, math, traceback, zipfile
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT=Path("build/adult_pathways")
STATES="ME NY MI WI OH PA MO KY NC GA AL SC".split()
BASE="https://apps.fs.usda.gov/fia/datamart/CSV/"
FAC=.00045359237*2.47105381467
COLS={
"PLOT":["CN","PREV_PLT_CN","STATECD","UNITCD","COUNTYCD","PLOT","MEASYEAR","MEASMON","PLOT_STATUS_CD","DESIGNCD"],
"COND":["PLT_CN","COND_STATUS_CD","CONDPROP_UNADJ","MICRPROP_UNADJ","SUBPPROP_UNADJ","TRTCD1","TRTCD2","TRTCD3"],
"SUBPLOT":["PLT_CN","SUBP","SUBP_STATUS_CD"],
"TREE":["CN","PLT_CN","PREV_TRE_CN","SUBP","STATUSCD","SPCD","DIA","TPA_UNADJ","DRYBIO_AG","RECONCILECD","PREV_STATUS_CD"]}
IDS={"CN","PREV_PLT_CN","PLT_CN","PREV_TRE_CN","STATECD","UNITCD","COUNTYCD","PLOT","SPCD"}
COMP=["N","S","R","M","R_link","R_new","M_small","M_large"]
def write(path,d):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(2**20),b""):h.update(b)
    return h.hexdigest()
def prepare():
    import analyze_macro_demographic_compensation as m
    p=next(Path("build/prior_macro").rglob("linked_interval_pairs.csv"))
    a=pd.read_csv(p,dtype={"pltID":str,"early_cn":str,"late_cn":str,"province":str,"cell":str})
    d=m.source().set_index("PLT_CN")
    assert len(a)==43810
    e=d.loc[a.early_cn].reset_index(drop=True);l=d.loc[a.late_cn].reset_index(drop=True)
    assert np.array_equal(e.PREV_PLT_CN.isna(),np.zeros(len(e),bool))
    assert np.array_equal(l.PREV_PLT_CN.to_numpy(),a.early_cn.to_numpy())
    assert np.array_equal(e.pltID.to_numpy(),a.pltID.to_numpy())
    a["t0"]=e.PREV_PLT_CN.to_numpy();a["date0"]=e.MEASTIME_t1.to_numpy();a["date1"]=e.MEASTIME_t2.to_numpy();a["date2"]=l.MEASTIME_t2.to_numpy()
    a["dt01"]=e.REMPER.to_numpy();a["dt12"]=l.REMPER.to_numpy()
    assert not a.duplicated(["early_cn","late_cn"]).any()
    ROOT.mkdir(parents=True,exist_ok=True);a.to_csv(ROOT/"fixed_pairs.csv",index=False)
    write(ROOT/"prep.json",{"rows":len(a),"prior_pair_sha256":sha(p),"fixed_pair_sha256":sha(ROOT/"fixed_pairs.csv"),"source":m.OUT["fia_receipt"]})
    print("PREP",len(a),flush=True)
def fetch(st,table,out):
    path=out/f"{st}_{table}.zip";url=BASE+path.name
    with requests.get(url,stream=True,timeout=(30,180),headers={"User-Agent":"kanso research data provenance/1.0"}) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for b in r.iter_content(2**20):f.write(b)
    with zipfile.ZipFile(path) as z:
        assert len([x for x in z.namelist() if Path(x).name.upper()==f"{st}_{table}.CSV"])==1
    return {"url":url,"bytes":path.stat().st_size,"sha256":sha(path)}
def read(st,table,out,keep=None):
    with zipfile.ZipFile(out/f"{st}_{table}.zip") as z:
        n=next(x for x in z.namelist() if Path(x).name.upper()==f"{st}_{table}.CSV")
        with z.open(n) as f:
            kw=dict(usecols=COLS[table],dtype={c:"string" for c in COLS[table] if c in IDS},low_memory=False)
            if keep is None:return pd.read_csv(f,**kw)
            pieces=[]
            for d in pd.read_csv(f,chunksize=100000,**kw):
                d=d[d.PLT_CN.isin(keep)]
                if len(d):pieces.append(d)
            return pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame(columns=COLS[table])
def missing(x):return bool(pd.isna(x))
def finite(x):return not missing(x) and math.isfinite(float(x))
def status(x,n):return not missing(x) and x==n
def close(x,v,tol=.02):return finite(x) and abs(float(x)-v)<=tol
def live(x):return status(x.STATUSCD,1)
def adult(x):return live(x) and finite(x.DIA) and x.DIA>=5
def sap(x):return live(x) and finite(x.DIA) and 1<=x.DIA<5 and close(x.TPA_UNADJ,74.965282)
def valid_adult(x):return adult(x) and close(x.TPA_UNADJ,6.018046) and finite(x.DRYBIO_AG) and x.DRYBIO_AG>=0 and not missing(x.SPCD) and x.SUBP in (1,2,3,4)
def mass(x):return float(x.DRYBIO_AG)*float(x.TPA_UNADJ)*FAC
def same(x,y):return not missing(x.SPCD) and not missing(y.SPCD) and x.SPCD==y.SPCD and not missing(x.SUBP) and x.SUBP==y.SUBP
def prior_live(x):return missing(x.PREV_STATUS_CD) or x.PREV_STATUS_CD==1
def ordinary(x):return missing(x.RECONCILECD) or x.RECONCILECD in (0,1,2)
def interval(old,new,dt):
    if any(missing(x.CN) or missing(x.STATUSCD) or (live(x) and not finite(x.DIA)) for x in old+new):return None,"missing_tree_identity_or_diameter"
    oldmap={x.CN:x for x in old};newmap={x.CN:x for x in new}
    if len(oldmap)!=len(old) or len(newmap)!=len(new):return None,"duplicate_tree_cn"
    a=[x for x in old if adult(x)];b=[x for x in new if adult(x)]
    if not a or not b:return None,"empty_adult_stock"
    if not all(valid_adult(x) for x in a+b):return None,"invalid_adult_biomass_or_design"
    links=defaultdict(list)
    for y in new:
        if not missing(y.PREV_TRE_CN):links[y.PREV_TRE_CN].append(y)
    surv=set();S=M=Ms=Ml=0.
    for x in a:
        z=links.get(x.CN,[])
        if len(z)!=1:return None,"baseline_adult_unresolved"
        y=z[0]
        if not same(x,y) or not ordinary(y) or not prior_live(y):return None,"baseline_link_identity"
        if adult(y):
            S+=mass(y)-mass(x);surv.add(y.CN)
        elif status(y.STATUSCD,2):
            m=mass(x);M+=m
            if x.DIA<10:Ms+=m
            else:Ml+=m
        elif status(y.STATUSCD,3):return None,"adult_harvest"
        else:return None,"adult_exit_or_unknown"
    Rl=Rn=0.
    for y in b:
        if y.CN in surv:continue
        if missing(y.PREV_TRE_CN):
            if not (not missing(y.RECONCILECD) and y.RECONCILECD in (1,2) and (missing(y.PREV_STATUS_CD) or y.PREV_STATUS_CD==0)):
                return None,"unverified_new_adult"
            Rn+=mass(y)
        else:
            x=oldmap.get(y.PREV_TRE_CN)
            if x is None or len(links[y.PREV_TRE_CN])!=1 or not sap(x) or not same(x,y) or not ordinary(y) or not prior_live(y):
                return None,"unverified_adult_promotion"
            Rl+=mass(y)
    B0=sum(mass(x) for x in a);B1=sum(mass(x) for x in b)
    N=B1-B0;R=Rl+Rn
    err=abs(N-S-R+M)
    if err>1e-7:raise ValueError(("stock identity failure",err))
    q=np.array([N,S,R,M,Rl,Rn,Ms,Ml])/dt
    return dict(zip(COMP,q.tolist()))|{"B0":B0,"B1":B1,"identity_error":err,"adults0":len(a),"adults1":len(b)},"ok"
def state(st):
    out=ROOT/st;out.mkdir(parents=True,exist_ok=True)
    audit={"state":st,"status":"unresolved","sources":{}}
    try:
        a=pd.read_csv(next(Path("build/fixed_input").rglob("fixed_pairs.csv")),dtype={k:str for k in ["pltID","early_cn","late_cn","t0","province","cell"]})
        # Freeze raw current snapshot before reading outcomes.
        with ThreadPoolExecutor(max_workers=4) as ex:
            for t,rec in zip(COLS,ex.map(lambda t:fetch(st,t,out),COLS)):audit["sources"][t]=rec
        write(out/"audit.json",audit)
        p=read(st,"PLOT",out)
        assert p.CN.notna().all() and not p.CN.duplicated().any()
        a=a[a.early_cn.isin(p.CN)&a.late_cn.isin(p.CN)].copy()
        audit["prior_pairs_in_state"]=len(a)
        p=p[p.CN.isin(set(a.t0)|set(a.early_cn)|set(a.late_cn))].copy()
        p=p[p.PLOT_STATUS_CD.eq(1)&p.DESIGNCD.eq(1)&p.MEASYEAR.notna()&p.MEASMON.between(1,12)&p[["STATECD","UNITCD","COUNTYCD","PLOT"]].notna().all(axis=1)].copy()
        p["date"]=p.MEASYEAR+(p.MEASMON-.5)/12
        p["physical"]=p[["STATECD","UNITCD","COUNTYCD","PLOT"]].astype(str).agg("|".join,axis=1)
        keep=set(p.CN)
        c=read(st,"COND",out,keep)
        c["ok"]=c.COND_STATUS_CD.eq(1)&np.isclose(c.CONDPROP_UNADJ,1,atol=1e-6)&np.isclose(c.MICRPROP_UNADJ,1,atol=1e-6)&np.isclose(c.SUBPPROP_UNADJ,1,atol=1e-6)&c[["TRTCD1","TRTCD2","TRTCD3"]].fillna(0).eq(0).all(axis=1)
        c=c.groupby("PLT_CN").ok.agg(["size","all"])
        sub=read(st,"SUBPLOT",out,keep);sub=sub[sub.SUBP.isin([1,2,3,4])].copy()
        sub["ok"]=sub.SUBP_STATUS_CD.eq(1)
        sub=sub.groupby("PLT_CN").agg(n=("SUBP","size"),k=("SUBP","nunique"),ok=("ok","all"))
        p=p[p.CN.isin(c[(c["size"]==1)&c["all"]].index)&p.CN.isin(sub[(sub.n==4)&(sub.k==4)&sub.ok].index)]
        a=a[a.t0.isin(p.CN)&a.early_cn.isin(p.CN)&a.late_cn.isin(p.CN)].copy()
        audit["complete_design_pairs"]=len(a)
        pm=p.set_index("CN")
        if len(a):
            p0=pm.loc[a.t0];p1=pm.loc[a.early_cn];p2=pm.loc[a.late_cn]
            ok=(p1.PREV_PLT_CN.fillna("").to_numpy()==a.t0.to_numpy())&(p2.PREV_PLT_CN.fillna("").to_numpy()==a.early_cn.to_numpy())&(p0.physical.to_numpy()==p1.physical.to_numpy())&(p1.physical.to_numpy()==p2.physical.to_numpy())
            for i,q in enumerate([p0,p1,p2]):ok&=np.abs(q.date.to_numpy()-a[f"date{i}"].to_numpy())<=1e-5
            a=a[ok].copy()
        audit["exact_current_triplets"]=len(a)
        t=read(st,"TREE",out,set(a.t0)|set(a.early_cn)|set(a.late_cn))
        audit["tree_rows"]=len(t)
        groups={str(k):list(v.itertuples(index=False)) for k,v in t.groupby("PLT_CN",sort=False)}
        # Cache unique intervals; repeated pairs share intermediate census.
        cache={};reasons=Counter();rows=[];maxerr=0.
        for r in a.itertuples(index=False):
            records=[]
            for first,last,dt in [(r.t0,r.early_cn,r.dt01),(r.early_cn,r.late_cn,r.dt12)]:
                key=(first,last)
                if key not in cache:
                    cache[key]=interval(groups.get(first,[]),groups.get(last,[]),float(dt))
                v,why=cache[key];records.append(v)
                if v is None:reasons[why]+=1
            e,l=records
            if e is None or l is None:continue
            if abs(e["B1"]-l["B0"])>1e-7:raise ValueError("shared stock mismatch")
            maxerr=max(maxerr,e["identity_error"],l["identity_error"])
            q={"pltID":hashlib.sha256(("adult-pathways|"+r.pltID).encode()).hexdigest(),"pair":hashlib.sha256((r.early_cn+"|"+r.late_cn).encode()).hexdigest(),
                "province":r.province,"cell":r.cell,"state":st,"x":r.x,"duration":r.duration,"midgap":r.midgap}
            for k in COMP:q[k]=l[k]-e[k];q[k+"_early"]=e[k];q[k+"_late"]=l[k]
            for k in ["N","G","M","T"]:q["prior_"+k]=getattr(r,k)
            q["B0"]=e["B0"];q["B1"]=e["B1"];q["B2"]=l["B1"]
            rows.append(q)
        cols=["pltID","pair","province","cell","state","x","duration","midgap"]+[s for k in COMP for s in (k,k+"_early",k+"_late")]+["prior_N","prior_G","prior_M","prior_T","B0","B1","B2"]
        pd.DataFrame(rows,columns=cols).to_csv(out/"pairs.csv",index=False)
        audit.update(status="completed",complete_pairs=len(rows),unique_intervals=len(cache),failed_interval_occurrences=dict(reasons),identity_max_error=maxerr)
    except Exception as e:
        audit["error"]=repr(e);traceback.print_exc()
    write(out/"audit.json",audit)
    print("STATE_AUDIT",json.dumps(audit,allow_nan=False),flush=True)
def fit(p,rng):
    z=p[COMP+["prior_N","prior_G","prior_M","prior_T"]].to_numpy(float)
    fields=COMP+["prior_N","prior_G","prior_M","prior_T"]
    info={"pairs":len(p),"plots":int(p.pltID.nunique()),"cells":int(p.cell.nunique()),"increase":int((p.x>0).sum()),"decrease":int((p.x<0).sum()),"unchanged":int((p.x==0).sum()),"states":sorted(p.state.unique().tolist())}
    if info["plots"]<100 or info["cells"]<10 or min(info["increase"],info["decrease"])<20:return info|{"status":"insufficient_support"}
    if p.groupby("pltID").cell.nunique().max()!=1:return info|{"status":"ambiguous_plot_cells"}
    X=np.column_stack([np.ones(len(p)),p.x,p.duration,p.midgap])
    w=1/p.groupby("pltID").pltID.transform("size").to_numpy(float)
    cells,ci=np.unique(p.cell,return_inverse=True)
    A=[];B=[]
    for j in range(len(cells)):
        q=ci==j;A.append(X[q].T@(X[q]*w[q,None]));B.append(X[q].T@(z[q]*w[q,None]))
    A=np.stack(A);B=np.stack(B)
    def solve(a,b):
        if np.linalg.matrix_rank(a)<4:return None
        return np.linalg.solve(a,b)[1]
    point=solve(A.sum(0),B.sum(0))
    if point is None:return info|{"status":"rank_failure"}
    boots=[]
    for _ in range(1000):
        i=rng.integers(0,len(cells),len(cells));b=solve(A[i].sum(0),B[i].sum(0))
        if b is not None and np.isfinite(b).all():boots.append(b)
    if len(boots)<900:return info|{"status":"bootstrap_support_failure","valid_draws":len(boots)}
    D=np.array(boots)
    for v in [point[None,:],D]:
        assert np.max(np.abs(v[:,0]-v[:,1]-v[:,2]+v[:,3]))<1e-7
        assert np.max(np.abs(v[:,2]-v[:,4]-v[:,5]))<1e-7
        assert np.max(np.abs(v[:,3]-v[:,6]-v[:,7]))<1e-7
        assert np.max(np.abs(v[:,8]-v[:,9]+v[:,10]))<1e-7
    lo,hi=np.quantile(D,[.025,.975],axis=0)
    r=info|{"status":"estimated","valid_draws":len(D),"per_20pp":{k:{"estimate":float(point[i]),"lo":float(lo[i]),"hi":float(hi[i])} for i,k in enumerate(fields)}}
    prod=D[:,1]+D[:,2];mp=D[:,3]
    r["adult_production"]={"estimate":float(point[1]+point[2]),"interval":np.quantile(prod,[.025,.975]).tolist()}
    if np.quantile(prod,.025)>0 and lo[3]>0:
        valid=(prod>0)&(mp>0)
        if valid.sum()>=900:r["marginal_offset_ratio"]={"estimate":float((point[1]+point[2])/point[3]),"interval":np.quantile(prod[valid]/mp[valid],[.025,.975]).tolist()}
    return r
def aggregate():
    out=ROOT/"aggregate";out.mkdir(parents=True,exist_ok=True)
    paths=list(Path("build/state_outputs").rglob("audit.json"))
    audits=[json.loads(p.read_text()) for p in paths]
    present={a["state"] for a in audits};completed={a["state"] for a in audits if a["status"]=="completed"}
    tables=[pd.read_csv(p.parent/"pairs.csv",dtype={"pltID":str,"pair":str,"province":str,"cell":str}) for p in paths if (p.parent/"pairs.csv").exists() and p.parent.name in completed]
    # Some actions layouts place audit and csv at artifact root; use audit's own state.
    if not tables:
        tables=[pd.read_csv(p.parent/"pairs.csv",dtype={"pltID":str,"pair":str,"province":str,"cell":str}) for p in paths if (p.parent/"pairs.csv").exists() and json.loads(p.read_text())["status"]=="completed"]
    r={"schema":"kanso.adult_tree_pathways.v1","status":"unresolved","new_confirmatory_endpoints":0,"state_audits":audits,"missing_states":sorted(set(STATES)-present),"completed_states":sorted(completed)}
    if tables:
        d=pd.concat(tables,ignore_index=True)
        assert not d.pair.duplicated().any()
        r["support"]={"pairs":len(d),"plots":int(d.pltID.nunique()),"cells":int(d.cell.nunique()),"provinces":int(d.province.nunique())}
        rng=np.random.default_rng(28420261209)
        r["provinces"]={str(k):fit(p,rng) for k,p in d.groupby("province")}
        r["status"]="completed_exploratory" if any(v["status"]=="estimated" for v in r["provinces"].values()) else "insufficient_support"
        d.to_csv(out/"adult_pathway_pairs.csv",index=False)
    write(out/"summary.json",r);print("RESULT_JSON",json.dumps(r,allow_nan=False),flush=True)
def self_test():
    from types import SimpleNamespace as NS
    def t(c,prev,diam,bio,st=1,rec=None,ps=None):
        return NS(CN=c,PREV_TRE_CN=prev,DIA=diam,DRYBIO_AG=bio,STATUSCD=st,RECONCILECD=rec,PREV_STATUS_CD=ps,SPCD="100",SUBP=1,TPA_UNADJ=6.018046 if diam>=5 else 74.965282)
    old=[t("a",None,8,100),t("b",None,12,200),t("c",None,4,10)]
    new=[t("d","a",9,130,ps=1),t("e","b",12,200,2,ps=1),t("f","c",5,20,ps=1),t("g",None,5,15,rec=1)]
    r,why=interval(old,new,5)
    assert why=="ok" and r["R_link"]>0 and r["R_new"]>0 and r["M_large"]>0 and r["S"]>0 and abs(r["N"]-r["S"]-r["R"]+r["M"])<1e-9
    assert interval(old,new[:-3],5)[0] is None
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["prepare","state","aggregate"]);p.add_argument("--state",choices=STATES);a=p.parse_args()
    self_test()
    if a.mode=="prepare":prepare()
    elif a.mode=="state":state(a.state)
    else:aggregate()
