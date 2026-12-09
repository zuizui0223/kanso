"""Baseline size allocation, mass at risk and drought-associated biomass response."""
import argparse,hashlib,json,traceback,math
from pathlib import Path
import numpy as np
import pandas as pd
from analyze_macro_adult_tree_pathways import FAC,fetch,read,sha,write
ROOT=Path("build/size_structure")
STATES="AL KY ME MI MO NC NY OH PA SC WI".split()
IDT={k:str for k in ["pltID","early_cn","late_cn","t0","province","cell","pair","state"]}
def one(root,name): 
    p=list(Path(root).rglob(name))
    assert len(p)==1,(root,name,p)
    return p[0]
def fixed():
    a=pd.read_csv(one("build/fixed_input","fixed_pairs.csv"),dtype=IDT)
    assert len(a)==43810
    a["pair"]=[hashlib.sha256((x+"|"+y).encode()).hexdigest() for x,y in zip(a.early_cn,a.late_cn)]
    assert not a.pair.duplicated().any()
    return a
def adult():
    d=pd.read_csv(one("build/adult_input","adult_pathway_pairs.csv"),dtype=IDT)
    assert len(d)==5549 and d.pltID.nunique()==4840 and not d.pair.duplicated().any()
    return d
def wt(p):return 1/p.groupby("pltID").pltID.transform("size").to_numpy(float)
def wavg(p,k):return float(np.average(p[k],weights=wt(p)))
def summarize(p,fields):
    return {k:wavg(p,k) for k in fields} if len(p) else {}
def quant(a):return [float(x) for x in np.quantile(a,[.25,.5,.75])]
def support(p):
    return {"pairs":len(p),"plots":int(p.pltID.nunique()),"cells":int(p.cell.nunique()),"increase":int((p.x>0).sum()),"decrease":int((p.x<0).sum()),"unchanged":int((p.x==0).sum())}
def enough(s):return s["plots"]>=100 and s["cells"]>=10 and min(s["increase"],s["decrease"])>=20
def stats(point,draw):
    draw=np.asarray(draw);v=draw[np.isfinite(draw)]
    return {"estimate":float(point),"lo":float(np.quantile(v,.025)) if len(v)>=900 else None,"hi":float(np.quantile(v,.975)) if len(v)>=900 else None,"valid_draws":len(v)}
def make_design(p):
    f=p.f.to_numpy(float);b=np.log1p(p.B.to_numpy(float))
    fq,bq=quant(f),quant(b);fi=fq[2]-fq[0];bi=bq[2]-bq[0]
    meta={"fraction_quartiles":fq,"fraction_IQR":fi,"logstock_quartiles":bq,"logstock_IQR":bi}
    if fi<.02 or bi<.05:return None,meta
    f=(f-fq[1])/fi;b=(b-bq[1])/bi;x=p.x.to_numpy(float)
    X=np.column_stack([np.ones(len(p)),x,f,b,x*f,x*b,p.early_fraction/.2,(p.date0-2010)/10,p.duration,p.midgap])
    return X,meta
def model(d,fields,identities):
    cells=sorted(d.cell.unique());index={c:i for i,c in enumerate(cells)}
    rng=np.random.default_rng(28420261209)
    draws=rng.multinomial(len(cells),np.ones(len(cells))/len(cells),size=1000) if cells else np.empty((1000,0))
    ret={};points=[];boots=[];supported=set()
    def solve(A,H):
        if np.linalg.matrix_rank(A)<A.shape[0]:return None
        return np.linalg.solve(A,H)[[1,4,5]]
    for k,p in d.groupby("province"):
        info=support(p);info["status"]="insufficient_support";ret[str(k)]=info
        if not enough(info):continue
        if p.groupby("pltID").cell.nunique().max()!=1:info["status"]="ambiguous_plot_cells";continue
        X,meta=make_design(p);info.update(meta)
        if X is None:info["status"]="insufficient_modifier_variation";continue
        z=p[fields].to_numpy(float);w=wt(p);q=X.shape[1]
        local=sorted(p.cell.unique());ix=[index[c] for c in local]
        A=np.zeros((len(local),q,q));H=np.zeros((len(local),q,len(fields)))
        for i,c in enumerate(local):
            j=p.cell.to_numpy()==c;A[i]=X[j].T@(X[j]*w[j,None]);H[i]=X[j].T@(z[j]*w[j,None])
        point=solve(A.sum(0),H.sum(0))
        if point is None:info["status"]="rank_failure";continue
        check=np.linalg.lstsq(X*np.sqrt(w[:,None]),z*np.sqrt(w[:,None]),rcond=None)[0][[1,4,5]]
        assert np.allclose(point,check,rtol=1e-6,atol=1e-7)
        BA=np.einsum("ri,ijk->rjk",draws[:,ix],A);BH=np.einsum("ri,ijk->rjk",draws[:,ix],H)
        boot=np.full((1000,3,len(fields)),np.nan)
        for i in range(1000):
            bb=solve(BA[i],BH[i])
            if bb is not None:boot[i]=bb
        valid=np.isfinite(boot).all(axis=(1,2));n=int(valid.sum())
        info["valid_draws"]=n
        if n<900:info["status"]="bootstrap_support_failure";continue
        for a,b,c in identities:
            assert np.allclose(point[:,a],point[:,b]-point[:,c],atol=1e-7,rtol=1e-7)
            assert np.allclose(boot[valid,:,a],boot[valid,:,b]-boot[valid,:,c],atol=1e-6,rtol=1e-6)
        info.update(status="estimated",coefficients={name:{f:stats(point[i,j],boot[:,i,j]) for j,f in enumerate(fields)} for i,name in enumerate(["exposure_at_medians","size_fraction_interaction","stock_interaction"])})
        points.append(point);boots.append(boot);supported.update(local)
    overall={"status":"insufficient_support","provinces":len(points),"unique_cells":len(supported)}
    if len(points)>=4 and len(supported)>=30:
        pp=np.stack(points);bb=np.stack(boots);v=np.isfinite(bb).all(axis=(0,2,3))
        overall["valid_draws"]=int(v.sum())
        if v.sum()>=900:
            point=pp.mean(0);boot=bb[:,v].mean(0);loo=(pp.sum(0)-pp)/(len(pp)-1)
            overall.update(status="estimated",coefficients={name:{f:stats(point[i,j],boot[:,i,j])|{"leave_one_province_out_point_range":[float(loo[:,i,j].min()),float(loo[:,i,j].max())]} for j,f in enumerate(fields)} for i,name in enumerate(["exposure_at_medians","size_fraction_interaction","stock_interaction"])})
    return {"provinces":ret,"equal_province_summary":overall}
def macro():
    import analyze_macro_demographic_compensation as m
    import pyreadr
    a=fixed()
    base=m.source().set_index("PLT_CN")
    assert m.OUT["fia_receipt"]["sha256"]=="64a547269b46dd40704a64625302be4533558b9e7167a46bd147e5ace9228688"
    e=base.loc[a.early_cn].reset_index(drop=True);l=base.loc[a.late_cn].reset_index(drop=True)
    assert np.array_equal(e.pltID.to_numpy(),a.pltID.to_numpy())
    assert np.array_equal(l.PREV_PLT_CN.to_numpy(),a.early_cn.to_numpy())
    assert np.array_equal(e.PREV_PLT_CN.to_numpy(),a.t0.to_numpy())
    assert np.allclose(e.MEASTIME_t1,a.date0,rtol=0,atol=1e-7)
    for k in ["N","G","M","T"]:assert np.allclose(l[k]-e[k],a[k],atol=1e-10,rtol=1e-10),k
    q=pyreadr.read_r(str(m.O/"Growth.Rdata"))["G"][["PLT_CN","B_plt_t1_MgHa","B_plt_t1_g5_MgHa"]].copy()
    q["PLT_CN"]=q.PLT_CN.map(lambda v:str(int(v)) if isinstance(v,(int,float,np.integer,np.floating)) and np.isfinite(v) and v==int(v) and abs(v)<2**53 else str(v).strip())
    q=q[~q.PLT_CN.duplicated(keep=False)].set_index("PLT_CN")
    q=q.loc[a.early_cn].reset_index(drop=True)
    a["B"]=q.B_plt_t1_MgHa.to_numpy(float);a["f"]=q.B_plt_t1_g5_MgHa.to_numpy(float)/a.B
    assert np.allclose(a.B,e.B_plt_t1_MgHa,atol=1e-8,rtol=1e-12)
    keep=np.isfinite(a.f)&np.isfinite(a.B)&a.B.gt(0)&a.f.between(-1e-8,1+1e-8)
    d=a.loc[keep].copy();d["f"]=d.f.clip(0,1)
    out={"schema":"kanso.macro_size_allocation.v1","status":"exploratory","source":m.OUT["fia_receipt"],"original":support(a),"eligible":support(d),"excluded":int((~keep).sum()),"initial_fraction_quartiles":quant(d.f),"initial_stock_quartiles":quant(d.B),"mean_fraction_equal_plot":wavg(d,"f")}
    out.update(model(d,["N","G","M","T"],[(0,1,2)]))
    write(ROOT/"macro"/"summary.json",out);print("MACRO_JSON",json.dumps(out,allow_nan=False),flush=True)
def state(st):
    out=ROOT/st;out.mkdir(parents=True,exist_ok=True)
    audit={"state":st,"status":"unresolved"}
    try:
        a=fixed();d=adult();d=d[d.state.eq(st)].copy()
        old=json.loads(Path("results/adult_pathway_selection_11states_20261209.json").read_text())
        rec=next(x for x in old["state_audits"] if x["state"]==st)
        assert len(d)==rec["complete_pairs"]
        k=d.merge(a[["pair","t0","early_cn","date0","dt01","dt12","early_fraction"]],on="pair",validate="one_to_one")
        assert len(k)==len(d)
        receipt=fetch(st,"TREE",out);audit["source"]=receipt
        assert receipt["sha256"]==rec["sources"]["TREE"]["sha256"],"raw TREE snapshot changed"
        t=read(st,"TREE",out,set(k.t0)|set(k.early_cn))
        assert t.CN.notna().all() and not t.CN.duplicated().any()
        t=t[t.STATUSCD.eq(1)&t.DIA.ge(5)].copy()
        assert np.isfinite(t.DRYBIO_AG).all() and t.DRYBIO_AG.ge(0).all() and np.isclose(t.TPA_UNADJ,6.018046,atol=.02).all()
        t["mass"]=t.DRYBIO_AG*t.TPA_UNADJ*FAC;t["large"]=np.where(t.DIA.ge(10),t.mass,0)
        g=t.groupby("PLT_CN").agg(stock=("mass","sum"),large=("large","sum"))
        for i,col in [(0,"t0"),(1,"early_cn")]:
            s=g.loc[k[col]]
            assert np.allclose(s.stock,k[f"B{i}"],atol=1e-7,rtol=0)
            k[f"L{i}"]=s.large.to_numpy();k[f"small{i}"]=k[f"B{i}"]-k[f"L{i}"]
        assert k[["L0","L1","small0","small1"]].ge(-1e-8).all().all()
        k["B"]=k.B0;k["f"]=k.L0/k.B0
        k=k.drop(columns=["t0","early_cn"])
        k.to_csv(out/"structure.csv",index=False)
        audit.update(status="completed",pairs=len(k),tree_records=len(t),stock_check="matched")
    except Exception as e:audit["error"]=repr(e);traceback.print_exc()
    write(out/"audit.json",audit);print("STRUCTURE_STATE",json.dumps(audit,allow_nan=False),flush=True)
def direct():
    d0=adult();aud=[];tables=[]
    for p in Path("build/structure_states").rglob("audit.json"):
        a=json.loads(p.read_text());aud.append(a)
        if a["status"]=="completed":
            d=pd.read_csv(p.parent/"structure.csv",dtype=IDT);assert len(d)==a["pairs"];tables.append(d)
    out={"schema":"kanso.direct_size_concentration.v1","status":"unresolved","audits":aud,"missing_states":sorted(set(STATES)-{a["state"] for a in aud if a["status"]=="completed"}),"original":support(d0)}
    if tables:
        d=pd.concat(tables,ignore_index=True);assert not d.pair.duplicated().any() and set(d.pair)<=set(d0.pair)
        out.update(status="exploratory",eligible=support(d),initial_fraction_quartiles=quant(d.f),initial_stock_quartiles=quant(d.B),mean_fraction_equal_plot=wavg(d,"f"))
        # Validate all rate component identities on same pairs.
        assert np.allclose(d.N,d.S+d.R-d.M,atol=1e-8,rtol=1e-10)
        assert np.allclose(d.M,d.M_small+d.M_large,atol=1e-8,rtol=1e-10)
        # fit identity uses a derived total addition G, not direct survivor alone.
        d["G"]=d.S+d.R
        out.update(model(d,["N","G","M","S","R","M_small","M_large"],[(0,1,2)]))
        k=d[d[["L0","L1","small0","small1"]].gt(1e-8).all(axis=1)].copy()
        out["normalized_mortality"]={"support":support(k),"by_interval":{}}
        if len(k):
            for t,i in [("early",0),("late",1)]:
                k["large_rate_"+t]=k["M_large_"+t]/k[f"L{i}"]
                k["small_rate_"+t]=k["M_small_"+t]/k[f"small{i}"]
                k["difference_"+t]=k["large_rate_"+t]-k["small_rate_"+t]
                out["normalized_mortality"]["by_interval"][t]=summarize(k,["large_rate_"+t,"small_rate_"+t,"difference_"+t])|{"initial_large_share_ratio_of_means":wavg(k,f"L{i}")/wavg(k,f"B{i}"),"mortality_large_share_ratio_of_means":wavg(k,"M_large_"+t)/wavg(k,"M_"+t)}
            for name in ["large_rate","small_rate","difference"]:k[name]=k[name+"_late"]-k[name+"_early"]
            out["normalized_mortality"]["model"]=model(k,["difference","large_rate","small_rate"],[(0,1,2)])
    write(ROOT/"direct"/"summary.json",out);print("DIRECT_JSON",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["macro","state","direct"]);p.add_argument("--state",choices=STATES);a=p.parse_args()
    if a.mode=="macro":macro()
    elif a.mode=="state":state(a.state)
    else:direct()
