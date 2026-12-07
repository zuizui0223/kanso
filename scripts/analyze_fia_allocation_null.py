import argparse, hashlib,json,math,os,time,zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
REGIONS={"northeast":["ME","NH","VT"],"appalachia":["PA","WV","VA"],"great_lakes":["MI","WI","MN"],"central_hardwoods":["OH","IN","IL"],"southern_uplands":["KY","TN","NC"]}
BASE="https://apps.fs.usda.gov/fia/datamart/CSV/"
COLS={"PLOT":["CN","PREV_PLT_CN","STATECD","UNITCD","COUNTYCD","PLOT","MEASYEAR","LAT","LON","PLOT_STATUS_CD","DESIGNCD"],"COND":["PLT_CN","COND_STATUS_CD","CONDPROP_UNADJ","MICRPROP_UNADJ","SUBPPROP_UNADJ","TRTCD1","TRTCD2","TRTCD3"],"SUBPLOT":["PLT_CN","SUBP","SUBP_STATUS_CD"],"TREE":["CN","PLT_CN","PREV_TRE_CN","SUBP","STATUSCD","SPCD","DIA","TPA_UNADJ","DRYBIO_AG","RECONCILECD","PREV_STATUS_CD"]}
IDS={"CN","PREV_PLT_CN","STATECD","UNITCD","COUNTYCD","PLOT","PLT_CN","PREV_TRE_CN","SPCD"}
CONV=.00045359237*2.47105381
def download(url,p,expected=None):
    for attempt in range(5):
        try:
            h=hashlib.sha256()
            with requests.get(url,stream=True,timeout=(30,180)) as r:
                r.raise_for_status()
                with p.open("wb") as f:
                    for x in r.iter_content(2**20):f.write(x);h.update(x)
            d=h.hexdigest()
            if expected and expected!=d:raise ValueError("hash mismatch "+d)
            if p.suffix==".zip":
                with zipfile.ZipFile(p) as z:assert z.namelist()
            return {"url":url,"sha256":d,"bytes":p.stat().st_size}
        except (requests.RequestException,ValueError,zipfile.BadZipFile) as e:
            print("retry",url,attempt,str(e),flush=True)
            if attempt==4:raise
            time.sleep(2**attempt)
def read(root,state,t,visits=None):
    with zipfile.ZipFile(root/f"{state}_{t}.zip") as z:
        names=[n for n in z.namelist() if Path(n).name.upper()==f"{state}_{t}.CSV"]
        assert len(names)==1
        with z.open(names[0]) as f:
            kw=dict(usecols=COLS[t],dtype={k:"string" for k in COLS[t] if k in IDS},low_memory=False)
            if visits is None:return pd.read_csv(f,**kw)
            return pd.concat([x[x.PLT_CN.isin(visits)] for x in pd.read_csv(f,chunksize=150000,**kw)],ignore_index=True)
def climate(root):
    p=root/"gpcc.nc"
    expected="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff"
    if p.exists():
        digest=hashlib.sha256(p.read_bytes()).hexdigest()
        assert digest==expected,"archived climate hash mismatch"
        rec={"sha256":digest,"bytes":p.stat().st_size,"source":"previous verified ForC run 47730120781 artifact 16021780320"}
    else:
        rec=download("https://psl.noaa.gov/thredds/fileServer/Datasets/gpcc/full_v2020/precip.mon.total.2.5x2.5.v2020.nc",p,expected)
    z=xr.open_dataset(p)["precip"].transpose("time","lat","lon");ys=z.time.dt.year.to_numpy();ms=z.time.dt.month.to_numpy()
    raw=z.to_numpy().astype(float);a=[]
    for y in range(1940,2020):
        x=raw[ys==y]
        a.append(np.where(np.isfinite(x).all(0)&(x>=0).all(0),x.sum(0),np.nan) if len(x)==12 and len(set(ms[ys==y]))==12 else np.full(raw.shape[1:],np.nan))
    a=np.stack(a)
    return a,np.nanquantile(a[:61],.1,axis=0),np.isfinite(a[:61]).sum(0),z.lat.to_numpy(),z.lon.to_numpy(),rec
def add_climate(q,cl):
    A,th,n,lat,lon,_=cl
    i=np.abs(q.LAT.to_numpy()[:,None]-lat[None,:]).argmin(1);j=np.abs((q.LON.to_numpy()[:,None]-lon[None,:]+180)%360-180).argmin(1)
    counts=[]
    for a,b,s,e in zip(i,j,q.y0.astype(int)+1,q.y1.astype(int)):
        x=A[s-1940:e-1940,a,b]
        counts.append(int((x<=th[a,b]).sum()) if len(x)>=3 and n[a,b]>=55 and np.isfinite(x).all() else np.nan)
    q=q.copy();q["dry_count"]=counts;q["cell"]=[f"{a}|{b}" for a,b in zip(i,j)];q["block"]=[f"{int((lat[a]+90)//5)}|{int(((lon[b]+180)%360)//5)}" for a,b in zip(i,j)]
    q=q[q.dry_count.notna()].copy();q["dry"]=(q.dry_count>0).astype(int)
    return q
def size(x):return np.select([x<10,x<20],[0,1],default=2)
def state(root,st,cl):
    paths=[root/f"{st}_{t}.zip" for t in COLS]
    with ThreadPoolExecutor(max_workers=4) as ex:rec=list(ex.map(lambda p:download(BASE+p.name,p),paths))
    prov=dict(zip([p.name for p in paths],rec));
    for name,receipt in prov.items():
        assert receipt["sha256"]==PINS[name], "SOURCE_VERSION_CHANGED "+name+" "+receipt["sha256"]
    (root/f"{st}_source.json").write_text(json.dumps(prov,indent=2))
    v=read(root,st,"PLOT")
    assert v.CN.notna().all() and not v.CN.duplicated().any()
    v=v.dropna(subset=["STATECD","UNITCD","COUNTYCD","PLOT","LAT","LON","MEASYEAR"]).copy()
    v["key"]=v[["STATECD","UNITCD","COUNTYCD","PLOT"]].agg("|".join,axis=1)
    v=v[v.MEASYEAR.between(2005,2019)&v.PLOT_STATUS_CD.eq(1)&v.DESIGNCD.eq(1)].copy()
    c=read(root,st,"COND",set(v.CN));c["ok"]=c.COND_STATUS_CD.eq(1)&np.isclose(c.CONDPROP_UNADJ,1,atol=1e-6)&np.isclose(c.MICRPROP_UNADJ,1,atol=1e-6)&np.isclose(c.SUBPPROP_UNADJ,1,atol=1e-6)&c[["TRTCD1","TRTCD2","TRTCD3"]].fillna(0).eq(0).all(axis=1)
    c=c.groupby("PLT_CN").agg(n=("ok","size"),ok=("ok","all"))
    s=read(root,st,"SUBPLOT",set(v.CN));s=s[s.SUBP.isin([1,2,3,4])];s["ok"]=s.SUBP_STATUS_CD.eq(1)
    s=s.groupby("PLT_CN").agg(n=("ok","size"),k=("SUBP","nunique"),ok=("ok","all"))
    v=v[v.CN.isin(c[(c.n==1)&c.ok].index)&v.CN.isin(s[(s.n==4)&(s.k==4)&s.ok].index)]
    q=v[v.MEASYEAR<=2015][["CN","key","MEASYEAR","LAT","LON"]].rename(columns={"CN":"t0","MEASYEAR":"y0"}).merge(v[["CN","key","MEASYEAR","PREV_PLT_CN"]].rename(columns={"CN":"t1","MEASYEAR":"y1"}),left_on=["key","t0"],right_on=["key","PREV_PLT_CN"])
    q["dt"]=q.y1-q.y0;q=q[q.dt.between(4,8)].sort_values(["y0","y1","t0","t1"]).drop_duplicates("key")
    audit={"state":st,"full_area_pairs":len(q)}
    q=add_climate(q,cl);audit["climate_pairs"]=len(q)
    t=read(root,st,"TREE",set(q.t0)|set(q.t1))
    assert t.CN.notna().all() and not t.CN.duplicated().any()
    live=t.STATUSCD.eq(1);adult=live&t.DIA.ge(5)&np.isclose(t.TPA_UNADJ,6.018046,atol=.02)
    sap=live&t.DIA.ge(1)&t.DIA.lt(5)&np.isclose(t.TPA_UNADJ,74.965282,atol=.02)
    bad=live&(~(adult|sap)|t.SPCD.isna()|~t.SUBP.isin([1,2,3,4]))|t.STATUSCD.isna()| (adult&(~np.isfinite(t.DRYBIO_AG)|t.DRYBIO_AG.le(0)))
    badvis=set(t.loc[bad,"PLT_CN"])
    q=q[~q.t0.isin(badvis)&~q.t1.isin(badvis)].copy()
    t=t[t.PLT_CN.isin(set(q.t0)|set(q.t1))].copy()
    t["adult"]=t.STATUSCD.eq(1)&t.DIA.ge(5)&np.isclose(t.TPA_UNADJ,6.018046,atol=.02)
    t["sap"]=t.STATUSCD.eq(1)&t.DIA.ge(1)&t.DIA.lt(5)&np.isclose(t.TPA_UNADJ,74.965282,atol=.02)
    t["mass"]=t.DRYBIO_AG*t.TPA_UNADJ*CONV;t["size"]=size(t.DIA)
    keep=["CN","PLT_CN","PREV_TRE_CN","SUBP","SPCD","STATUSCD","RECONCILECD","PREV_STATUS_CD","adult","sap","mass","size","DIA"]
    base=t[t.PLT_CN.isin(q.t0)&t.adult][keep].merge(q[["t0","t1"]],left_on="PLT_CN",right_on="t0",validate="many_to_one")
    end=t[t.PLT_CN.isin(q.t1)][keep].copy()
    endlink=end[end.PREV_TRE_CN.notna()].copy()
    du=endlink.duplicated(["PLT_CN","PREV_TRE_CN"],keep=False);endlink=endlink[~du]
    d=base.merge(endlink,left_on=["t1","CN"],right_on=["PLT_CN","PREV_TRE_CN"],how="left",suffixes=("_0","_1"),validate="one_to_one")
    identity=d.SPCD_0.eq(d.SPCD_1).fillna(False)&d.SUBP_0.eq(d.SUBP_1)
    use=identity&~d.RECONCILECD_1.isin([3,4,6,7,8,9])&(d.PREV_STATUS_CD_1.isna()|d.PREV_STATUS_CD_1.eq(1))
    alive=use&d.adult_1.eq(True);dead=use&d.STATUSCD_1.eq(2);removed=use&d.STATUSCD_1.eq(3)
    exit_=use&(d.sap_1.eq(True)|(d.STATUSCD_1.eq(0)&d.RECONCILECD_1.eq(5)))
    assert not ((alive.astype(int)+dead.astype(int)+removed.astype(int)+exit_.astype(int))>1).any()
    badcut=set(d.loc[removed,"t0"])
    d["G"]=np.where(alive,d.mass_1-d.mass_0,0.);d["M"]=np.where(dead,d.mass_0,0.);d["Q"]=np.where(exit_,d.mass_0,0.);d["U0"]=np.where(~(alive|dead|removed|exit_),d.mass_0,0.)
    d["A"]=d.G.clip(lower=0);d["shrink"]=(-d.G).clip(lower=0)
    d["B0"]=d.mass_0;d["B1"]=np.where(alive,d.mass_1,0.);d["R"]=0.
    d["n0"]=1
    old=t[t.PLT_CN.isin(q.t0)&t.sap][["CN","PLT_CN","SPCD","SUBP"]]
    e=end[end.adult].merge(q[["t0","t1"]],left_on="PLT_CN",right_on="t1",validate="many_to_one")
    e=e[~e.CN.isin(set(d.loc[alive,"CN_1"]))].copy()
    e=e.merge(old,left_on=["t0","PREV_TRE_CN"],right_on=["PLT_CN","CN"],suffixes=("","_sap"),how="left",validate="many_to_one")
    # Only unambiguous link, or explicit new tally code and no prior link.
    prom=e.CN_sap.notna()&e.SPCD.eq(e.SPCD_sap).fillna(False)&e.SUBP.eq(e.SUBP_sap)&e.CN.isin(set(endlink.CN))&~e.RECONCILECD.isin([3,4,6,7,8,9])
    new=e.PREV_TRE_CN.isna()&e.RECONCILECD.isin([1,2])&~e.PREV_STATUS_CD.eq(1)
    entry=prom|new
    e["R"]=np.where(entry,e.mass,0.);e["A"]=e.R;e["U1"]=np.where(entry,0.,e.mass);e["B1"]=e.mass
    for k in ["B0","G","M","Q","U0","shrink","n0"]:e[k]=0.
    d["U1"]=0.
    names=["B0","B1","G","M","R","Q","U0","U1","A","shrink","n0"]
    x=pd.concat([d[["t0","SPCD_0","size_0"]+names].rename(columns={"SPCD_0":"sp","size_0":"size"}),e[["t0","SPCD","size"]+names].rename(columns={"SPCD":"sp"})],ignore_index=True)
    x=x[~x.t0.isin(badcut)].copy()
    w=x.groupby("t0")[names].sum()
    w=w[w.B0>0].copy()
    w["N"]=w.B1-w.B0
    w["residual"]=w.N-(w.G+w.R-w.M-w.Q+w.U1-w.U0)
    assert w.residual.abs().max()<1e-6 if len(w) else True
    # Compare reconstructed to direct observed adult stocks for unharvested intervals.
    direct0=t[t.adult&t.PLT_CN.isin(q.t0)].groupby("PLT_CN").mass.sum()
    direct1=t[t.adult&t.PLT_CN.isin(q.t1)].groupby("PLT_CN").mass.sum()
    check=q.set_index("t0").loc[w.index]
    assert np.allclose(w.B0,direct0.reindex(w.index),rtol=1e-10,atol=1e-8)
    assert np.allclose(w.B1,direct1.reindex(check.t1).fillna(0),rtol=1e-10,atol=1e-8)
    sp=x.groupby(["t0","sp"])[["A","M","B0"]].sum().reset_index()
    sp["within"]=np.minimum(sp.A,sp.M);sp["surplus"]=(sp.A-sp.M).clip(lower=0);sp["deficit"]=(sp.M-sp.A).clip(lower=0)
    a=sp.groupby("t0")[["within","surplus","deficit"]].sum();w=w.join(a)
    w["cross"]=np.minimum(w.surplus,w.deficit);w["unreplaced"]=w.M-w.within-w.cross
    assert np.allclose(w.within+w.cross,np.minimum(w.A,w.M))
    b=sp[sp.B0>0].copy();b["p"]=b.B0/b.groupby("t0").B0.transform("sum");b["entropy"]=-b.p*np.log(b.p)
    w=w.join(b.groupby("t0").entropy.sum().rename("logdiv")).join(b.groupby("t0").size().rename("richness"))
    z=x.groupby(["t0","size"])[["A","M","B0","G","R"]].sum().unstack("size",fill_value=0)
    for k in ["A","M","B0","G","R"]:
        for j in range(3):w[f"{k}{j}"]=z[(k,j)].reindex(w.index,fill_value=0) if (k,j) in z else 0.
    w["small_large"]=np.minimum((w.A0-w.M0).clip(lower=0),(w.M2-w.A2).clip(lower=0))
    w["large_share"]=w.B02/w.B0
    w["cov0"]=1-w.U0/w.B0;w["cov1"]=np.where(w.B1>0,1-w.U1/w.B1,1)
    w["strict"]=(w.U0==0)&(w.U1==0);w["near"]=(w.cov0>=.95)&(w.cov1>=.95)
    w=w.join(q.set_index("t0")[["dt","y0","dry","dry_count","cell","block"]]);w["state"]=st
    masscols=["B0","B1","N","G","M","R","Q","U0","U1","A","shrink","within","cross","unreplaced","small_large"]+[f"{k}{j}" for k in ["A","M","G","R"] for j in range(3)]
    for k in masscols:
        if k not in ["B0","B1"]:w[k]=w[k]/w.dt
    nulls=allocation_nulls(d,alive,sp,w)
    w=w.join(nulls)
    audit.update(valid_tree_pairs=len(q),adult_pairs=len(w),cut_excluded=len(badcut),strict=int(w.strict.sum()),near=int(w.near.sum()),baseline_adults=len(base),matched_adult_survivors=int(alive.sum()),explicit_adult_deaths=int(dead.sum()),confirmed_entries=int(entry.sum()),unresolved_baseline_adults=int((~(alive|dead|removed|exit_)).sum()),unresolved_final_adults=int((~entry).sum()),max_residual=float(w.residual.abs().max()) if len(w) else None)
    print("STATE_RECEIPT",json.dumps(audit),flush=True)
    (root/f"{st}_audit.json").write_text(json.dumps(audit,indent=2))
    # no raw plot IDs/coordinates or species-specific locations in output
    return w.reset_index(drop=True),audit,prov

NPERM=499
PRIOR=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
PINS={k:v["sha256"] for a in PRIOR["receipts"] for k,v in a["sources"].items() if k.endswith(".zip")}
assert len(PINS)==60
def allocation_nulls(d,alive,sp,w):
    sv=d.loc[alive,["t0","SPCD_0","size_0","B0","A"]].copy()
    si=sv.groupby("t0").indices;pi=sp.groupby("t0").indices
    SA=sv.A.to_numpy(float);SB=sv.B0.to_numpy(float);SS=sv.size_0.to_numpy(int);SC=sv.SPCD_0.to_numpy(str)
    PA=sp.A.to_numpy(float);PM=sp.M.to_numpy(float);PS=sp.sp.to_numpy(str)
    rows=[]
    for key,row in w.iterrows():
        ip=pi[key];ip=ip[np.argsort(PS[ip])];a=PA[ip];m=PM[ip];labels=PS[ip]
        # w is annualized at this point; sp and survivor records are total interval mass.
        dt=float(row["dt"]);obs=float(row["cross"])*dt
        cap=min(a.sum(),m.sum());wo=float(np.minimum(a,m).sum())
        assert abs(cap-wo-obs)<1e-6
        ix=si.get(key,np.array([],dtype=int));g=SA[ix];mass=SB[ix];sz=SS[ix];species=SC[ix]
        codes=np.searchsorted(labels,species)
        assert (labels[codes]==species).all()
        assert (mass>0).all() and (g>=0).all()
        one=np.eye(len(labels))[codes]
        fixed=a-g@one
        assert fixed.min()>=-1e-7
        fixed=np.maximum(fixed,0.)
        vals={}
        for mode in ("fine","coarse","proportional"):
            strata=sz*1000+np.floor(np.log2(mass)).astype(int) if mode!="coarse" else sz
            group=[np.flatnonzero(strata==k) for k in np.unique(strata)]
            eligible=[ix for ix in group if len(ix)>1 and len(np.unique(codes[ix]))>1 and np.ptp(g[ix])>1e-12]
            movable=float(sum(g[ix].sum() for ix in eligible));nmobile=int(sum(len(ix) for ix in eligible))
            if mode=="proportional":
                gains=g.copy()
                for ix in group:
                    gains[ix]=g[ix].sum()*mass[ix]/mass[ix].sum()
                anew=fixed+gains@one
                assert abs(anew.sum()-a.sum())<1e-7
                expect=cap-np.minimum(anew,m).sum();var=0.
            elif cap<=1e-12 or not eligible:
                expect=obs;var=0.
            else:
                seed=int(hashlib.sha256(("fia-allocation-null-v1|"+mode+"|"+str(key)).encode()).hexdigest()[:16],16)
                rng=np.random.default_rng(seed)
                anew=np.broadcast_to(a,(NPERM,len(a))).copy()
                for ix in eligible:
                    rr=np.argsort(rng.random((NPERM,len(ix))),axis=1)
                    anew+=g[ix][rr]@one[ix]-g[ix]@one[ix]
                assert np.allclose(anew.sum(1),a.sum(),atol=1e-7) and np.min(anew)>-1e-7
                val=cap-np.minimum(anew,m[None,:]).sum(1)
                assert np.min(val)>-1e-7 and np.max(val)<=cap+1e-7
                expect=float(val.mean());var=float(val.var(ddof=1))
            assert -1e-7<=expect<=cap+1e-7
            vals.update({mode+"_X0":expect/dt,mode+"_delta":(obs-expect)/dt,mode+"_var":var/dt**2,mode+"_mobile_gain":movable/dt,mode+"_mobile_stems":nmobile,mode+"_informative":int(var>1e-14)})
        rows.append({"t0":key,**vals})
    z=pd.DataFrame(rows).set_index("t0")
    assert np.allclose(z.fine_X0+z.fine_delta,w.cross)
    return z


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--state",required=True,choices=sum(REGIONS.values(),[]));a=ap.parse_args()
    root=Path("build/raw");root.mkdir(parents=True,exist_ok=True)
    out=Path("build/allocation_null");out.mkdir(parents=True,exist_ok=True)
    cl=climate(root);w,au,prov=state(root,a.state,cl)
    region=next(k for k,v in REGIONS.items() if a.state in v)
    priorfiles=list(Path("build/prior").rglob(region+"_plots.csv.gz"));assert len(priorfiles)==1
    pf=priorfiles[0];assert hashlib.sha256(pf.read_bytes()).hexdigest()==PRIOR["input_file_sha256"][pf.name]
    old=pd.read_csv(pf);old=old[old.state==a.state].reset_index(drop=True)
    prior_audit=next(x for a in PRIOR["receipts"] for x in a["audits"] if x["state"]==au["state"])
    assert len(w)==len(old) and au==prior_audit, (au,prior_audit)
    for k in old:
        if pd.api.types.is_numeric_dtype(old[k]):
            assert np.allclose(old[k],w[k],rtol=1e-10,atol=1e-8,equal_nan=True), ("prior mismatch",k)
        else:assert old[k].astype(str).equals(w[k].astype(str)),("prior mismatch",k)
    info={"state":a.state,"rows":len(w),"strict":int(w.strict.sum()),"near":int(w.near.sum()),"prior_artifact_verified":True,"sources":prov,"gpcc":cl[-1],"prior_table_sha256":PRIOR["input_file_sha256"][pf.name],"informative_fine":int(w.fine_informative.sum()),"informative_coarse":int(w.coarse_informative.sum()),"new_sealed_284b_endpoints":0}
    w.to_csv(out/(a.state+"_null.csv.gz"),index=False,compression="gzip")
    (out/(a.state+"_receipt.json")).write_text(json.dumps(info,indent=2))
    print("NULL_STATE_RECEIPT",json.dumps(info),flush=True)
if __name__=="__main__":main()
