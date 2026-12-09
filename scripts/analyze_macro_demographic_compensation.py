"""Exploratory linked FIA interval biomass balance; independent Canada schema audit."""
import hashlib, json, math, traceback
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadr, requests, xarray as xr

O=Path("build/macro_demographic_balance")
O.mkdir(parents=True,exist_ok=True)
HEAD="b3a43842450f454a1e7c4a6cace4a336c6d1cb5b"
URL=f"https://raw.githubusercontent.com/hoganhaben/FIA-forest-dynamics/{HEAD}/Growth.Rdata"
GPCC="https://psl.noaa.gov/thredds/fileServer/Datasets/gpcc/full_v2020/precip.mon.total.2.5x2.5.v2020.nc"
CAN="https://datadryad.org/downloads/file_stream/3169503"
Y=np.arange(1940,2020)
OUT={"schema":"kanso.macro_demographic_balance.v1","status":"exploratory","new_confirmatory_endpoints":0}
def dump():
    (O/"summary.json").write_text(json.dumps(OUT,indent=2,allow_nan=False)+"\n")
def get(url,path):
    r=requests.get(url,timeout=(20,180),stream=True)
    r.raise_for_status()
    with path.open("wb") as f:
        for x in r.iter_content(1024*1024):
            f.write(x)
    raw=path.read_bytes()
    return {"url":url,"final_url":r.url,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"git_blob":hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()}
def support(x):
    return {"rows":len(x),"plots":int(x.pltID.nunique()),"cells":int(x.cell.nunique())}
def read_climate():
    archived=list(Path("build/prior_forc").rglob("gpcc.nc"))
    if len(archived)==1:
        p=archived[0]
        raw=p.read_bytes()
        r={"source":"archived exact GPCC file","prior_run":47730120781,"artifact_id":16021780320,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
    else:
        p=O/"gpcc.nc"; r=get(GPCC,p)
    OUT["gpcc_receipt"]=r;dump()
    assert r["sha256"]=="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff"
    with xr.open_dataset(p) as ds:
        z=ds["precip"].transpose("time","lat","lon")
        y=z.time.dt.year.to_numpy(); m=z.time.dt.month.to_numpy()
        la=z.lat.to_numpy().astype(float);lo=z.lon.to_numpy().astype(float)
        z=z.isel(time=np.flatnonzero((y>=1940)&(y<=2019)))
        y=z.time.dt.year.to_numpy();m=z.time.dt.month.to_numpy()
        a=z.to_numpy().astype(float)
    annual=[]
    for yr in Y:
        ix=np.flatnonzero(y==yr)
        if len(ix)==12 and len(set(m[ix]))==12:
            q=a[ix]; valid=np.isfinite(q).all(0)&(q>=0).all(0)
            annual.append(np.where(valid,q.sum(0),np.nan))
        else: annual.append(np.full(a.shape[1:],np.nan))
    vals=np.stack(annual);ref=vals[:61]
    return vals,np.nanquantile(ref,.1,axis=0),np.isfinite(ref).sum(0),la,lo
def exp(lat,lon,t1,t2,cl):
    vals,th,n,la,lo=cl
    i=int(np.argmin(abs(la-lat)));j=int(np.argmin(abs((lo-lon+180)%360-180)))
    ys=np.arange(math.ceil(t1),math.floor(t2),dtype=int)
    if len(ys)<3 or ys[0]<1940 or ys[-1]>2019 or n[i,j]<55:return None
    p=vals[ys-1940,i,j]
    if not np.isfinite(p).all():return None
    return f"{i}|{j}",float(np.mean(p<=th[i,j])),int(len(ys))
def source():
    p=O/"Growth.Rdata";r=get(URL,p);OUT["fia_receipt"]=r;dump()
    assert r["git_blob"]=="bf402f982a39ac1ce8a70975fc2c86bfb44cbb3f" and r["bytes"]==15693860
    obj=pyreadr.read_r(str(p)); names=list(obj)
    req=["pltID","PLT_CN","PREV_PLT_CN","REMPER","MEASTIME_t1","MEASTIME_t2","LAT","LON","ECOPROVCD","B_plt_t1_MgHa","B_plt_t2_MgHa","B_dead_MgHa","B_cut_MgHa","G_MassBal_MgHaYr","G_obs_TreeInc_MgHaYr"]
    candidates=[k for k in names if set(req)<=set(obj[k].columns)]
    OUT["r_objects"]={str(k):{"rows":len(v),"columns":list(v.columns)} for k,v in obj.items()};dump()
    assert len(candidates)==1
    d=obj[candidates[0]][req].copy()
    raw=len(d)
    d=d.dropna()
    for c in req[3:8]+req[9:]:
        d[c]=pd.to_numeric(d[c],errors="coerce")
    d=d[np.isfinite(d[req[3:8]+req[9:]]).all(axis=1)].copy()
    for c in ["pltID","ECOPROVCD"]:
        d[c]=d[c].astype(str).str.strip()
    def ident(v):
        if isinstance(v,(float,np.floating)):
            if not np.isfinite(v) or v!=int(v) or abs(v)>2**53: raise ValueError("unsafe FIA CN")
            return str(int(v))
        s=str(v).strip()
        if not s.isdigit(): raise ValueError("noninteger FIA CN: "+s)
        return s
    for c in ["PLT_CN","PREV_PLT_CN"]:d[c]=d[c].map(ident)
    # Reject ambiguous records even when one duplicate would fail eligibility later.
    dup=d.duplicated("PLT_CN",keep=False);ndup=int(dup.sum());d=d[~dup].copy()
    t1=d.MEASTIME_t1;t2=d.MEASTIME_t2;dt=d.REMPER
    good=(dt.between(3,15)&((t2-t1-dt).abs()<=.25)&(t1<t2)&d.LAT.between(-90,90)&d.LON.between(-180,180)&
          (d[["B_plt_t1_MgHa","B_plt_t2_MgHa","B_dead_MgHa","B_cut_MgHa"]]>=0).all(axis=1)&(d.B_cut_MgHa==0)&
          d.ECOPROVCD.ne("")&d.pltID.ne("")&
          (d.G_obs_TreeInc_MgHaYr!=-9999)&(d.G_MassBal_MgHaYr!=-9999))
    d=d[good].copy()
    d["N"]=(d.B_plt_t2_MgHa-d.B_plt_t1_MgHa)/d.REMPER
    d["M"]=d.B_dead_MgHa/d.REMPER
    d["G"]=d.G_MassBal_MgHaYr
    d["T"]=d.G_obs_TreeInc_MgHaYr
    err=np.abs(d.N+d.M-d.G)
    OUT["fia_source_support"]={"raw":raw,"ambiguous_rows_removed":ndup,"eligible_before_climate":len(d),"identity_max_error":float(err.max()) if len(d) else None}
    dump()
    assert len(d)>0 and err.max()<=1e-5
    return d
def link(d,cl):
    exposures=[exp(x.LAT,x.LON,x.MEASTIME_t1,x.MEASTIME_t2,cl) for x in d.itertuples()]
    ok=np.array([e is not None for e in exposures])
    d=d.loc[ok].copy()
    d[["cell","dry_fraction","full_years"]]=pd.DataFrame([e for e in exposures if e is not None],index=d.index)
    OUT["matched_intervals"]=support(d);dump()
    p=d.merge(d,left_on=["pltID","PREV_PLT_CN"],right_on=["pltID","PLT_CN"],suffixes=("_late","_early"),validate="many_to_one")
    good=((p.MEASTIME_t1_late-p.MEASTIME_t2_early).abs()<=1e-5)&((p.B_plt_t1_MgHa_late-p.B_plt_t2_MgHa_early).abs()<=1e-5)&(p.ECOPROVCD_late==p.ECOPROVCD_early)&(p.cell_late==p.cell_early)
    p=p[good].copy()
    o=pd.DataFrame({"pltID":p.pltID,"cell":p.cell_late,"province":p.ECOPROVCD_late,"early_cn":p.PLT_CN_early,"late_cn":p.PLT_CN_late,
      "early_fraction":p.dry_fraction_early,"late_fraction":p.dry_fraction_late,
      "x":(p.dry_fraction_late-p.dry_fraction_early)/.2,"duration":p.REMPER_late-p.REMPER_early,
      "midgap":(p.MEASTIME_t2_late+p.MEASTIME_t1_late-p.MEASTIME_t2_early-p.MEASTIME_t1_early)/2})
    for c in ["N","G","M","T"]:
        o[c]=p[c+"_late"]-p[c+"_early"]
        o[c+"_early"]=p[c+"_early"];o[c+"_late"]=p[c+"_late"]
    return o
def fit_province(p,rng):
    info=support(p);info.update(increase=int((p.x>0).sum()),decrease=int((p.x<0).sum()),unchanged=int((p.x==0).sum()))
    if info["plots"]<100 or info["cells"]<10 or min(info["increase"],info["decrease"])<20:
        return {"status":"insufficient_support",**info}
    X=np.column_stack([np.ones(len(p)),p.x,p.duration,p.midgap])
    Z=p[["N","G","M","T"]].to_numpy(float)
    w=1/p.groupby("pltID").pltID.transform("size").to_numpy(float)
    # A plot must occupy one cell in this province for clustered resampling.
    if p.groupby("pltID").cell.nunique().max()!=1:return {"status":"ambiguous_plot_cells",**info}
    cells,ci=np.unique(p.cell,return_inverse=True)
    A=np.zeros((len(cells),4,4));B=np.zeros((len(cells),4,4))
    for j in range(len(cells)):
        q=ci==j; A[j]=X[q].T@(X[q]*w[q,None]);B[j]=X[q].T@(Z[q]*w[q,None])
    def solve(a,b):
        if np.linalg.matrix_rank(a)<4:return None
        return np.linalg.solve(a,b)[1]
    point=solve(A.sum(0),B.sum(0))
    if point is None:return {"status":"rank_failure",**info}
    boots=[]
    for _ in range(1000):
        draw=rng.integers(0,len(cells),size=len(cells))
        b=solve(A[draw].sum(0),B[draw].sum(0))
        if b is not None and np.isfinite(b).all():boots.append(b)
    if len(boots)<900:return {"status":"bootstrap_support_failure","valid_draws":len(boots),**info}
    boots=np.asarray(boots);lo,hi=np.quantile(boots,[.025,.975],axis=0)
    if abs(point[0]-point[1]+point[2])>1e-5:raise ValueError("slope identity failure")
    ret={"status":"estimated",**info,"valid_draws":len(boots),"per_20pp":{k:{"estimate":float(point[i]),"lo":float(lo[i]),"hi":float(hi[i])} for i,k in enumerate(["N","G","M","T"])}}
    if lo[1]>0 and lo[2]>0:
        q=boots[(boots[:,1]>0)&(boots[:,2]>0)]
        if len(q)>=900:ret["marginal_offset_ratio"]={"estimate":float(point[1]/point[2]),"conditional_positive_draws":len(q),"interval":np.quantile(q[:,1]/q[:,2],[.025,.975]).tolist()}
    return ret
def canada():
    p=O/"canada.csv"
    r=get(CAN,p);OUT["canada_receipt"]=r;dump()
    d=pd.read_csv(p,low_memory=False)
    req=["ID_PE_MES","Biomass_NetP","Biomass_Grow","Biomass_Mort","Biomass_Recr","Pmean_int","Pmin_int"]
    assert set(req)<=set(d.columns)
    a=d[req[1:5]].apply(pd.to_numeric,errors="coerce").dropna()
    a=a[np.isfinite(a).all(axis=1)]
    assert len(a)>0
    n,g,m,r=[a[c] for c in req[1:5]]
    fits={}
    for nm,s,rr in [("column_names",m,r),("readme_descriptions",r,m)]:
        for sign in [1,-1]:
            loss=s*sign; e=(n-g-rr+loss).abs()
            fits[f"{nm}_mortality_sign_{sign}"]={"fraction_identity_and_nonnegative":float(((e<=1e-5)&(loss>=-1e-5)&(rr>=-1e-5)).mean()),"median_abs_residual":float(e.median())}
    ok=[k for k,v in fits.items() if v["fraction_identity_and_nonnegative"]>=.999]
    ids=d.ID_PE_MES.astype(str)
    OUT["canada_audit"]={"rows":len(d),"columns":list(d.columns),"complete_flux_rows":len(a),"identity_candidates":fits,"unique_mapping":ok[0] if len(ok)==1 else None,"duplicate_measurement_ids":int(ids.duplicated().sum()),"id_examples":ids.head(8).tolist(),"status":"schema_only_no_adjacency_claim"}
    dump()
def self_test():
    # Synthetic demonstration only, not evidence.
    p=pd.DataFrame({"pltID":[f"p{i}" for i in range(120)],"cell":[f"c{i%12}" for i in range(120)]})
    rng=np.random.default_rng(10);p["x"]=rng.choice([-1.,0,1],len(p));p["duration"]=rng.normal(size=len(p));p["midgap"]=rng.normal(size=len(p))
    p["G"]=2*p.x+.2*p.duration;p["M"]=3*p.x;p["N"]=p.G-p.M;p["T"]=p.G
    b=fit_province(p,rng)
    assert b["status"]=="estimated" and abs(b["per_20pp"]["N"]["estimate"]+1)<1e-8 and abs(b["marginal_offset_ratio"]["estimate"]-2/3)<1e-8
    assert fit_province(p.iloc[:10],rng)["status"]=="insufficient_support"
    return "passed (synthetic only)"
if __name__=="__main__":
    OUT["self_test"]=self_test();dump()
    try:
        d=source();cl=read_climate();p=link(d,cl)
        OUT["adjacent_support"]=support(p)
        p.to_csv(O/"linked_interval_pairs.csv",index=False)
        rng=np.random.default_rng(28420261209)
        OUT["provinces"]={str(k):fit_province(x,rng) for k,x in p.groupby("province")}
        OUT["fia_status"]="completed" if any(r["status"]=="estimated" for r in OUT["provinces"].values()) else "insufficient_support"
    except Exception as e:
        OUT["fia_status"]="unresolved";OUT["fia_error"]=repr(e);traceback.print_exc()
    dump()
    try:canada()
    except Exception as e:
        OUT["canada_status"]="unresolved";OUT["canada_error"]=repr(e);traceback.print_exc()
    dump()
    print(json.dumps(OUT,indent=2,allow_nan=False))
