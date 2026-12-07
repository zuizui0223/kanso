import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_compensation");O.mkdir(parents=True,exist_ok=True)
def download(url,path,expected=None):
    import time
    for attempt in range(5):
        try:
            with requests.get(url,stream=True,timeout=(20,180)) as r:
                r.raise_for_status()
                with open(path,"wb") as f:
                    for c in r.iter_content(1<<20): f.write(c)
            digest=hashlib.sha256(path.read_bytes()).hexdigest()
            if expected is not None and digest!=expected:raise requests.RequestException('SHA256 mismatch: '+digest)
            return digest
        except requests.RequestException as e:
            print("source transfer retry",attempt+1,str(e),flush=True)
            if attempt==4:raise
            time.sleep(2**attempt)
p=O/"Growth.Rdata"
src=download("https://raw.githubusercontent.com/hoganhaben/FIA-forest-dynamics/d54851a97d5703839ec355a2ae6456105f8ba7f6/Growth.Rdata",p)
assert hashlib.sha1(("blob "+str(p.stat().st_size)+"\0").encode()+p.read_bytes()).hexdigest()=="bf402f982a39ac1ce8a70975fc2c86bfb44cbb3f"
try:
    import pyreadr
    G=pyreadr.read_r(str(p))["G"]
except Exception:
    import rdata
    G=rdata.read_rda(p)["G"]
q=G.copy(); print("source",q.shape,list(q.columns),flush=True)
out={"source_sha256":src,"source_rows":len(q),"columns":list(q.columns),"filters":{}}
def save():
    (O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
def filter_rows(label,mask):
    global q
    q=q.loc[mask].copy();out["filters"][label]=len(q)
def ncol(c):
    q[c]=pd.to_numeric(q[c],errors="coerce")
needed=["B_plt_t1_MgHa","B_plt_t2_MgHa","B_dead_MgHa","B_cut_MgHa","B_ingrow_MgHa","G_MassBal_MgHaYr","G_obs_TreeInc_MgHaYr","TPHa_Match_percent","nCutTrees","REMPER","MEASTIME_t1","MEASTIME_t2","LAT","LON","STDAGE_t1"]
for c in needed:ncol(c)
filter_rows("finite",np.isfinite(q[needed]).all(axis=1))
filter_rows("nonnegative_and_unharvested",(q.B_plt_t1_MgHa>0)&(q[["B_plt_t2_MgHa","B_dead_MgHa","B_ingrow_MgHa"]]>=0).all(axis=1)&(q.B_cut_MgHa==0)&(q.nCutTrees==0)&(q.STDAGE_t1>0))
filter_rows("time_and_location",q.REMPER.between(3,15)&(q.MEASTIME_t2-q.MEASTIME_t1).between(3,15)&((q.MEASTIME_t2-q.MEASTIME_t1-q.REMPER).abs()<=.5)&q.LAT.between(20,55)&q.LON.between(-130,-60)&(q.MEASTIME_t1>=1940)&(q.MEASTIME_t2<2021)&q.pltID.notna())
filter_rows("unique_intervals",~q.duplicated(["pltID","MEASTIME_t1","MEASTIME_t2"],keep=False))
q["N"]=(q.B_plt_t2_MgHa-q.B_plt_t1_MgHa)/q.REMPER
q["M"]=q.B_dead_MgHa/q.REMPER;q["R"]=q.B_ingrow_MgHa/q.REMPER
q["G"]=q.N+q.M-q.R;q["T"]=q.G_obs_TreeInc_MgHaYr
q["E"]=q.N+q.M-q["T"];q["G_direct"]=q["T"]-q.R
q["mort_pos"]=(q.M>0).astype(float);q["mort_pos_net_nonnegative"]=((q.M>0)&(q.N>=0)).astype(float)
out["mass_balance_check_max_abs"]=float((q.N+q.M-q.G_MassBal_MgHaYr).abs().max())
assert out["mass_balance_check_max_abs"]<1e-5
out["TPHa_matching_summary"]={str(k):float(v) for k,v in q.TPHa_Match_percent.describe().items()}
# Climate-independent, equal-plot descriptive receipt; not a drought result.
base=q.groupby("pltID")[["G","R","M","N","E","G_direct"]].mean().mean()
out["preclimate_equal_plot_means"]={str(k):float(v) for k,v in base.items()}
out["preclimate_plots"]=int(q.pltID.nunique())
save()
print("preclimate_receipt",json.dumps(out,allow_nan=False),flush=True)
c=O/"gpcc.nc";ch=download("https://psl.noaa.gov/thredds/fileServer/Datasets/gpcc/full_v2020/precip.mon.total.2.5x2.5.v2020.nc",c,expected="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff")
out["climate_sha256"]=ch
assert ch=="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff"
z=xr.open_dataset(c)["precip"].transpose("time","lat","lon")
years=z.time.dt.year.to_numpy();months=z.time.dt.month.to_numpy()
raw=z.to_numpy().astype(float);annual=[]
for y in range(1940,2020):
    a=raw[years==y]
    if len(a)==12 and len(set(months[years==y]))==12:
        annual.append(np.where(np.isfinite(a).all(0)&(a>=0).all(0),a.sum(0),np.nan))
    else:annual.append(np.full(raw.shape[1:],np.nan))
A=np.stack(annual);cl=A[:61];th=np.nanquantile(cl,.1,axis=0);n=np.isfinite(cl).sum(0)
lat=z.lat.to_numpy();lon=z.lon.to_numpy()
i=np.abs(q.LAT.to_numpy()[:,None]-lat[None,:]).argmin(1)
j=np.abs((q.LON.to_numpy()[:,None]-lon[None,:]+180)%360-180).argmin(1)
start=np.ceil(q.MEASTIME_t1).astype(int).to_numpy();end=np.floor(q.MEASTIME_t2).astype(int).to_numpy()
dry=np.full(len(q),np.nan); frac=dry.copy()
for k,(ii,jj,s,e) in enumerate(zip(i,j,start,end)):
    if e-s<3 or s<1940 or e>2020 or n[ii,jj]<55:continue
    a=A[s-1940:e-1940,ii,jj]
    if not np.isfinite(a).all():continue
    frac[k]=np.mean(a<=th[ii,jj]);dry[k]=float(frac[k]>0)
q["dry"]=dry;q["dry_fraction"]=frac;q["cell"]=[f"{a}|{b}" for a,b in zip(i,j)]
filter_rows("climate_complete",q.dry.notna())
out["eligible_plots"]=int(q.pltID.nunique());out["eligible_cells"]=int(q.cell.nunique())
out["dry_fraction_summary"]={str(k):float(v) for k,v in q.dry_fraction.describe().items()}
cols=["G","R","M","N","E","G_direct","mort_pos","mort_pos_net_nonnegative"]
rng=np.random.default_rng(20261207)
def summary(d,paired=False):
    a=d.groupby(["cell","pltID","dry"])[cols].mean().reset_index()
    if paired:
        keep=a.groupby(["cell","pltID"]).dry.nunique()
        keys=keep[keep==2].index
        a=a.set_index(["cell","pltID"]).loc[keys].reset_index()
    b=a.groupby(["cell","dry"])[cols].mean().unstack("dry").dropna()
    if not len(b):return {"status":"no_common_cells"}
    a=a[a.cell.isin(b.index)]
    counts={str(int(k)):int(v) for k,v in a.groupby("dry").pltID.nunique().items()}
    ret={"cells":len(b),"plots_by_group":counts,"paired":paired,"intervals":int(d.merge(a[["cell","pltID","dry"]],on=["cell","pltID","dry"]).shape[0])}
    ret["status"]="estimated" if len(b)>=20 and min(counts.values())>=100 else "descriptive_only_low_support"
    X=np.stack([b.xs(k,level="dry",axis=1)[cols].to_numpy() for k in [0.,1.]],axis=1)
    v=X.mean(0); bs=X[rng.integers(len(X),size=(2000,len(X)))].mean(1)
    def interval(p,s):
        s=np.asarray(s);s=s[np.isfinite(s)]
        return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(s,.025)) if len(s)>=1900 else None,"hi":float(np.quantile(s,.975)) if len(s)>=1900 else None,"valid_draws":len(s)}
    for t,label in [(0,"no_dry"),(1,"dry")]:
        r={k:interval(v[t,i],bs[:,t,i]) for i,k in enumerate(cols)}
        for key,num in [("gross_compensation",v[t,0]+v[t,1]),("growth_compensation",v[t,0]),("ingrowth_compensation",v[t,1]),("direct_approx_compensation",v[t,5]+v[t,1]),("mortality_intervals_net_nonnegative",v[t,7])]:
            m={"gross_compensation":bs[:,t,0]+bs[:,t,1],"growth_compensation":bs[:,t,0],"ingrowth_compensation":bs[:,t,1],"direct_approx_compensation":bs[:,t,5]+bs[:,t,1],"mortality_intervals_net_nonnegative":bs[:,t,7]}[key]
            den=6 if key=="mortality_intervals_net_nonnegative" else 2
            r[key]=interval(num/v[t,den] if v[t,den]>0 else np.nan,np.divide(m,bs[:,t,den],out=np.full(len(bs),np.nan),where=bs[:,t,den]>0))
        ret[label]=r
    D=v[1]-v[0]; db=bs[:,1]-bs[:,0]
    ret["dry_minus_no_dry"]={k:interval(D[i],db[:,i]) for i,k in enumerate(cols)}
    if D[2]>0 and ret["dry_minus_no_dry"]["M"]["lo"] is not None and ret["dry_minus_no_dry"]["M"]["lo"]>0:
        ret["incremental_compensation"]=interval((D[0]+D[1])/D[2],np.divide(db[:,0]+db[:,1],db[:,2],out=np.full(len(db),np.nan),where=db[:,2]>0))
    else:ret["incremental_compensation"]=None
    return ret
out["primary"]=summary(q);out["same_plot"]=summary(q,True)
out["stable_expansion"]=summary(q[q.TPHa_Match_percent>=.95])
out["east"]=summary(q[q.LON>=-100]);out["west"]=summary(q[q.LON< -100])
save()
print(json.dumps(out,allow_nan=False),flush=True)
