import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_drought_geography");O.mkdir(parents=True,exist_ok=True)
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
assert src=="64a547269b46dd40704a64625302be4533558b9e7167a46bd147e5ace9228688"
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
c=Path("build/archived-climate/gpcc.nc");ch=hashlib.sha256(c.read_bytes()).hexdigest()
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

previous=json.loads(Path("results/fia_biomass_compensation_v1_20261207.json").read_text())
assert len(q)==92752 and q.pltID.nunique()==53030 and q.cell.nunique()==154
assert out["source_sha256"]==previous["source_sha256"]
assert out["filters"]==previous["filters"]
q["ordinal"]=np.arange(len(q));q["H"]=q.N+q.M
q["A_H"]=q.H.clip(lower=0);q["A_T"]=q["T"].clip(lower=0)
q["O_H"]=np.minimum(q.A_H,q.M);q["O_T"]=np.minimum(q.A_T,q.M)
q["negative_H"]=(q.H<0).astype(float);q["negative_T"]=(q["T"]<0).astype(float)
out["coordinate_recurrence"]={"plots":int(q.pltID.nunique()),"multi_cell_plots":int((q.groupby("pltID").cell.nunique()>1).sum())}
q["i"]=q.cell.str.split("|",regex=False).str[0].astype(int);q["j"]=q.cell.str.split("|",regex=False).str[1].astype(int)
q["block"]=(q.i//2).astype(str)+"|"+(q.j//2).astype(str)
q["center_lon"]=((lon[q.j.to_numpy()]+180)%360)-180
out["coordinate_recurrence"]["multi_block_plots"]=int((q.groupby("pltID").block.nunique()>1).sum())

pool=json.loads(Path("results/fia_spatial_pooling_v1_20261208.json").read_text())
assert out["filters"]==pool["filters"] and src==pool["source_sha256"]
q["Lneg"]=(-q.H).clip(lower=0);q["D"]=q.M-q.O_H;q["S"]=q.A_H-q.O_H;q["D_T"]=q.M-q.O_T
assert np.allclose(q.N,q.S-q.D-q.Lneg,atol=1e-8)
q["logB"]=np.log(q.B_plt_t1_MgHa);q["logage"]=np.log(q.STDAGE_t1);n0=pd.to_numeric(q.nTrees_t1,errors="coerce");q["logn"]=np.log(n0.where(n0>0))
q["year"]=((q.MEASTIME_t1+q.MEASTIME_t2)/2-2010)/10;q["year2"]=q.year**2;q["dt"]=q.REMPER
a=list(Path("build/pooling").rglob("broad_primary_cells.csv"));assert len(a)==1
c0=pd.read_csv(a[0]);assert len(c0)==204 and c0.cell.nunique()==102
out["cell_table_sha256"]=hashlib.sha256(a[0].read_bytes()).hexdigest()
a=list(Path("build/captured").rglob("soil.nc"));assert len(a)==1
out["soil_sha256"]=hashlib.sha256(a[0].read_bytes()).hexdigest();assert out["soil_sha256"]=="b6ae0b7a483a44ca4394779393a579ba549a48280a53ca9a6e1a2330fab1c5ae"
with xr.open_dataset(a[0]) as ds:
    soil=ds.soilw.rename({k:v for k,v in [("latitude","lat"),("longitude","lon")] if k in ds.soilw.dims}).transpose("time","lat","lon")
    soil=soil.sel(time=slice("1950-01-01","2019-12-31")).assign_coords(lon=soil.lon%360).sortby("lat").sortby("lon")
    soil=soil.sel(lat=slice(18,57),lon=slice(228,302))
    assert list(zip(soil.time.dt.year.to_numpy(),soil.time.dt.month.to_numpy()))==[(y,m) for y in range(1950,2020) for m in range(1,13)]
    out["soil_units"]=str(soil.attrs.get("units",""))
    soil=soil.where(soil.time.dt.month.isin([5,6,7,8,9]),drop=True).load()
    soil=soil.where((soil>=0)&(soil<=1000));mask=soil.notnull().all("time")
    sa=soil.where(mask).groupby("time.year").mean("time",skipna=False)
assert np.array_equal(sa.year,np.arange(1950,2020))
clim={};rows=[];fail={}
for cell in sorted(q.cell.unique()):
    i,j=map(int,cell.split("|"));la=float(lat[i]);lo=float(lon[j]%360)
    z=sa.where((sa.lat>=la-1.25)&(sa.lat<la+1.25)&(sa.lon>=lo-1.25)&(sa.lon<lo+1.25),drop=True)
    if min(z.sizes["lat"],z.sizes["lon"])==0:fail[cell]="outside grid";continue
    pix=int(z.notnull().all("year").sum())
    if pix<5:fail[cell]="fewer than five pixels";continue
    w=z.weighted(np.cos(np.deg2rad(z.lat))).mean(("lat","lon"),skipna=True).to_numpy();rain=A[10:80,i,j]
    w0=w[:51];r0=rain[:51]
    if not np.isfinite(w).all() or np.isfinite(r0).sum()<45 or np.nanstd(r0)<=1e-8 or w0.std()<=1e-8:fail[cell]="incomplete or invariant climate";continue
    clim[cell]=(float(w0.mean()),float(np.nanmean(r0)),(w0.mean()-w)/w0.std(),(np.nanmean(r0)-rain)/np.nanstd(r0))
    for k,y in enumerate(range(1950,2020)):
        if np.isfinite(rain[k]):rows.append({"cell":cell,"year":y,"soil":float(w[k]),"rain":float(rain[k]),"soil_z":float(clim[cell][2][k]),"rain_z":float(clim[cell][3][k]),"pixels":pix})
pd.DataFrame(rows).to_csv(O/"cell_year_moisture.csv.gz",index=False,compression="gzip")
out["climate_support"]={"available":len(clim),"primary_available":len(set(c0.cell)&set(clim)),"missing_primary":{k:fail.get(k,"unavailable") for k in sorted(set(c0.cell)-set(clim))},"failure_reasons":fail}
print("MOISTURE_SUPPORT",json.dumps(out["climate_support"]),flush=True)
rng=np.random.default_rng(20261208)
def iv(p,d):
    a=np.asarray(d);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def fit_arrays(X,Y,weights,blocks,names,ynames):
    p=X.shape[1];S=(X.T*weights)@X;T=(X.T*weights)@Y
    rank=int(np.linalg.matrix_rank(S))
    if rank<p:return {"status":"rank_deficient","rank":rank,"p":p}
    B=np.linalg.solve(S,T);D=np.full((2000,p,Y.shape[1]),np.nan)
    g=pd.Categorical(blocks).codes;ng=int(g.max()+1)
    xx=np.zeros((ng,p,p));xy=np.zeros((ng,p,Y.shape[1]))
    for i in range(ng):
        k=g==i;xx[i]=(X[k].T*weights[k])@X[k];xy[i]=(X[k].T*weights[k])@Y[k]
    for i in range(2000):
        c=rng.multinomial(ng,np.repeat(1/ng,ng));s=np.einsum("i,ijk->jk",c,xx)
        if np.linalg.matrix_rank(s)==p:D[i]=np.linalg.solve(s,np.einsum("i,ijk->jk",c,xy))
    return {"status":"estimated","rank":rank,"condition":float(np.linalg.cond(S)),"effects":{k:{y:iv(B[i,j],D[:,i,j]) for j,y in enumerate(ynames)} for i,k in enumerate(names)}}
# Cell-level geographic analysis uses the exact prior archived sufficient statistics.
c0["soil_normal"]=c0.cell.map({k:v[0] for k,v in clim.items()});c0["rain_normal"]=c0.cell.map({k:v[1] for k,v in clim.items()})
c=c0[c0.soil_normal.notna()&c0.rain_normal.gt(0)].copy()
c["D"]=c.M-c.O_H;c["D_T"]=c.M-c.O_T;c["S"]=c.A_H-c.O_H;c["Lneg"]=c.A_H-c.H
assert np.allclose(c.N,c.S-c.D-c.Lneg,atol=1e-8)
for k in ["H","T"]:
    c["pooled_D_"+k]=(c.M-c["A_"+k]).clip(lower=0)
    c["local_pct_"+k]=100*c["O_"+k]/c.M.replace(0,np.nan)
    c["pooled_pct_"+k]=100*(1-c["pooled_D_"+k]/c.M.replace(0,np.nan))
    c["gap_pct_"+k]=c["pooled_pct_"+k]-c["local_pct_"+k]
out["geography"]={}
absY=["H","G","R","M","D","D_T","S","Lneg","N","pooled_D_H","pooled_D_T"]
ratioY=["local_pct_H","pooled_pct_H","gap_pct_H","local_pct_T","pooled_pct_T","gap_pct_T"]
for label,d in [("primary",c),("min10",c[c.cell.isin(c.groupby("cell").plots.min().loc[lambda x:x>=10].index)])]:
    d=d.copy();n=d.cell.nunique();sup={"cells":int(n),"blocks":int(d.block.nunique()),"plots_by_group":{str(g):int(z.plots.sum()) for g,z in d.groupby("dry")},"normal_range_soil":[float(d.soil_normal.min()),float(d.soil_normal.max())],"normal_range_rain":[float(d.rain_normal.min()),float(d.rain_normal.max())]}
    sup["status"]="estimated" if n>=20 and sup["blocks"]>=10 else "descriptive_low_support"
    ret={"support":sup,"fits":{}}
    for k in ["soil","rain"]:
        v=d[k+"_normal"].to_numpy(float);v=np.log(v) if k=="rain" else v
        d[k+"_dry"]=(v.mean()-v)/v.std()
    for climvar in ["soil_dry","rain_dry"]:
        ret["fits"][climvar]={}
        for mode,ctrl in [("raw",[]),("latlon",["lat","lon"])]:
            ans={}
            for e in [0,1]:
                t=d[d.dry==e].sort_values("cell");names=["intercept",climvar]+ctrl
                X=t[[climvar]+ctrl].to_numpy(float,copy=True)
                if ctrl:X[:,1:]=(X[:,1:]-X[:,1:].mean(0))/np.where(X[:,1:].std(0)>1e-12,X[:,1:].std(0),1)
                X=np.column_stack([np.ones(len(X)),X]);ans[str(e)]={}
                for lab,g in [("cell",t.cell),("block",t.block)]:
                    ans[str(e)][lab]={"absolute":fit_arrays(X,t[absY].to_numpy(float),np.ones(len(t)),g,names,absY),"ratios":fit_arrays(X,t[ratioY].fillna(0).to_numpy(float),t.M.to_numpy(float),g,names,ratioY)}
                    f=ans[str(e)][lab]["ratios"]
                    if f["status"]=="estimated":
                        for v in ["H","T"]:
                            a=f["effects"][climvar];assert np.isclose(a["local_pct_"+v]["estimate"],a["pooled_pct_"+v]["estimate"]-a["gap_pct_"+v]["estimate"],atol=1e-8)
            ret["fits"][climvar][mode]=ans
    out["geography"][label]=ret;d.to_csv(O/(label+"_cells.csv"),index=False)
    print("GEOGRAPHY_SUPPORT",label,json.dumps(sup),flush=True)
# Exact point decomposition of existing east-west contrast (not mediation).
reg={}
for e in [0,1]:
    t=c0[c0.dry==e];a={}
    for k,ix in [("east",t.lon>=-100),("west",t.lon< -100)]:
        x=t[ix];m=x.M.mean();cap=np.minimum(x.A_H,x.M).mean();o=x.O_H.mean()
        a[k]={"local_pct":100*o/m,"pooled_pct":100*cap/m,"gap_pct":100*(cap-o)/m,"M":float(m),"H":float(x.H.mean())}
    a["east_minus_west"]={k:a["east"][k]-a["west"][k] for k in a["east"]};reg[str(e)]=a
out["geographic_budget_identity"]=reg
# Within-plot repeated interval analysis.
vals=[]
for row in q.itertuples(index=False):
    s=int(np.ceil(row.MEASTIME_t1));e=int(np.floor(row.MEASTIME_t2));v=clim.get(row.cell)
    if v is None or s<1950 or e>2020 or e-s<3:vals.append([np.nan,np.nan]);continue
    a=v[2][s-1950:e-1950];b=v[3][s-1950:e-1950]
    vals.append([float(a.mean()),float(b.mean())] if np.isfinite(a).all() and np.isfinite(b).all() else [np.nan,np.nan])
q[["soil_anomaly","rain_anomaly"]]=np.asarray(vals)
d=q[np.isfinite(q[["soil_anomaly","rain_anomaly","logB","logage","logn"]]).all(axis=1)].copy()
out["temporal_input"]={"intervals":len(d),"plots":int(d.pltID.nunique()),"cells":int(d.cell.nunique())}
Y=["H","G","R","M","D","D_T","S","Lneg","N"]
def temporal(d,paired):
    d=d.copy()
    if paired:
        g=d.groupby("pltID").dry.nunique();d=d[d.pltID.isin(g[g==2].index)].copy()
    n=d.groupby("pltID").size();v=d.groupby("pltID")[["soil_anomaly","rain_anomaly"]].std().max(axis=1)
    d=d[d.pltID.isin(n[(n>=2)&(v>1e-10)].index)].copy()
    assert d.empty or d.groupby("pltID").cell.nunique().max()==1
    n=d.groupby("pltID").size();nc=d.drop_duplicates("pltID").groupby("cell").size();w=1/(d.pltID.map(n).to_numpy()*d.cell.map(nc).to_numpy())
    s={"intervals":len(d),"plots":int(d.pltID.nunique()),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"paired_binary":paired}
    s["status"]="estimated" if s["cells"]>=20 and s["blocks"]>=10 and s["plots"]>=100 else "descriptive_low_support"
    ret={"support":s,"fits":{}}
    if len(d)==0:return ret
    for name,cols in [("joint",["soil_anomaly","rain_anomaly"]),("soil_only",["soil_anomaly"]),("rain_only",["rain_anomaly"]),("joint_stand",["soil_anomaly","rain_anomaly","logB","logage","logn"])]:
        terms=cols+["year","year2","dt"];p=len(terms)
        t=d[terms+Y].to_numpy(float);co=pd.Categorical(d.pltID).codes
        mu=np.zeros((int(co.max()+1),t.shape[1]));np.add.at(mu,co,t*w[:,None]);mu/=np.bincount(co,weights=w)[:,None]
        t=t-mu[co];X=t[:,:p];yy=t[:,p:];ans={}
        for lab,g in [("cell",d.cell),("block",d.block)]:
            ans[lab]=fit_arrays(X,yy,w,g,terms,Y)
            if ans[lab]["status"]=="estimated":
                for term,v in ans[lab]["effects"].items():assert np.isclose(v["N"]["estimate"],v["S"]["estimate"]-v["D"]["estimate"]-v["Lneg"]["estimate"],atol=1e-8)
        ret["fits"][name]=ans
    return ret
out["temporal"]={"all_repeated":temporal(d,False),"binary_paired":temporal(d,True)}
out["status"]="complete";out["new_sealed_284b_endpoints"]=0
save()
print("DROUGHT_GEOGRAPHY_RESULT",json.dumps(out,allow_nan=False),flush=True)
