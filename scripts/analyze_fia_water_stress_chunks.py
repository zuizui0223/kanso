import json,hashlib,time,math
from pathlib import Path
from urllib.parse import urlencode
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/water_stress");O.mkdir(parents=True,exist_ok=True)
root=Path("build/prior")
prior=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
files=sorted(root.rglob("*_plots.csv.gz"))
assert {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}==prior["input_file_sha256"]
q=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
assert len(q)==17455 and q.strict.sum()==13645 and q.near.sum()==15861
out={"source_receipts":{},"input_rows":len(q),"new_sealed_284b_endpoints":0}
def save():
    (O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
def get(url,p):
    for a in range(3):
        try:
            h=hashlib.sha256()
            with requests.get(url,stream=True,timeout=(25,100)) as r:
                r.raise_for_status()
                with p.open("wb") as f:
                    for c in r.iter_content(1<<20):f.write(c);h.update(c)
            return {"url":url,"sha256":h.hexdigest(),"bytes":p.stat().st_size}
        except requests.RequestException as e:
            print("transfer_retry",a,url,str(e),flush=True)
            if a==2:raise
            time.sleep(2**a)
def source(label,path,var):
    captures=list(Path("build/captured").rglob(label+".nc"))
    if captures:
        assert len(captures)==1
        p=captures[0];rec=json.loads((p.parent/"receipt.json").read_text())
        assert rec["source_path"]==path and hashlib.sha256(p.read_bytes()).hexdigest()==rec["sha256"]
        with xr.open_dataset(p) as ds:z=ds[var].transpose("time","lat","lon").load()
        assert list(zip(z.time.dt.year.to_numpy(),z.time.dt.month.to_numpy()))==[(y,m) for y in range(1950,2020) for m in range(1,13)]
        out["source_receipts"][label]=rec;save()
        return z
    # Fixed bounding box and time coverage. Same named source only.
    args={"var":var,"north":52,"south":24,"west":-105,"east":-60,"horizStride":1,"time_start":"1950-01-01T00:00:00Z","time_end":"2019-12-31T23:59:59Z","timeStride":1,"accept":"netcdf4"}
    urls=["https://psl.noaa.gov/thredds/ncss/grid/"+path+"?"+urlencode(args)]
    if label=="soil":
        # ERDDAP same dataset, exact times checked after decoding.
        urls+=["https://upwell.pfeg.noaa.gov/erddap/griddap/noaa_psl_fd1c_3970_e940.nc?soilw%5B(1950-01-01T00:00:00Z):1:(2019-12-01T00:00:00Z)%5D%5B(52):1:(24)%5D%5B(255):1:(300)%5D"]
    urls+=["https://psl.noaa.gov/thredds/fileServer/"+path]
    failures=[]
    for url in urls:
        p=O/(label+".nc")
        try:
            rec=get(url,p)
            with xr.open_dataset(p) as ds:
                z=ds[var]
                rename={k:v for k,v in [("latitude","lat"),("longitude","lon")] if k in z.dims}
                z=z.rename(rename).transpose("time","lat","lon")
                z=z.sel(time=slice("1950-01-01","2019-12-31"))
                z=z.assign_coords(lon=(z.lon%360)).sortby("lat").sortby("lon")
                z=z.where((z.lat>=23)&(z.lat<=53)&(z.lon>=254)&(z.lon<=301),drop=True).load()
                dates=list(zip(z.time.dt.year.to_numpy().tolist(),z.time.dt.month.to_numpy().tolist()))
                assert dates==[(y,m) for y in range(1950,2020) for m in range(1,13)],("dates",len(dates),dates[:2],dates[-2:])
                assert len(z.lat)>=8 and len(z.lon)>=12 and float(z.lat.min())<=26 and float(z.lat.max())>=50 and float(z.lon.min())<=257 and float(z.lon.max())>=298
                unit=str(z.attrs.get("units","")).lower()
                if label=="soil":assert unit in ["mm","millimeters","millimeter"],unit
                if label=="air":assert unit in ["degc","degree_celsius","degrees_celsius","celsius","deg_c"],unit
                if label=="rh":assert unit in ["%","percent","percentage"],unit
                rec.update({"units":unit,"dims":list(z.shape),"lat_range":[float(z.lat.min()),float(z.lat.max())],"lon_range":[float(z.lon.min()),float(z.lon.max())],"failed_attempts":failures,"dataset_title":str(ds.attrs.get("title",ds.attrs.get("dataset_title","")))})
                out["source_receipts"][label]=rec
                save()
                print("SOURCE_RECEIPT",label,json.dumps(rec),flush=True)
                return z
        except Exception as e:
            failures.append({"url":url,"error":str(e)});print("source_attempt_failed",label,str(e),flush=True)
    out["source_receipts"][label]={"status":"unresolved","attempts":failures};save();return None
gp=Path("build/archived-climate/gpcc.nc")
assert hashlib.sha256(gp.read_bytes()).hexdigest()=="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff"
with xr.open_dataset(gp) as ds:
    gpz=ds.precip.transpose("time","lat","lon");lat=gpz.lat.to_numpy();lon=gpz.lon.to_numpy()
    yy=gpz.time.dt.year.to_numpy();mm=gpz.time.dt.month.to_numpy()
    gpar=[];rawgp=gpz.to_numpy()
    for y in range(1940,2020):
        a=rawgp[yy==y].astype(float)
        gpar.append(np.where(np.isfinite(a).all(0)&(a>=0).all(0),a.sum(0),np.nan) if len(a)==12 and len(set(mm[yy==y]))==12 else np.full((len(lat),len(lon)),np.nan))
gpar=np.stack(gpar);gpth=np.nanquantile(gpar[:61],.1,axis=0)
soil=source("soil","Datasets/cpcsoil/soilw.mon.mean.v2.nc","soilw")
air=source("air","Datasets/ncep.reanalysis/Monthlies/surface/air.sig995.mon.mean.nc","air")
rh=source("rh","Datasets/ncep.reanalysis/Monthlies/surface/rhum.sig995.mon.mean.nc","rhum")
if soil is None or air is None or rh is None:
    out["status"]="unresolved_climate_source";save();print("WATER_STRESS_RESULT",json.dumps(out,allow_nan=False),flush=True);raise SystemExit(0)
air,rh=xr.align(air,rh,join="exact")
vpd=.6108*np.exp(17.27*air/(air+237.3))*(1-rh/100)
vpd=vpd.where((air>=-80)&(air<=65)&(rh>=0)&(rh<=100))
season=lambda z:z.where(z.time.dt.month.isin([5,6,7,8,9]),drop=True).groupby("time.year").mean("time",skipna=False)
# mask soil pixels only by physical validity of all growing-season months
ss=soil.where(soil.time.dt.month.isin([5,6,7,8,9]),drop=True)
ss=ss.where((ss>=0)&(ss<=1000))
sm=ss.notnull().all("time")
sa=season(soil.where(sm));va=season(vpd)
years=np.arange(1950,2020)
assert np.array_equal(sa.year,years) and np.array_equal(va.year,years)
clim={};rows=[]
for cell in sorted(q.cell.unique()):
    i,j=map(int,cell.split("|"));la=float(lat[i]);lo=float(lon[j]%360)
    z=sa.where((sa.lat>=la-1.25)&(sa.lat<la+1.25)&(sa.lon>=lo-1.25)&(sa.lon<lo+1.25),drop=True)
    pixels=int(z.notnull().all("year").sum())
    if pixels<5:continue
    water=z.weighted(np.cos(np.deg2rad(z.lat))).mean(("lat","lon"),skipna=True).to_numpy()
    demand=va.interp(lat=la,lon=lo).to_numpy()
    if not np.isfinite(water).all() or not np.isfinite(demand).all():continue
    w0=water[:51];v0=demand[:51]
    if w0.std()<=1e-8 or v0.std()<=1e-8:continue
    wt=float(np.quantile(w0,.1));vt=float(np.quantile(v0,.9))
    dryS=water<=wt;dryV=demand>=vt
    clim[cell]=(dryS,dryV,(w0.mean()-water)/w0.std(),(demand-v0.mean())/v0.std())
    rows.extend({"cell":cell,"year":int(y),"soil":float(water[k]),"vpd_proxy":float(demand[k]),"soil_low":bool(dryS[k]),"vpd_high":bool(dryV[k]),"soil_p10":wt,"vpd_p90":vt,"soil_pixels":pixels} for k,y in enumerate(years))
pd.DataFrame(rows).to_csv(O/"cell_year_climate.csv.gz",index=False,compression="gzip")
out["climate_cells"]=len(clim);out["input_cells"]=int(q.cell.nunique())
ex=[]
for row in q.itertuples(index=False):
    cell=row.cell;i,j=map(int,cell.split("|"));s=int(row.y0)+1;e=int(row.y0+row.dt)
    a=gpar[s-1940:e-1940,i,j]
    assert int((a<=gpth[i,j]).sum())==int(row.dry_count),("GPCC mismatch",cell,s,e)
    if cell not in clim:ex.append([np.nan]*6);continue
    sl=slice(s-1950,e-1950);u,v,uz,vz=clim[cell]
    ex.append([u[sl].mean(),v[sl].mean(),(u[sl]&v[sl]).mean(),(a<=gpth[i,j]).mean(),uz[sl].mean(),vz[sl].mean()])
q[["soil_frac","vpd_frac","compound","precip_frac","soil_z","vpd_z"]]=np.array(ex)
q=q[np.isfinite(q[["soil_frac","vpd_frac","compound","precip_frac","soil_z","vpd_z"]]).all(axis=1)].copy()
out["matched_climate_rows"]=len(q);out["matched_cells"]=int(q.cell.nunique())
q["soil_any"]=(q.soil_frac>0).astype(int);q["vpd_any"]=(q.vpd_frac>0).astype(int);q["group"]=2*q.soil_any+q.vpd_any
q["logB"]=np.log(q.B0);q["logn"]=np.log(q.n0);q["year"]=(q.y0-2010)/10;q["year2"]=q.year**2
q["unresolved"]=q.U1-q.U0
Y=["G","R","M","N","A","within","cross","unreplaced","A0","A1","A2","Q","unresolved"]
C=["year","year2","dt","logB","logn","logdiv","large_share"]
for k in ["soil_frac","vpd_frac","precip_frac","compound"]:q[k]=q[k]*10
rng=np.random.default_rng(20261207)
def iv(p,b):
    a=np.asarray(b);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def fit(d,terms,cluster="cell",loo=False):
    names=terms+C;z=d[names+Y].to_numpy(float)
    w=1/d.groupby("cell").cell.transform("size").to_numpy(float)
    cc=pd.Categorical(d.cell);co=cc.codes
    mu=np.zeros((len(cc.categories),z.shape[1]));np.add.at(mu,co,z*w[:,None]);mu/=np.bincount(co,weights=w)[:,None]
    z=z-mu[co];x=z[:,:len(names)];y=z[:,len(names):]
    gc=pd.Categorical(d[cluster]);xx=[];xy=[]
    for k in range(len(gc.categories)):
        m=gc.codes==k;xx.append((x[m].T*w[m])@x[m]);xy.append((x[m].T*w[m])@y[m])
    xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0);p=len(names);rank=int(np.linalg.matrix_rank(S))
    ret={"rank":rank,"parameters":p,"clusters":len(xx),"condition":float(np.linalg.cond(S)) if rank==p else None}
    if rank<p:return {**ret,"status":"rank_deficient"}
    B=np.linalg.solve(S,T);D=np.full((2000,p,len(Y)),np.nan)
    for k in range(2000):
        a=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));s=np.einsum("i,ijk->jk",a,xx)
        if np.linalg.matrix_rank(s)==p:D[k]=np.linalg.solve(s,np.einsum("i,ijk->jk",a,xy))
    ret["status"]="estimated";ret["terms"]={k:{v:iv(B[i,j],D[:,i,j]) for j,v in enumerate(Y)} for i,k in enumerate(names)}
    assert np.allclose(B[:,3],B[:,0]+B[:,1]-B[:,2]-B[:,Y.index("Q")]+B[:,Y.index("unresolved")],atol=1e-8)
    if loo:
        v=[]
        for k in range(len(xx)):
            s=S-xx[k]
            if np.linalg.matrix_rank(s)==p:v.append(np.linalg.solve(s,T-xy[k]))
        if v:
            v=np.array(v);ret["loo"]={k:{y:[float(v[:,i,Y.index(y)].min()),float(v[:,i,Y.index(y)].max())] for y in ["G","R","M","N"]} for i,k in enumerate(terms)}
    return ret
def categories(d):
    n=d.groupby(["cell","group"]).size().unstack().reindex(columns=[0,1,2,3]).fillna(0)
    d=d[d.cell.isin(n.index[(n>=5).all(axis=1)])]
    if not len(d):return {"status":"no_common_strata"}
    cols=Y+["M","A"] if False else Y
    b=d.groupby(["cell","group"])[cols].mean().unstack()
    X=np.stack([b.xs(k,level="group",axis=1)[cols].to_numpy() for k in range(4)],axis=1)
    v=X.mean(0);bs=X[rng.integers(len(X),size=(2000,len(X)))].mean(1)
    ratio=lambda a,b:np.divide(a,b,out=np.full(np.shape(a),np.nan),where=b>0)
    r=ratio(v[:,Y.index("within")]+v[:,Y.index("cross")],v[:,2]);rb=ratio(bs[:,:,Y.index("within")]+bs[:,:,Y.index("cross")],bs[:,:,2])
    c=ratio(v[:,Y.index("cross")],v[:,2]);cb=ratio(bs[:,:,Y.index("cross")],bs[:,:,2])
    ret={"cells":len(b),"plots":len(d),"groups_n":{str(k):int(v) for k,v in d.group.value_counts().items()},"status":"estimated" if len(b)>=20 and min(d.group.value_counts())>=100 else "descriptive_low_support","groups":{},"contrasts":{}}
    for k in range(4):
        ret["groups"][str(k)]={**{y:iv(v[k,i],bs[:,k,i]) for i,y in enumerate(Y)},"offset_ratio":iv(r[k],rb[:,k]),"cross_ratio":iv(c[k],cb[:,k])}
        if k:ret["contrasts"][str(k)+"_minus_0"]={**{y:iv(v[k,i]-v[0,i],bs[:,k,i]-bs[:,0,i]) for i,y in enumerate(Y)},"offset_ratio":iv(r[k]-r[0],rb[:,k]-rb[:,0]),"cross_ratio":iv(c[k]-c[0],cb[:,k]-cb[:,0])}
    return ret
def panel(d):
    if not len(d):return {"status":"no_data"}
    n=d.groupby("cell").size();d=d[d.cell.isin(n[n>=10].index)].copy()
    if not len(d):return {"status":"no_cells"}
    w=1/d.groupby("cell").cell.transform("size").to_numpy()
    terms=["soil_frac","vpd_frac","precip_frac"];x=d[terms]-d.groupby("cell")[terms].transform("mean");a=x.to_numpy()
    cov=(a.T*w)@a/w.sum();sd=np.sqrt(np.diag(cov));corr=cov/np.outer(sd,sd)
    group={str(k):int(v) for k,v in d.group.value_counts().items()}
    ret={"plots":len(d),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"groups_n":group,"soil_any_n":{str(k):int(v) for k,v in d.soil_any.value_counts().items()},"vpd_any_n":{str(k):int(v) for k,v in d.vpd_any.value_counts().items()},"within_cell_corr":corr.tolist(),"exposure_mean":{k:float(np.average(d[k],weights=w)) for k in terms+["compound"]},"status":"estimated" if d.cell.nunique()>=20 and d.soil_any.nunique()==2 and d.vpd_any.nunique()==2 and min(d.soil_any.value_counts())>=100 and min(d.vpd_any.value_counts())>=100 else "descriptive_low_support"}
    ret["concordance"]={k:float(np.average((d[k]>0)==(d.precip_frac>0),weights=w)) for k in ["soil_frac","vpd_frac"]}
    ret["joint"]=fit(d,terms,loo=True);ret["block"]=fit(d,terms,"block")
    ret["single"]={k:fit(d,[k]) for k in terms}
    ret["compound_joint"]=fit(d,terms+["compound"])
    ret["anomaly"]=fit(d,["soil_z","vpd_z","precip_frac"])
    ret["categories"]=categories(d)
    return ret
out["status"]="complete"
out["strict"]=panel(q[q.strict]);out["near"]=panel(q[q.near])
q.to_csv(O/"matched_exposures.csv.gz",index=False,compression="gzip")
save();print("WATER_STRESS_RESULT",json.dumps(out,allow_nan=False),flush=True)
