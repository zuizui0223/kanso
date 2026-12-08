import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_climate_sensitivity");O.mkdir(parents=True,exist_ok=True)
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

prev=json.loads(Path("results/fia_drought_geography_v1_20261208.json").read_text())
assert out["filters"]==prev["filters"] and src==prev["source_sha256"]
cf=list(Path("build/moisture").rglob("cell_year_moisture.csv.gz"));assert len(cf)==1
out["climate_table_sha256"]=hashlib.sha256(cf[0].read_bytes()).hexdigest()
cl=pd.read_csv(cf[0]);assert cl.cell.nunique()==151 and not cl.duplicated(["cell","year"]).any()
clim={};err=[]
for cell,d in cl.groupby("cell"):
    d=d.sort_values("year")
    i,j=map(int,cell.split("|"));yy=d.year.to_numpy(int)
    assert np.all((yy>=1950)&(yy<=2019))
    rain=A[10:80,i,j];r0=rain[:51];rm=float(np.nanmean(r0));rs=float(np.nanstd(r0))
    assert np.isfinite(r0).sum()>=45 and rm>0 and rs>0
    assert np.allclose(d.rain,rain[yy-1950],rtol=1e-9,atol=1e-8)
    assert np.allclose(d.rain_z,(rm-d.rain)/rs,rtol=1e-8,atol=1e-7)
    x=d.soil_z.to_numpy(float);y=d.soil.to_numpy(float)
    co=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0];sm=float(co[0]);ss=float(-co[1]);assert ss>0
    # source stored float32 modeled soil; allow roundoff from original affine calculation.
    er=float(np.max(np.abs(x-(sm-y)/ss)));assert er<1e-4
    if (yy<=2000).sum()==51:
        assert np.isclose(sm,d.loc[d.year<=2000,"soil"].mean(),atol=1e-3)
    e=np.full((70,3),np.nan);e[yy-1950,0]=d.soil_z;e[yy-1950,1]=d.rain_z;e[yy-1950,2]=(rm-d.rain)/rm*10
    clim[cell]=(sm,rm,e,ss,rs);err.append(er)
out["climate_audit"]={"cells":len(clim),"max_soil_z_reconstruction_error":max(err),"source_run":48050495158,"artifact":16163026963}
vals=[]
for row in q.itertuples(index=False):
    a=int(np.ceil(row.MEASTIME_t1));b=int(np.floor(row.MEASTIME_t2));v=clim.get(row.cell)
    if v is None or a<1950 or b>2020 or b-a<3:vals.append([np.nan]*3);continue
    z=v[2][a-1950:b-1950]
    vals.append(z.mean(0) if np.isfinite(z).all() else [np.nan]*3)
q[["soil_anomaly","rain_anomaly","rain_prop10"]]=np.asarray(vals)
q["soil_normal"]=q.cell.map({k:v[0] for k,v in clim.items()});q["rain_normal"]=q.cell.map({k:v[1] for k,v in clim.items()})
q["center_lat"]=lat[q.i.to_numpy()]
d=q[np.isfinite(q[["soil_anomaly","rain_anomaly","rain_prop10","logB","logage","logn"]]).all(axis=1)].copy()
assert len(d)==prev["temporal_input"]["intervals"] and d.pltID.nunique()==prev["temporal_input"]["plots"] and d.cell.nunique()==prev["temporal_input"]["cells"]
d["plot_key"]=pd.factorize(d.pltID,sort=True)[0]
assert d.groupby("plot_key").cell.nunique().max()==1
d["O"]=d.O_H
out["matched_input"]={"intervals":len(d),"plots":int(d.plot_key.nunique()),"cells":int(d.cell.nunique())}
dest=O/"anonymous_intervals.csv.gz"
d[["plot_key","ordinal","cell","block","dry","dry_fraction","year","year2","dt","logB","logage","logn","soil_normal","rain_normal","soil_anomaly","rain_anomaly","rain_prop10","H","G","R","M","D","D_T","S","Lneg","N","O","T"]].to_csv(dest,index=False,compression="gzip")
out["anonymous_intervals_sha256"]=hashlib.sha256(dest.read_bytes()).hexdigest()
rng=np.random.default_rng(20261208)
Y=["H","G","R","M","D","D_T","S","Lneg","N","O"]
def iv(p,b):
    a=np.asarray(b);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def cohort(d,paired):
    d=d.copy()
    if paired:
        g=d.groupby("plot_key").dry.nunique();d=d[d.plot_key.isin(g[g==2].index)]
    n=d.groupby("plot_key").size();v=d.groupby("plot_key")[["soil_anomaly","rain_anomaly"]].std().max(axis=1)
    d=d[d.plot_key.isin(n[(n>=2)&(v>1e-10)].index)].copy()
    n=d.groupby("plot_key").size();nc=d.drop_duplicates("plot_key").groupby("cell").size()
    d["w"]=1/(d.plot_key.map(n)*d.cell.map(nc))
    sup={"intervals":len(d),"plots":int(d.plot_key.nunique()),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"paired_binary":paired}
    old=prev["temporal"]["binary_paired" if paired else "all_repeated"]["support"]
    for k in ["intervals","plots","cells","blocks"]:assert sup[k]==old[k],(k,sup,old)
    sup["status"]="estimated" if sup["cells"]>=20 and sup["blocks"]>=10 and sup["plots"]>=100 else "descriptive_low_support"
    return d,sup
def fit(d,chronic,rain,stand=False,space=False,single=False):
    d=d.copy()
    cells=d.drop_duplicates("cell").sort_values("cell")
    c=cells[chronic].to_numpy(float);c=np.log(c) if chronic=="rain_normal" else c
    mu=float(c.mean());sd=float(c.std());assert sd>0
    d["chronic"]=(mu-(np.log(d[chronic]) if chronic=="rain_normal" else d[chronic]))/sd
    d["rain"]=d[rain];d["soil"]=d.soil_anomaly
    d["rain_x"]=d.rain*d.chronic;d["soil_x"]=d.soil*d.chronic
    terms=["rain","rain_x"] if single else ["rain","soil","rain_x","soil_x"]
    terms+=["year","year2","dt"]
    if stand:terms+=["logB","logage","logn"]
    if space:
        for k in ["center_lat","center_lon"]:
            z=cells[k].to_numpy(float);a=(d[k]-z.mean())/z.std()
            for m in ["rain","soil"]:
                v=m+"_x_"+k;d[v]=d[m]*a;terms.append(v)
    # Center within physical plot using exact fixed weights.
    a=d[terms+Y].to_numpy(float);w=d.w.to_numpy(float);code=pd.Categorical(d.plot_key).codes
    z=np.zeros((int(code.max()+1),a.shape[1]));np.add.at(z,code,a*w[:,None]);z/=np.bincount(code,weights=w)[:,None]
    a=a-z[code];p=len(terms);X=a[:,:p];y=a[:,p:]
    i=terms.index("rain");j=terms.index("rain_x");out={"chronic":chronic,"rain":rain,"chronic_center":mu,"chronic_sd":sd,"terms":terms,"chron_range":[float(d.chronic.min()),float(d.chronic.max())],"fits":{}}
    # Descriptive overlap, no thresholds used in estimation.
    cc=d.drop_duplicates("cell")[["cell","chronic"]];cuts=np.quantile(cc.chronic,[1/3,2/3]);d["tercile"]=np.digitize(d.chronic,cuts,right=True)
    out["overlap"]={}
    for k,t in d.groupby("tercile"):
        r=t[rain].to_numpy(float);idx=t.index
        out["overlap"][str(k)]={"cells":int(t.cell.nunique()),"plots":int(t.plot_key.nunique()),"intervals":len(t),"rain_quantiles":np.quantile(r,[.05,.25,.5,.75,.95]).tolist(),"chronic_range":[float(t.chronic.min()),float(t.chronic.max())],"rain_within_plot_sd_mean":float(t.groupby("plot_key")[rain].std().mean())}
    def audit(B):
        assert np.allclose(B[...,Y.index("N")],B[...,Y.index("S")]-B[...,Y.index("D")]-B[...,Y.index("Lneg")],atol=1e-8)
        assert np.allclose(B[...,Y.index("H")],B[...,Y.index("G")]+B[...,Y.index("R")],atol=1e-8)
        assert np.allclose(B[...,Y.index("M")],B[...,Y.index("O")]+B[...,Y.index("D")],atol=1e-8)
    for lab in ["cell","block"]:
        g=pd.Categorical(d[lab]);n=len(g.categories);xx=[];xy=[]
        for k in range(n):
            m=g.codes==k;xx.append((X[m].T*w[m])@X[m]);xy.append((X[m].T*w[m])@y[m])
        xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0);rank=int(np.linalg.matrix_rank(S))
        if rank<p:out["fits"][lab]={"status":"rank_deficient","rank":rank,"p":p};continue
        B=np.linalg.solve(S,T);audit(B);dr=np.full((2000,p,len(Y)),np.nan)
        for k in range(2000):
            c=rng.multinomial(n,np.repeat(1/n,n));s=np.einsum("i,ijk->jk",c,xx)
            if np.linalg.matrix_rank(s)==p:dr[k]=np.linalg.solve(s,np.einsum("i,ijk->jk",c,xy))
        audit(dr[np.isfinite(dr).all(axis=(1,2))])
        res={"status":"estimated","clusters":n,"condition":float(np.linalg.cond(S)),"effects":{k:{v:iv(B[a,b],dr[:,a,b]) for b,v in enumerate(Y)} for a,k in enumerate(terms)}}
        res["rain_slopes"]={str(k):{v:iv(B[i,b]+k*B[j,b],dr[:,i,b]+k*dr[:,j,b]) for b,v in enumerate(Y)} for k in [-1,0,1]}
        res["rain_dry_minus_wet"]={v:iv(2*B[j,b],2*dr[:,j,b]) for b,v in enumerate(Y)}
        if not single:
            a=terms.index("soil");b=terms.index("soil_x");res["soil_slopes"]={str(k):{v:iv(B[a,t]+k*B[b,t],dr[:,a,t]+k*dr[:,b,t]) for t,v in enumerate(Y)} for k in [-1,0,1]}
        valid=np.isfinite(dr[:,i,Y.index("D")])&np.isfinite(dr[:,j,Y.index("D")])
        res["boot_corr_rain_D_main_interaction"]=float(np.corrcoef(dr[valid,i,Y.index("D")],dr[valid,j,Y.index("D")])[0,1]) if valid.sum()>10 else None
        loo=[]
        for k in range(n):
            if np.linalg.matrix_rank(S-xx[k])==p:loo.append(np.linalg.solve(S-xx[k],T-xy[k])[j])
        res["rain_interaction_loo"]={v:[float(np.min(np.array(loo)[:,b])),float(np.max(np.array(loo)[:,b]))] for b,v in enumerate(Y)} if loo else {}
        out["fits"][lab]=res
    return out
d0,s0=cohort(d,False);d1,s1=cohort(d,True);out["support"]={"all_repeated":s0,"binary_paired":s1}
print("INTERACTION_SUPPORT",json.dumps(out["support"]),flush=True)
out["panels"]={}
for name,data,normal,rain,stand,space,single in [
    ("primary",d0,"soil_normal","rain_anomaly",False,False,False),
    ("stand",d0,"soil_normal","rain_anomaly",True,False,False),
    ("paired",d1,"soil_normal","rain_anomaly",False,False,False),
    ("paired_stand",d1,"soil_normal","rain_anomaly",True,False,False),
    ("rain_normal",d0,"rain_normal","rain_anomaly",False,False,False),
    ("proportional_rain",d0,"soil_normal","rain_prop10",False,False,False),
    ("spatial",d0,"soil_normal","rain_anomaly",False,True,False),
    ("rain_only",d0,"soil_normal","rain_anomaly",False,False,True)]:
    out["panels"][name]=fit(data,normal,rain,stand,space,single)
    print("INTERACTION_PANEL",name,flush=True)
out["status"]="complete";out["new_sealed_284b_endpoints"]=0
save()
print("CLIMATE_SENSITIVITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
