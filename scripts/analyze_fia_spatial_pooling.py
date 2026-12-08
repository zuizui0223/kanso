import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_spatial_pooling");O.mkdir(parents=True,exist_ok=True)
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
rng=np.random.default_rng(20261208)
def iv(p,b):
    a=np.asarray(b);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def ratio(a,b):return 100*a/b if b>1e-12 else np.nan
def build(d,variants,min_n=1,paired=False,plot="pltID"):
    y=["M","N","H","R","G","E"]+[v for k in variants for v in ["A_"+k,"O_"+k]]+["negative_H","negative_T"]
    a=d.groupby(["cell",plot,"dry"])[y].mean().reset_index()
    if paired:
        n=a.groupby(["cell",plot]).dry.nunique()
        a=a.set_index(["cell",plot]).loc[n[n==2].index].reset_index()
    n=a.groupby(["cell","dry"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    cells=sorted(n.index[(n>=min_n).all(axis=1)])
    a=a[a.cell.isin(cells)].copy()
    keep=d.merge(a[["cell",plot,"dry"]],on=["cell",plot,"dry"],validate="many_to_one")
    for k in variants:a["P_"+k]=np.minimum(a["A_"+k],a.M)
    keys=y+["P_"+k for k in variants]
    g=a.groupby(["cell","dry"])[keys].mean().unstack()
    if not len(cells):return None,{"status":"no_common_cells"},[]
    X=np.stack([g.xs(k,level="dry",axis=1).reindex(cells)[keys].to_numpy(float) for k in [0,1]],axis=1)
    ij=np.array([list(map(int,c.split("|"))) for c in cells])
    blocks=np.unique(ij//2,axis=0,return_inverse=True)[1]
    counts={str(int(k)):int(v) for k,v in a.groupby("dry")[plot].nunique().items()}
    sup={"cells":len(cells),"blocks":int(np.unique(blocks).size),"intervals":len(keep),"plots":int(a[plot].nunique()),"plots_by_group":counts,"min_plots_per_cell_exposure":int(a.groupby(["cell","dry"]).size().min()),"paired":paired}
    sup["status"]="estimated" if len(cells)>=20 and sup["blocks"]>=10 and min(counts.values())>=100 else "descriptive_low_support"
    rows=[]
    for i,c in enumerate(cells):
        for e in [0,1]:rows.append({"cell":c,"block":str(ij[i,0]//2)+"|"+str(ij[i,1]//2),"dry":e,"plots":int(n.loc[c,e]),"lat":float(lat[ij[i,0]]),"lon":float(((lon[ij[i,1]]+180)%360)-180),**dict(zip(keys,X[i,e]))})
    return (X,keys,ij,blocks,variants),sup,rows
def calc(p,w):
    X,keys,ij,blocks,variants=p
    z=np.average(X,axis=0,weights=w)
    ans=[]
    for e in [0,1]:
        a=dict(zip(keys,z[e]));m=a["M"]
        for k in variants:
            V=a["A_"+k];caps=[a["O_"+k],a["P_"+k]]
            for scale in [1,2,4,8]:
                _,g=np.unique(ij//scale,axis=0,return_inverse=True)
                wm=np.bincount(g,weights=w*X[:,e,keys.index("M")]);wa=np.bincount(g,weights=w*X[:,e,keys.index("A_"+k)])
                caps.append(np.minimum(wm,wa).sum()/w.sum())
            caps.append(min(V,m))
            assert np.min(np.diff(caps))>=-1e-8 and caps[-1]<=m+1e-8,("hierarchy",caps,m)
            lab=["interval","plot","cell","5deg","10deg","20deg","all"]
            for u,c in zip(lab,caps):a[k+"_"+u+"_cap"]=c;a[k+"_"+u+"_pct"]=ratio(c,m)
            for i in range(1,len(caps)):
                a[k+"_"+lab[i]+"_increment_pp"]=ratio(caps[i]-caps[i-1],m)
            a[k+"_cell_gap_pp"]=ratio(caps[2]-caps[0],m)
            a[k+"_all_gap_pp"]=ratio(caps[-1]-caps[0],m)
            a[k+"_unoffset_local_pct"]=ratio(m-caps[0],m);a[k+"_unoffset_all_pct"]=ratio(m-caps[-1],m)
            a[k+"_fraction_local_deficit_hidden"]=ratio(caps[-1]-caps[0],m-caps[0])
            a[k+"_gross_pct"]=ratio(V,m)
        ans.append(a)
    return ans
def analyze(d,variants,min_n=1,paired=False,plot="pltID"):
    pack,sup,rows=build(d,variants,min_n,paired,plot)
    if pack is None:return {"support":sup},rows
    X,keys,ij,blocks,variants=pack;m=len(X);pt=calc(pack,np.ones(m))
    ret={"support":sup}
    for lab in ["cell","block"]:
        code=np.arange(m) if lab=="cell" else blocks;n=int(code.max()+1)
        dr=[calc(pack,rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
        ret[lab]={"groups":{str(g):{k:iv(pt[g][k],[a[g][k] for a in dr]) for k in pt[g]} for g in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[a[1][k]-a[0][k] for a in dr]) for k in pt[0]}}
    return ret,rows
first=q.sort_values(["MEASTIME_t1","MEASTIME_t2","ordinal"]).drop_duplicates("pltID")
panels=[("broad_primary",q,1,False),("broad_min10",q,10,False),("broad_earliest",first,1,False),("broad_paired",q,1,True),("broad_stable_expansion",q[q.TPHa_Match_percent>=.95],1,False),("broad_east",q[q.center_lon>=-100],1,False),("broad_west",q[q.center_lon< -100],1,False)]
for name,d,n,paired in panels:
    a,rows=analyze(d,["H","T"],n,paired)
    out[name]=a
    pd.DataFrame(rows).to_csv(O/(name+"_cells.csv"),index=False)
    print("POOLING_SUPPORT",name,json.dumps(a["support"]),flush=True)
# Cross-check previous cohort and means, without rerunning previous inference.
assert out["broad_primary"]["support"]["cells"]==102 and out["broad_primary"]["support"]["intervals"]==78091
for e,l in [(0,"no_dry"),(1,"dry")]:
    for k in ["G","R","M","N","E"]:
        assert abs(out["broad_primary"]["cell"]["groups"][str(e)][k]["estimate"]-previous["primary"][l][k]["estimate"])<1e-8,(k,e)
# Adult strict: exact previous plots, same signed aggregate and true positive individual gain.
orig=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
offset=json.loads(Path("results/fia_growth_entry_offset_v1_20261208.json").read_text())
paths=sorted(Path("build/prior").rglob("*_plots.csv.gz"))
assert {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}==orig["input_file_sha256"]
raw=pd.concat([pd.read_csv(p) for p in paths],ignore_index=True)
files=list(Path("build/water").rglob("matched_exposures.csv.gz"))
assert len(files)==1 and hashlib.sha256(files[0].read_bytes()).hexdigest()==offset["input_file_sha256"]["matched_exposures.csv.gz"]
d=pd.read_csv(files[0]);old=raw[raw.cell.isin(d.cell.unique())]
assert len(raw)==17455 and len(d)==len(old)==17422
for k in raw:
    if pd.api.types.is_numeric_dtype(raw[k]):assert np.allclose(old[k],d[k],rtol=1e-10,atol=1e-8,equal_nan=True),k
    else:assert old[k].astype(str).reset_index(drop=True).equals(d[k].astype(str).reset_index(drop=True)),k
d=d[d.strict].copy();d["id"]=np.arange(len(d));d["H"]=d.G+d.R-d.Q;d["E"]=0.
assert np.allclose(d.H-d.M,d.N,atol=1e-8)
d["A_H"]=d.H.clip(lower=0);d["O_H"]=np.minimum(d.A_H,d.M);d["A_A"]=d.A;d["O_A"]=np.minimum(d.A,d.M)
assert np.allclose(d.O_A,d["within"]+d.cross,atol=1e-8)
d["negative_H"]=(d.H<0).astype(float);d["negative_T"]=d.negative_H
a,rows=analyze(d,["H","A"],10,False,"id")
assert a["support"]["cells"]==26 and a["support"]["intervals"]==8466
assert abs(a["cell"]["groups"]["1"]["A_interval_pct"]["estimate"]-offset["strict_gpcc"]["budget"]["cell"]["all"]["groups"]["1"]["O_over_M"]["estimate"])<1e-8
out["adult_strict_harmonized"]=a;pd.DataFrame(rows).to_csv(O/"adult_strict_harmonized_cells.csv",index=False)
out["status"]="complete";out["new_sealed_284b_endpoints"]=0
save()
# full JSON saved in artifact, compact but complete one-line receipt for archival
print("SPATIAL_POOLING_RESULT",json.dumps(out,allow_nan=False),flush=True)
