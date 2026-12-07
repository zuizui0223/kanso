import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_recurrence");O.mkdir(parents=True,exist_ok=True)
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
dry=np.full(len(q),np.nan); frac=dry.copy(); counts=dry.copy(); episodes=dry.copy(); prior=dry.copy(); severity=dry.copy()
for k,(ii,jj,s,e) in enumerate(zip(i,j,start,end)):
    if e-s<3 or s<1940 or e>2020 or n[ii,jj]<55:continue
    a=A[s-1940:e-1940,ii,jj]
    if not np.isfinite(a).all():continue
    flag=a<=th[ii,jj]
    frac[k]=np.mean(flag);dry[k]=float(frac[k]>0)
    counts[k]=flag.sum();episodes[k]=int(flag[0])+int((flag[1:]&~flag[:-1]).sum())
    severity[k]=np.maximum(0,1-a/max(th[ii,jj],1e-9)).sum()
    p0=int(math.floor(q.MEASTIME_t1.iloc[k]))
    if p0>=1943:
        h=A[p0-1943:p0-1940,ii,jj]
        if np.isfinite(h).all():prior[k]=int((h<=th[ii,jj]).any())
q["dry"]=dry;q["dry_fraction"]=frac;q["dry_count"]=counts;q["episodes"]=episodes;q["prior"]=prior;q["severity"]=severity;q["full_years"]=end-start;q["cell"]=[f"{a}|{b}" for a,b in zip(i,j)]
filter_rows("climate_complete",q.dry.notna())
out["eligible_plots"]=int(q.pltID.nunique());out["eligible_cells"]=int(q.cell.nunique())
out["dry_fraction_summary"]={str(k):float(v) for k,v in q.dry_fraction.describe().items()}
assert len(q)==92752 and q.pltID.nunique()==53030 and q.cell.nunique()==154
assert src=="64a547269b46dd40704a64625302be4533558b9e7167a46bd147e5ace9228688"

# Distinguish recurrence of low-precip years from separate episodes.
q["dose"]=q.dry_count.clip(upper=2).astype(int)
q["neg_net"]=(q.N<0).astype(float)
q["multiple_episodes"]=(q.episodes>=2).astype(float)
cols=["G","R","M","N","G_direct","E","mort_pos","neg_net","dry_fraction","dry_count","severity","multiple_episodes"]
rng=np.random.default_rng(20261207)
def iv(p,b):
    b=np.asarray(b);b=b[np.isfinite(b)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(b,.025)) if len(b)>=1900 else None,"hi":float(np.quantile(b,.975)) if len(b)>=1900 else None,"valid_draws":len(b)}
def stat(X,labels):
    v=X.mean(0);bs=X[rng.integers(len(X),size=(2000,len(X)))].mean(1)
    def ratio(num,den):
        return np.divide(num,den,out=np.full(np.shape(num),np.nan),where=den>0)
    r=ratio(v[:,0]+v[:,1],v[:,2]);br=ratio(bs[:,:,0]+bs[:,:,1],bs[:,:,2])
    groups={}; contrasts={}
    for a,la in enumerate(labels):
        groups[str(la)]={k:iv(v[a,i],bs[:,a,i]) for i,k in enumerate(cols)}
        groups[str(la)]["C"]=iv(r[a],br[:,a])
        for key,ii in [("C_growth",0),("C_ingrowth",1)]:
            groups[str(la)][key]=iv(ratio(v[a,ii],v[a,2]),ratio(bs[:,a,ii],bs[:,a,2]))
        for b in range(a):
            d=v[a]-v[b];db=bs[:,a]-bs[:,b]
            x={k:iv(d[i],db[:,i]) for i,k in enumerate(cols)}
            x["C"]=iv(r[a]-r[b],br[:,a]-br[:,b])
            x["gain_G_plus_R"]=iv(d[0]+d[1],db[:,0]+db[:,1])
            x["incremental_compensation"]=iv((d[0]+d[1])/d[2],ratio(db[:,0]+db[:,1],db[:,2])) if d[2]>0 and x["M"]["lo"] is not None and x["M"]["lo"]>0 else None
            contrasts[f"{la}_minus_{labels[b]}"]=x
    return {"groups":groups,"contrasts":contrasts}
def matched(d,group,labels,strata,paired=False,minplots=5):
    d=d[d[group].isin(labels)].copy()
    if not len(d):return {"status":"no_data"}
    keys=["cell"]+strata
    a=d.groupby(keys+["pltID",group],observed=True)[[k for k in cols if k not in keys and k!=group]].mean().reset_index()
    if paired:
        keep=a.groupby(keys+["pltID"])[group].nunique().reset_index(name="n")
        a=a.merge(keep[keep.n==len(labels)].drop(columns="n"),on=keys+["pltID"],how="inner")
    size=a.groupby(keys+[group]).pltID.nunique().unstack(group).reindex(columns=labels).fillna(0)
    ok=size.index[(size>=minplots).all(axis=1)]
    if not len(ok):return {"status":"no_common_strata","input_intervals":len(d)}
    a=a.merge(size.loc[ok].reset_index()[keys],on=keys,how="inner")
    b=a.groupby(keys+[group])[cols].mean().unstack(group)
    # equal strata per cell, then equal cells.
    c=b.groupby(level="cell").mean()
    n={str(k):int(v) for k,v in a.groupby(group).pltID.nunique().items()}
    ret={"cells":len(c),"strata":len(b),"plots_by_group":n,"intervals":int(d.merge(a[keys+["pltID",group]],on=keys+["pltID",group]).shape[0]),"paired":paired}
    ret["status"]="estimated" if len(c)>=20 and min(n.values())>=100 else "descriptive_low_support"
    X=np.stack([c.xs(k,level=group,axis=1)[cols].to_numpy() for k in labels],axis=1)
    ret.update(stat(X,labels))
    return ret
q["period"]=((q.MEASTIME_t1+q.MEASTIME_t2)/2//5*5).astype(int)
out["dose_counts"]={str(k):{"intervals":len(d),"plots":int(d.pltID.nunique()),"cells":int(d.cell.nunique())} for k,d in q.groupby("dose")}
out["primary"]=matched(q,"dose",[0,1,2],["full_years"])
out["same_plot"]=matched(q,"dose",[1,2],["full_years"],paired=True,minplots=1)
out["stable_expansion"]=matched(q[q.TPHa_Match_percent>=.95],"dose",[0,1,2],["full_years"])
out["period_adjusted"]=matched(q,"dose",[0,1,2],["full_years","period"])
out["east"]=matched(q[q.LON>=-100],"dose",[0,1,2],["full_years"])
out["west"]=matched(q[q.LON< -100],"dose",[0,1,2],["full_years"])
out["prior_single"]=matched(q[q.dose==1],"prior",[0.,1.],["full_years"])
out["prior_multiple"]=matched(q[q.dose==2],"prior",[0.,1.],["full_years","dry_count"])
out["separate_two"]=matched(q[q.dry_count==2],"episodes",[1.,2.],["full_years"])
# Adjacent intervals: shared exact census identifier, same number of complete years.
left=q[["pltID","cell","full_years","PLT_CN","MEASTIME_t2","dose"]+cols].copy()
right=q[["pltID","cell","full_years","PREV_PLT_CN","MEASTIME_t1","dose"]+cols].copy()
p=left.merge(right,left_on=["pltID","cell","full_years","PLT_CN"],right_on=["pltID","cell","full_years","PREV_PLT_CN"],suffixes=("_a","_b"))
p=p[(p.MEASTIME_t2-p.MEASTIME_t1).abs()<=.1]
p=p[((p.dose_a==1)&(p.dose_b==2))|((p.dose_a==2)&(p.dose_b==1))].copy()
out["adjacent"]={}
for label,d in [("single_to_multiple",p[p.dose_a==1]),("multiple_to_single",p[p.dose_a==2]),("all_oriented",p)]:
    d=d.copy();sgn=np.where(d.dose_a==1,1,-1)
    for k in cols:d[k]=(d[k+"_b"]-d[k+"_a"])*sgn
    b=d.groupby(["cell","pltID"])[cols].mean().groupby(level="cell").mean()
    ret={"pairs":len(d),"plots":int(d.pltID.nunique()),"cells":len(b),"status":"estimated" if len(b)>=20 and d.pltID.nunique()>=100 else "descriptive_low_support"}
    if len(b):
        X=b.to_numpy();v=X.mean(0);bs=X[rng.integers(len(X),size=(2000,len(X)))].mean(1)
        ret["multiple_minus_single"]={k:iv(v[i],bs[:,i]) for i,k in enumerate(cols)}
    out["adjacent"][label]=ret
save()
print("RECURRENCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
