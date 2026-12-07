import hashlib,json,math,os
from pathlib import Path
import numpy as np,pandas as pd,requests,xarray as xr
O=Path("build/fia_ingrowth_history");O.mkdir(parents=True,exist_ok=True)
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
dry=np.full(len(q),np.nan); frac=dry.copy(); counts=dry.copy(); episodes=dry.copy(); prior=dry.copy(); severity=dry.copy(); future=dry.copy()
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
    f0=int(math.floor(q.MEASTIME_t2.iloc[k]))+1
    if f0+2<=2019:
        h=A[f0-1940:f0-1940+3,ii,jj]
        if len(h)==3 and np.isfinite(h).all():future[k]=int((h<=th[ii,jj]).any())
q["dry"]=dry;q["dry_fraction"]=frac;q["dry_count"]=counts;q["episodes"]=episodes;q["prior"]=prior;q["future"]=future;q["severity"]=severity;q["full_years"]=end-start;q["cell"]=[f"{a}|{b}" for a,b in zip(i,j)]
filter_rows("climate_complete",q.dry.notna())
out["eligible_plots"]=int(q.pltID.nunique());out["eligible_cells"]=int(q.cell.nunique())
out["dry_fraction_summary"]={str(k):float(v) for k,v in q.dry_fraction.describe().items()}
assert len(q)==92752 and q.pltID.nunique()==53030 and q.cell.nunique()==154
assert src=="64a547269b46dd40704a64625302be4533558b9e7167a46bd147e5ace9228688"


# Outcome and covariate audit
for c in ["nTrees_t1","nIngrowTrees","sumTPHa_Ingrow"]:q[c]=pd.to_numeric(q[c],errors="coerce")
valid=np.isfinite(q[["nTrees_t1","nIngrowTrees","sumTPHa_Ingrow","prior"]]).all(axis=1)&(q[["nTrees_t1","nIngrowTrees","sumTPHa_Ingrow"]]>=0).all(axis=1)
out["demographic_valid"]=int(valid.sum());q=q[valid].copy()
out["mass_count_zero_agreement"]=float(((q.B_ingrow_MgHa==0)==(q.nIngrowTrees==0)).mean())
out["mass_density_zero_agreement"]=float(((q.B_ingrow_MgHa==0)==(q.sumTPHa_Ingrow==0)).mean())
q["count"]=q.nIngrowTrees/q.REMPER;q["density"]=q.sumTPHa_Ingrow/q.REMPER
q["presence"]=(q.nIngrowTrees>0).astype(float);q["gains"]=q.G+q.R
q["P"]=q.prior.astype(int);q["C"]=(q.dry_count==1).astype(int);q["PC"]=q.P*q.C
q["group"]=q.P*2+q.C
q["year"]=(q.MEASTIME_t1-2010)/10;q["year2"]=q.year**2
q["duration"]=q.REMPER/5;q["logB"]=np.log(q.B_plt_t1_MgHa);q["logAge"]=np.log(q.STDAGE_t1);q["logStems"]=np.log1p(q.nTrees_t1)
q["block"]=(np.floor((q.LAT+90)/5).astype(int)).astype(str)+"|"+(np.floor((q.LON+180)/5).astype(int)).astype(str)
# Use 5-degree cluster defined from cell center, so a GPCC cell never split across clusters.
q["block"]=[f"{int(np.floor((lat[int(v.split('|')[0])]+90)/5))}|{int(np.floor(((lon[int(v.split('|')[1])]+180)%360)/5))}" for v in q.cell]
Y=["R","G","G_direct","M","N","gains","E","count","density","presence"]
base_cov=["year","year2","duration"];struct=["logB","logAge","logStems"]
rng=np.random.default_rng(20261207)
def iv(point,draws):
    d=np.asarray(draws);d=d[np.isfinite(d)]
    return {"estimate":float(point) if np.isfinite(point) else None,"lo":float(np.quantile(d,.025)) if len(d)>=1900 else None,"hi":float(np.quantile(d,.975)) if len(d)>=1900 else None,"valid_draws":len(d)}
def sample(d,kind,paired=False):
    keys=["cell","full_years"]
    if kind=="factorial":
        d=d[d.dry_count.isin([0,1])].copy();g="group";levels=[0,1,2,3]
    else:
        d=d.copy();g="P";levels=[0,1]
        if kind=="multiple":keys+=["dry_count"];d=d[d.dry_count>=2]
    if paired:keys+=["pltID"]
    size=d.groupby(keys+[g]).pltID.nunique().unstack(g).reindex(columns=levels).fillna(0)
    ok=size.index[(size>=(1 if paired else 5)).all(axis=1)]
    if not len(ok):return d.iloc[:0],keys,{}
    d=d.merge(size.loc[ok].reset_index()[keys],on=keys,how="inner")
    d["stratum"]=d.groupby(keys).ngroup()
    # equal intervals per plot/group/stratum then equal plots.
    u=["stratum",g,"pltID"]
    w=1/d.groupby(u)[g].transform("size")
    p=d.groupby(["stratum",g]).pltID.transform("nunique")
    w=w/p/len(levels)
    if paired:
        ns=d[["cell","pltID","stratum"]].drop_duplicates().groupby(["cell","pltID"]).size()
        d=d.merge(ns.rename("nstrata").reset_index(),on=["cell","pltID"])
        # merge retains left row order; recompute weights on merged order.
        w=1/d.groupby(u)[g].transform("size")/d.groupby(["stratum",g]).pltID.transform("nunique")/len(levels)
        w=w/d.nstrata/d.groupby("cell").pltID.transform("nunique")
    else:
        w=w/d.groupby("cell").stratum.transform("nunique")
    d["w"]=w
    assert np.allclose(d.groupby("cell").w.sum(),1)
    counts={str(k):int(v) for k,v in d.groupby(g).pltID.nunique().items()}
    support={"intervals":len(d),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"strata":int(d.stratum.nunique()),"plots":int(d.pltID.nunique()),"plots_by_group":counts,"max_weight_per_plot":float(d.groupby("pltID").w.sum().max()/d.w.sum()),"status":"estimated" if d.cell.nunique()>=20 and min(counts.values())>=100 else "descriptive_low_support"}
    means={}
    for l,x in d.groupby(g):
        means[str(l)]={k:float(np.average(x[k],weights=x.w)) for k in Y+base_cov+struct}
    support["raw_group_means"]=means
    return d,keys,support
def fit(d,terms,kind,cluster="cell",loo=False,celltrend=False):
    if not len(d):return {"status":"no_support"}
    # Within-stratum weighted residuals; fixed stratum composition in each bootstrap.
    W=d.w.to_numpy(float)
    s=d.stratum.to_numpy(int)
    n=s.max()+1
    vals=d[terms+Y].to_numpy(float)
    mu=np.zeros((n,vals.shape[1]));np.add.at(mu,s,vals*W[:,None])
    den=np.bincount(s,weights=W,minlength=n);mu/=den[:,None]
    v=vals-mu[s]
    X=v[:,:len(terms)];Z=v[:,len(terms):]
    names=list(terms)
    if celltrend:
        # global linear trend replaced with one per cell (same column sum); retain quadratic.
        index=names.index("year");year=X[:,index].copy()
        X=np.delete(X,index,axis=1);names.pop(index)
        cc=pd.Categorical(d.cell);one=np.eye(len(cc.categories))[cc.codes]*year[:,None]
        X=np.column_stack([X,one]);names+=["year@"+c for c in cc.categories]
    cells=pd.Categorical(d[cluster]);codes=cells.codes
    P=X.shape[1];K=Z.shape[1]
    # Eliminate within-cell trend coefficients locally via weighted FWL for tractable bootstrap.
    if celltrend:
        # Each original stratum belongs to one cell, local linear nuisance can be projected out.
        X=X[:,:P-len(cc.categories)]
        for g in range(len(cc.categories)):
            m=cc.codes==g; h=year[m];w=W[m];dd=np.dot(w*h,h)
            if dd>1e-12:
                X[m]=X[m]-h[:,None]*((w*h)@X[m]/dd)[None,:]
                Z[m]=Z[m]-h[:,None]*((w*h)@Z[m]/dd)[None,:]
        names=names[:X.shape[1]];P=X.shape[1]
    xx=[];xz=[]
    for k in range(len(cells.categories)):
        m=codes==k;a=X[m];b=Z[m];w=W[m]
        xx.append((a.T*w)@a);xz.append((a.T*w)@b)
    xx=np.array(xx);xz=np.array(xz);S=xx.sum(0);T=xz.sum(0)
    rank=int(np.linalg.matrix_rank(S))
    ret={"rank":rank,"parameters":P,"condition":float(np.linalg.cond(S)) if rank==P else None,"clusters":len(xx),"cluster":cluster,"terms":names}
    if rank<P:return {**ret,"status":"rank_deficient"}
    B=np.linalg.solve(S,T)
    D=np.full((2000,P,K),np.nan)
    for t in range(2000):
        w=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)))
        a=np.einsum("i,ijk->jk",w,xx);b=np.einsum("i,ijk->jk",w,xz)
        if np.linalg.matrix_rank(a)==P:D[t]=np.linalg.solve(a,b)
    cons={}
    if kind=="factorial":
        contrasts={"prior_current0":{"P":1},"prior_current1":{"P":1,"PC":1},"current_prior0":{"C":1},"current_prior1":{"C":1,"PC":1},"interaction":{"PC":1}}
    else:contrasts={"prior":{"P":1}}
    if "future" in names:contrasts["future"]={"future":1}
    for label,c in contrasts.items():
        h=np.array([c.get(k,0) for k in names]);point=h@B;draws=np.einsum("i,tik->tk",h,D)
        cons[label]={k:iv(point[i],draws[:,i]) for i,k in enumerate(Y)}
        assert abs(cons[label]["N"]["estimate"]-cons[label]["G"]["estimate"]-cons[label]["R"]["estimate"]+cons[label]["M"]["estimate"])<1e-8
        if loo:
            vv=[]
            for k in range(len(xx)):
                a=S-xx[k];b=T-xz[k]
                if np.linalg.matrix_rank(a)==P:vv.append(h@np.linalg.solve(a,b))
            if vv:
                a=np.array(vv);cons[label]["loo"]={k:[float(a[:,Y.index(k)].min()),float(a[:,Y.index(k)].max())] for k in ["R","G","N"]}
    ret.update(status="estimated",contrasts=cons,valid_draws=int(np.isfinite(D[:,0,0]).sum()))
    return ret
def panel(d,kind,paired=False,full=False):
    d,keys,s=sample(d,kind,paired)
    if not len(d):return {"status":"no_common_support"}
    terms=["P","C","PC"] if kind=="factorial" else ["P"]
    ret={"support":s,"unadjusted":fit(d,terms,kind),"time":fit(d,terms+base_cov,kind),"adjusted":fit(d,terms+base_cov+struct,kind,loo=full)}
    if full:
        ret["block_bootstrap"]=fit(d,terms+base_cov+struct,kind,cluster="block")
        ret["cell_trend"]=fit(d,terms+base_cov+struct,kind,celltrend=True)
    return ret
out["primary"]=panel(q,"factorial",full=True)
out["same_plot_current0"]=panel(q[q.dry_count==0],"history",paired=True)
out["same_plot_current1"]=panel(q[q.dry_count==1],"history",paired=True)
out["multiple_current"]=panel(q,"multiple")
out["stable_expansion"]=panel(q[q.TPHa_Match_percent>=.95],"factorial")
d,keys,s=sample(q[q.future.notna()],"factorial")
out["future_diagnostic"]={"support":s,"without_future":fit(d,["P","C","PC"]+base_cov+struct,"factorial"),"with_future":fit(d,["P","C","PC","future"]+base_cov+struct,"factorial")}
save()
print("INGROWTH_HISTORY_RESULT",json.dumps(out,allow_nan=False),flush=True)
