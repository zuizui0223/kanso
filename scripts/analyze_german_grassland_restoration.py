#!/usr/bin/env python3
"""Fixed low-moisture episodes and subsequent spring biomass restoration."""
import hashlib,json,pathlib
import numpy as np,pandas as pd,pyreadr
SRC=pathlib.Path("build/german_source");OUT=pathlib.Path("build/german_restoration");OUT.mkdir(parents=True,exist_ok=True)
rec=json.loads(pathlib.Path("results/german_grassland_source_20261206.json").read_text())
for z in rec["files"].values():
    assert hashlib.sha256((SRC/z["file"]).read_bytes()).hexdigest()==z["sha256"]
bio=pd.read_csv(SRC/"biomass.csv").rename(columns={"Useful_EP_PlotID":"plot","Year":"year","day_of_year":"doy"})
sm=pd.read_csv(SRC/"plots.csv").rename(columns={"plotID":"plot"})
assert len(bio)==1800 and len(sm)==602550 and bio["plot"].nunique()==sm["plot"].nunique()==150
assert set(bio["plot"])==set(sm["plot"]) and not bio.duplicated(["plot","year"]).any()
sm["date"]=pd.to_datetime(sm[["year","month","day"]],errors="raise")
assert not sm.duplicated(["plot","date"]).any()
assert np.isfinite(sm.SM_10.dropna()).all() and (sm.SM_10.dropna()>=0).all()
assert np.isfinite(bio.biomass.dropna()).all() and (bio.biomass.dropna()>=0).all()
bio["region"]=bio["plot"].str[0];assert set(bio.region)=={"A","H","S"}
bio["date"]=pd.to_datetime(bio.year.astype(str)+"-01-01")+pd.to_timedelta(bio.doy-1,unit="D")
assert (bio.doy.dropna()%1==0).all() and bio.doy.dropna().between(1,366).all()
rs=pyreadr.read_r(str(SRC/"rich+lui.RData"));fs=pyreadr.read_r(str(SRC/"fundata.RData"))
def keys(d,plotcol="Useful_EP_PlotID"):
    d=d.rename(columns={plotcol:"plot","Year":"year"}).copy();d["year"]=d.year.astype(int)
    assert not d.duplicated(["plot","year"]).any()
    return d
rich=keys(rs["richness_plot_year"])[["plot","year","sp_rich"]]
lui=keys(rs["lui_separate"],"PlotID")[["plot","year","LUI"]]
fd=keys(fs["comb_raophylo_gr"])[["plot","year","rao_FP"]]
cw=keys(fs["cwm_gr"])[["plot","year","SLA","LDMC"]]
cov=rich.merge(lui,on=["plot","year"],how="outer",validate="one_to_one").merge(fd,on=["plot","year"],how="outer",validate="one_to_one").merge(cw,on=["plot","year"],how="outer",validate="one_to_one")
# Literal keys only. Do not infer site aliases from table order.
bio=bio.merge(cov,on=["plot","year"],how="left",validate="one_to_one")
cov_fields=["sp_rich","LUI","rao_FP","SLA","LDMC"]
def climate(window):
    out=bio.copy();out["moist"]=np.nan;out["days"]=0
    grouped={p:g.set_index("date").SM_10.sort_index() for p,g in sm.groupby("plot")}
    for i,r in out.iterrows():
        if pd.isna(r.date) or r.year>2019:continue
        a=grouped[r["plot"]].loc[r.date-pd.Timedelta(days=window):r.date-pd.Timedelta(days=1)].dropna()
        out.at[i,"days"]=len(a)
        if len(a)>=.8*window:out.at[i,"moist"]=float(a.mean())
    return out
def episodes(a,last=2018,prev=False):
    rows=[];flow={"plots_with_climate":0,"low_moisture_candidates":0,"normal_neighbors":0,"positive_biomass_triple":0,"reference_support":0}
    for p,g in a.groupby("plot"):
        g=g.set_index("year").sort_index();refmo=g.loc[2009:2018,"moist"].dropna()
        if len(refmo)<8:continue
        flow["plots_with_climate"]+=1;lo,med=np.quantile(refmo,[.2,.5])
        for t in range(2012,last):
            v=g.loc[t-1:t+1]
            if len(v)!=3 or not np.isfinite(v.moist).all() or v.loc[t,"moist"]>lo:continue
            flow["low_moisture_candidates"]+=1
            if min(v.loc[t-1,"moist"],v.loc[t+1,"moist"])<med:continue
            flow["normal_neighbors"]+=1
            if not (np.isfinite(v.biomass).all() and (v.biomass>0).all()):continue
            flow["positive_biomass_triple"]+=1
            hist=g.loc[:t-1].copy();hist=hist[(hist.moist>=med)&hist.biomass.notna()&(hist.biomass>0)]
            if len(hist)<2:continue
            flow["reference_support"]+=1
            if prev:hist=v.loc[[t-1]]
            br=float(hist.biomass.mean());lr=float(np.log(hist.biomass).mean());mr=float(hist.moist.mean());hr=float(hist.doy.mean())
            D=float(np.log(v.loc[t,"biomass"])-lr);P=float(np.log(v.loc[t+1,"biomass"])-lr)
            r={"plot":p,"region":p[0],"year":t,"ref_n":len(hist),"ref_years":",".join(map(str,hist.index)),"ref_biomass":br,"ref_log":lr,"ref_moist":mr,"ref_doy":hr,"dry_biomass":float(v.loc[t,"biomass"]),"post_biomass":float(v.loc[t+1,"biomass"]),"dry_moist":float(v.loc[t,"moist"]),"post_moist":float(v.loc[t+1,"moist"]),"dry_doy":float(v.loc[t,"doy"]),"post_doy":float(v.loc[t+1,"doy"]),"D":D,"P":P,"rebound":P-D,"D_raw":float(v.loc[t,"biomass"]-br),"P_raw":float(v.loc[t+1,"biomass"]-br),"rebound_raw":float(v.loc[t+1,"biomass"]-v.loc[t,"biomass"]),"D_moist":float(v.loc[t,"moist"]-mr),"P_moist":float(v.loc[t+1,"moist"]-mr),"D_doy":float(v.loc[t,"doy"]-hr),"P_doy":float(v.loc[t+1,"doy"]-hr)}
            for k in cov_fields:
                z=hist[k]
                r[k]=float(z.mean()) if np.isfinite(z).all() else np.nan
            rows.append(r)
    return pd.DataFrame(rows),flow
MET=["D","P","rebound","D_raw","P_raw","rebound_raw","D_moist","P_moist","D_doy","P_doy","ref_biomass","dry_biomass","post_biomass","ref_n"]
rng=np.random.default_rng(20261206)
def iv(x,b):
    return {"estimate":float(x),"lo":float(np.quantile(b,.025)),"hi":float(np.quantile(b,.975))}
def summary(e,draws=5000):
    if len(e)==0:return {"status":"no_episodes"}
    g=e.groupby(["region","plot"],observed=True)[MET].mean().reset_index()
    x=g[MET].to_numpy();B=np.zeros((draws,len(MET)))
    for k,z in g.groupby("region"):
        a=z[MET].to_numpy();ix=rng.integers(len(a),size=(draws,len(a)));B+=a[ix].sum(axis=1)/len(g)
    p=x.mean(axis=0)
    assert abs(p[0]+p[2]-p[1])<1e-10 and np.max(abs(B[:,0]+B[:,2]-B[:,1]))<1e-10
    d=e.D<0;post=e.P<0
    return {"status":"estimated","events":len(e),"plots":len(g),"region_counts":g.region.value_counts().to_dict(),"region_years":e[["region","year"]].drop_duplicates().shape[0],"metrics":{m:iv(p[j],B[:,j]) for j,m in enumerate(MET)},"event_counts_by_year":{str(k):int(v) for k,v in e.year.value_counts().sort_index().items()},"dry_deficit_events":int(d.sum()),"post_deficit_events":int(post.sum()),"both_deficit_events":int((d&post).sum()),"post_restored_among_dry_deficit":int((d&~post).sum()),"equal_region":{k:float(v) for k,v in g.groupby("region")[MET].mean().mean().items()},"region":{str(k):{m:float(z[m].mean()) for m in MET} for k,z in g.groupby("region")},"leave_one_region":{str(k):{m:float(g.loc[g.region!=k,m].mean()) for m in MET} for k in g.region.unique() if (g.region!=k).any()},"leave_one_event_year":{str(k):{m:float(e.loc[e.year!=k].groupby("plot")[m].mean().mean()) for m in MET} for k in e.year.unique() if (e.year!=k).any()}}
def regression(e):
    e=e.copy()
    fields=["sp_rich","LUI","rao_FP","SLA","LDMC"]
    v=e[fields].to_numpy(float);keep=np.isfinite(v).all(axis=1)&(e.SLA>0)&(e.LDMC>0)
    x=e[keep].copy().reset_index(drop=True)
    n=x["plot"].nunique();groups=x.groupby("region")["plot"].nunique()
    strata=x[["region","year"]].drop_duplicates().shape[0]
    result={"events":len(x),"plots":int(n),"regions":groups.to_dict(),"strata":int(strata),"exact_landuse_join_plot_count":int(len(set(lui["plot"])&set(bio["plot"])))}
    if n<30 or strata<6 or sum(groups>=10)<2:return dict(result,status="unresolved_support")
    w=1/x.groupby("plot")["plot"].transform("size").to_numpy()
    def z(a):
        a=np.asarray(a,float);m=np.average(a,weights=w);s=np.sqrt(np.average((a-m)**2,weights=w))
        return (a-m)/s if s>0 else np.full(len(a),np.nan)
    x["fast_proxy"]=z(np.log(x.SLA))-z(np.log(x.LDMC))
    controls=["ref_log","D_moist","P_moist","D_doy","P_doy"]
    focal=["sp_rich","LUI","rao_FP","fast_proxy"]
    for k in focal:
        x[k+"_z"]=np.nan
        for reg,g in x.groupby("region"):
            a=g[k].to_numpy();ww=w[g.index];m=np.average(a,weights=ww);s=np.sqrt(np.average((a-m)**2,weights=ww))
            if s>0:x.loc[g.index,k+"_z"]=(a-m)/s
    key=x.region.astype(str)+"_"+x.year.astype(str)
    fe=pd.get_dummies(key,dtype=float).to_numpy()
    pp=sorted(x["plot"].unique());pi=np.array([pp.index(t) for t in x["plot"]])
    W=np.vstack([w,np.random.default_rng(20261206).exponential(size=(1000,len(pp)))[:,pi]*w])
    Y=x[["D","P"]].to_numpy();fits={}
    for k in focal:
        a=[x[k+"_z"].to_numpy()]+[z(x[t]) for t in controls]
        if k!="LUI":a.append(x["LUI_z"].to_numpy())
        X=np.column_stack([*a,fe])
        if not np.isfinite(X).all() or np.linalg.matrix_rank(X)<X.shape[1]:
            fits[k]={"status":"unresolved_rank"};continue
        beta=[]
        for ww in W:
            r=np.sqrt(ww)
            beta.append(np.linalg.lstsq(X*r[:,None],Y*r[:,None],rcond=None)[0][0])
        b=np.array(beta);rb=b[:,1]-b[:,0]
        loo={}
        for reg in sorted(x.region.unique()):
            m=(x.region!=reg).to_numpy()
            XX=X[m];XX=XX[:,np.any(abs(XX)>0,axis=0)]
            if np.linalg.matrix_rank(XX)==XX.shape[1] and x.loc[m,"plot"].nunique()>=20:
                r=np.sqrt(w[m]);q=np.linalg.lstsq(XX*r[:,None],Y[m]*r[:,None],rcond=None)[0][0]
                loo[reg]={"acute":float(q[0]),"post":float(q[1]),"rebound":float(q[1]-q[0])}
        fits[k]={"status":"estimated","acute":iv(b[0,0],b[1:,0]),"post":iv(b[0,1],b[1:,1]),"rebound":iv(rb[0],rb[1:]),"leave_one_region":loo}
    return dict(result,status="estimated",fits=fits)
a=climate(60);e,flow=episodes(a)
panels={"main":dict(flow=flow,**summary(e))}
for name,aa,last,prev in [("previous_year_reference",a,2018,True),("include_2019",a,2019,False),("30_day",climate(30),2018,False),("90_day",climate(90),2018,False)]:
    q,f=episodes(aa,last,prev);panels[name]=dict(flow=f,**summary(q))
    q.to_csv(OUT/(name+"_events.csv"),index=False)
out={"schema":"kanso.german_grassland_moisture_restoration.v1","source_head":rec["source_head"],"source_plots":150,"source_daily_rows":len(sm),"panels":panels,"ecological_associations":regression(e) if len(e) else {"status":"no_events"},"scope":"observational moisture-return episodes, spring dry biomass not annual ANPP; three fixed regions; no causal inference","new_confirmatory_endpoints":0}
e.to_csv(OUT/"main_events.csv",index=False);a[["plot","year","doy","biomass","moist","days"]].to_csv(OUT/"annual_60day.csv",index=False)
(OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("GERMAN_RESTORATION_JSON",json.dumps(out,allow_nan=False),flush=True)
