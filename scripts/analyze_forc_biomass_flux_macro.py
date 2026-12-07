#!/usr/bin/env python3
"""Pinned ForC longitudinal stock and co-interval flux comparison."""
import hashlib,json,math,pathlib,io,traceback
import numpy as np,pandas as pd,requests,xarray as xr
O=pathlib.Path("build/forc_macro");O.mkdir(parents=True,exist_ok=True)
HEAD="407c520e6350917bca42e6bf7d5031dbcc551362"
base="https://raw.githubusercontent.com/forc-db/ForC/"+HEAD+"/"
names=["data/ForC_measurements.csv","ForC_simplified/ForC_simplified.csv","metadata/measurements_metadata.csv","metadata/dateLOC.csv","ForC_simplified/README.md","scripts/Database_manipulation/Create_ForC_simplified.R","data/ForC_variables.csv","DATA USE.md"]
receipts={}
def get(url,p):
    r=requests.get(url,timeout=100);r.raise_for_status();p.write_bytes(r.content)
    return dict(url=url,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest(),git_blob=hashlib.sha1(b"blob "+str(len(r.content)).encode()+b"\0"+r.content).hexdigest())
for name in names:
    p=O/pathlib.Path(name).name;receipts[name]=get(base+name,p)
raw=pd.read_csv(O/"ForC_measurements.csv",low_memory=False,encoding="utf-8-sig",na_values=["NAC","NRA","NI"])
d=pd.read_csv(O/"ForC_simplified.csv",low_memory=False,encoding="utf-8-sig",na_values=["NAC","NRA","NI"])
assert raw["measurement.ID"].is_unique
assert set(d["measurement.ID"]).issubset(set(raw["measurement.ID"]))
meta=["measurement.ID","variable.name","date.loc","start.date.loc","end.date.loc","flag.suspicious","method.ID","allometry_1","allometry_2","area.sampled","conflicts"]
m=raw[meta].rename(columns={"variable.name":"original_variable"})
d=d.merge(m,on="measurement.ID",validate="many_to_one")
assert d["flag.suspicious"].eq(0).all()
# Exclude unresolved duplicate metadata joins rather than choose one.
dup=d["measurement.ID"].duplicated(keep=False);dup_n=int(dup.sum());d=d[~dup].copy()
d=d.rename(columns={"sites.sitename":"site","plot.name":"plot","citation.ID":"citation","variable.name":"var","geographic.area":"geo","start.date":"start","end.date":"end","stand.age":"age","dominant.veg":"pft","dominant.life.form":"life"})
num=["date","start","end","date.loc","start.date.loc","end.date.loc","mean","lat","lon","geo","managed","disturbed","history.no.info","min.dbh","age"]
for k in num:d[k]=pd.to_numeric(d[k],errors="coerce")
# Confirm conversion and literal variable identity of every retained ID.
rr=raw.set_index("measurement.ID").loc[d["measurement.ID"]];rawv=rr["variable.name"].astype(str).to_numpy()
assert np.array_equal(d["var"].astype(str).to_numpy(),pd.Series(rawv).str.replace(r"_(OM|C)$","",regex=True).to_numpy())
expected=pd.to_numeric(rr["mean"],errors="coerce").to_numpy()*np.where(pd.Series(rawv).str.endswith("_OM"),.47,1)
err=np.nanmax(abs(expected-d["mean"].to_numpy()))
# Stop before ecological estimates if any relevant endpoint differs.
diff=abs(expected-d["mean"].to_numpy())
audit=pd.DataFrame({"var":d["var"],"error":diff,"measurement_ID":d["measurement.ID"]})
counts=audit.groupby("var").error.agg(["size","max",lambda a:int((a>1e-5).sum())]).reset_index()
print("FORC_CONVERSION_AUDIT",json.dumps({"max":float(err),"target":counts[counts["var"].isin(["biomass_ag","GPP","ANPP_woody_stem"])].to_dict("records"),"mismatch_variables":counts[counts["max"]>1e-5].to_dict("records")},default=str),flush=True)
aggregate=d.conflicts.fillna("").astype(str).str.contains("R",regex=False)
target=d["var"].isin(["biomass_ag","GPP","ANPP_woody_stem"])
target_n={v:int((aggregate&d["var"].eq(v)).sum()) for v in ["biomass_ag","GPP","ANPP_woody_stem"]}
remain=float(audit.loc[target&~aggregate,"error"].max())
print("FORC_REPLICATE_AUDIT",json.dumps({"replicate_rows_removed":int(aggregate.sum()),"target_removed":target_n,"remaining_target_max_error":remain}),flush=True)
assert remain<1e-5,(remain,"non-replicate target conversion mismatch")
replicate_n=int(aggregate.sum())
d=d[~aggregate].copy()
PFT={"2TEB","2TDB","2TEN","2TDN","2TD","2TE","2TN","2TB","2TM","2TREE"}
q=d[d.life.eq("woody")&d.pft.isin(PFT)&d.site.notna()&d["plot"].notna()&d.citation.notna()&d.geo.notna()&d.continent.notna()&np.isfinite(d.lat)&np.isfinite(d.lon)&d.lat.between(-90,90)&d.lon.between(-180,180)&np.isfinite(d["mean"])&d["mean"].ge(0)&d.managed.eq(0)&d.disturbed.eq(0)].copy()
q["block"]=(np.floor((q.lat+90)/5).astype(int)).astype(str)+"|"+(np.floor((q.lon+180)/5).astype(int)).astype(str)
K=["site","plot","citation"];B=2000;rng=np.random.default_rng(202612071)
def iv(p,a):
    a=np.asarray(a);a=a[np.isfinite(a)];return dict(estimate=float(p) if np.isfinite(p) else None,lo=float(np.quantile(a,.025)) if len(a) else None,hi=float(np.quantile(a,.975)) if len(a) else None,valid_draws=len(a))
def support(x):
    return dict(rows=len(x),plots=int(x[["site","plot"]].drop_duplicates().shape[0]) if len(x) else 0,areas=int(x.geo.nunique()) if len(x) else 0,blocks=int(x.block.nunique()) if len(x) else 0,continents=sorted(map(str,x.continent.unique())) if len(x) else [],sources=int(x.citation.nunique()) if len(x) else 0)
def same(g,fields):
    return all(g[c].nunique(dropna=False)==1 for c in fields)
def weights_by_area(x):
    # equal each physical site/plot, then geographical area; multiple source/period records averaged.
    w=1/x.groupby(["geo","site","plot"])["site"].transform("size")
    n=x.groupby("geo")[["site","plot"]].apply(lambda a:len(a.drop_duplicates()),include_groups=False) if False else x[["geo","site","plot"]].drop_duplicates().groupby("geo").size()
    return (w/x.geo.map(n)).to_numpy(float)
def resample(x):
    u=sorted(x.block.unique());i=rng.integers(len(u),size=(B,len(u)))
    w=np.vstack([np.ones(len(u)),np.stack([np.bincount(z,minlength=len(u)) for z in i])])
    return w[:,np.searchsorted(u,x.block.to_numpy())]*weights_by_area(x)
def summary(x,fields):
    if not len(x):return {"status":"no_records"}
    z=x[fields].to_numpy(float);W=resample(x);den=W.sum(1);m=W@z/den[:,None]
    return {k:iv(m[0,j],m[1:,j]) for j,k in enumerate(fields)}
def corr(x,y,w):
    sw=w.sum();a=x-(w@x/sw);b=y-(w@y/sw);xx=w@(a*a);yy=w@(b*b)
    return (w@(a*b)/np.sqrt(xx*yy),w@(a*b)/xx) if min(xx,yy)>1e-12 else (np.nan,np.nan)
def flux(q):
    a=q[q["var"].isin(["GPP","ANPP_woody_stem"])&q.start.notna()&q.end.notna()&(q.end-q.start).between(.8,15)&q["start.date.loc"].between(5,8)&q["end.date.loc"].between(5,8)].copy()
    keys=K+["start","end"];rows=[];ambig=0
    for k,t in a.groupby(keys):
        if len(t)!=2 or set(t["var"])!={"GPP","ANPP_woody_stem"}:
            if t["var"].nunique()==2:ambig+=1
            continue
        if not same(t,["geo","continent","block","lat","lon","pft"]):continue
        p=t.set_index("var");g=p.loc["GPP"];b=p.loc["ANPP_woody_stem"]
        if g["mean"]<=0:continue
        rows.append({**dict(zip(keys,k)),**{c:g[c] for c in ["geo","continent","block","lat","lon","pft"]},"GPP":float(g["mean"]),"wood":float(b["mean"]),"wood_GPP":float(b["mean"]/g["mean"]),"gpp_ID":int(g["measurement.ID"]),"wood_ID":int(b["measurement.ID"]),"gpp_required":str(g["required.citations"]),"wood_required":str(b["required.citations"])})
    x=pd.DataFrame(rows,columns=keys+["geo","continent","block","lat","lon","pft","GPP","wood","wood_GPP","gpp_ID","wood_ID","gpp_required","wood_required"])
    su=support(x);ret={"candidate_rows":len(a),"ambiguous_groups":ambig,"support":su}
    if not len(x):return ret,x
    ret["median_ratio"]=float(x.wood_GPP.median());ret["ratio_above_one"]=int((x.wood_GPP>1).sum())
    ret["means"]=summary(x,["GPP","wood","wood_GPP"])
    if su["areas"]>=20 and len(su["continents"])>=3:
        W=resample(x);z=np.array([corr(x.GPP.to_numpy(),x.wood.to_numpy(),w) for w in W])
        ret["cross_sectional_association"]={"r":iv(z[0,0],z[1:,0]),"slope":iv(z[0,1],z[1:,1])}
    else:ret["cross_sectional_association"]={"status":"unresolved_support"}
    ret["by_continent"]={str(c):{"support":support(y),"means":summary(y,["GPP","wood","wood_GPP"])} for c,y in x.groupby("continent")}
    return ret,x
climate_status={};CL=None
try:
    p=O/"gpcc.nc";climate_status=get("https://psl.noaa.gov/thredds/fileServer/Datasets/gpcc/full_v2020/precip.mon.total.2.5x2.5.v2020.nc",p)
    assert climate_status["sha256"]=="91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff"
    ds=xr.open_dataset(p)
    z=ds["precip"]; assert set(z.dims)=={"time","lat","lon"}
    z=z.transpose("time","lat","lon");t=z.time.dt.year.to_numpy();m=z.time.dt.month.to_numpy();y=np.arange(1940,2020)
    data=z.to_numpy().astype(float);annual=[]
    for yy in y:
        ix=np.flatnonzero(t==yy)
        if len(ix)==12 and len(set(m[ix]))==12:
            a=data[ix];valid=np.isfinite(a).all(0)&(a>=0).all(0);annual.append(np.where(valid,a.sum(0),np.nan))
        else:annual.append(np.full(data.shape[1:],np.nan))
    vals=np.stack(annual)
    la=z.lat.to_numpy().astype(float);lo=z.lon.to_numpy().astype(float)
    assert np.isfinite(la).all() and np.isfinite(lo).all()
    climat=vals[:61];n=np.isfinite(climat).sum(0)
    with np.errstate(all="ignore"):threshold=np.nanquantile(climat,.1,axis=0)
    CL=(vals,threshold,n,la,lo)
    climate_status.update(status="captured",dims=list(vals.shape),annual_years=[1940,2019],units=z.attrs.get("units"))
except Exception as e:climate_status.update(status="unresolved_climate",error=str(e));traceback.print_exc()
def exposure(lat,lon,start,end):
    if CL is None:return None
    vals,th,n,la,lo=CL;i=int(np.argmin(abs(la-lat)));j=int(np.argmin(abs(((lo-lon+180)%360)-180)))
    ys=np.arange(math.ceil(start),math.floor(end))
    if len(ys)<3 or min(ys)<1940 or max(ys)>2019 or n[i,j]<55:return None
    z=vals[ys-1940,i,j]
    if not np.isfinite(z).all():return None
    return dict(dry_fraction=float((z<=th[i,j]).mean()),dry_years=int((z<=th[i,j]).sum()),full_years=len(z),gpcc_cell=f"{i}|{j}")
def biomass(q,strict=False):
    a=q[q["var"].eq("biomass_ag")&q.date.between(1940,2019)&q["date.loc"].between(5,8)].copy()
    rows=[];pairs=[];bad=0;stable=0;repeat=0;triples=0
    fields=["original_variable","min.dbh","method.ID","allometry_1","allometry_2","area.sampled","lat","lon","geo","continent","block","pft"]
    for k,t in a.groupby(K):
        if len(t)<2:continue
        repeat+=1
        if t.date.duplicated().any() or not same(t,fields):
            bad+=1;continue
        if strict and t[["min.dbh","method.ID","area.sampled"]].isna().any().any():continue
        stable+=1;t=t.sort_values("date")
        records=t.to_dict("records")
        prev=None
        for j,(x,y) in enumerate(zip(records[:-1],records[1:])):
            dt=y["date"]-x["date"]
            if not 3<=dt<=15:prev=None;continue
            r={**dict(zip(K,k)),**{c:x[c] for c in ["geo","continent","block","lat","lon","pft"]},"t1":float(x["date"]),"t2":float(y["date"]),"duration":float(dt),"B1":float(x["mean"]),"B2":float(y["mean"]),"annual_rate":float((y["mean"]-x["mean"])/dt),"age1":float(x["age"]) if np.isfinite(x["age"]) else np.nan,"id1":int(x["measurement.ID"]),"id2":int(y["measurement.ID"]),"required1":str(x["required.citations"]),"required2":str(y["required.citations"])}
            ex=exposure(x["lat"],x["lon"],x["date"],y["date"])
            if ex:r.update(ex)
            else:r.update(dry_fraction=np.nan,dry_years=np.nan,full_years=np.nan,gpcc_cell=None)
            rows.append(r)
            if prev is not None and prev["id2"]==r["id1"]:
                triples+=1
                if np.isfinite(prev["dry_fraction"]) and np.isfinite(r["dry_fraction"]):
                    pairs.append({**r,"previous_start":prev["t1"],"previous_B1":prev["B1"],"previous_rate":prev["annual_rate"],"previous_dry_fraction":prev["dry_fraction"],"delta_rate":r["annual_rate"]-prev["annual_rate"],"delta_dry":r["dry_fraction"]-prev["dry_fraction"],"previous_id":prev["id1"]})
            prev=r
    basecols=K+["geo","continent","block","lat","lon","pft"]
    x=pd.DataFrame(rows) if rows else pd.DataFrame(columns=basecols+["dry_fraction","annual_rate"])
    p=pd.DataFrame(pairs) if pairs else pd.DataFrame(columns=basecols+["delta_dry","delta_rate"])
    xx=x[x.dry_fraction.notna()]
    result={"stock_records":len(a),"repeat_plot_source_groups":repeat,"stable_trajectories":stable,"ambiguous_or_noncomparable_groups":bad,"stock_intervals":support(x),"climate_intervals":support(xx),"adjacent_pairs_before_climate":triples,"adjacent_climate_pairs":support(p)}
    if len(x):result["stock_rate_descriptive"]=summary(x,["annual_rate"])
    if len(xx):result["interval_exposure_descriptive"]=summary(xx,["annual_rate","dry_fraction"])
    for g,pp in [("increasing",p[p.delta_dry>0]),("decreasing",p[p.delta_dry<0]),("unchanged",p[p.delta_dry==0])]:
        result[g]={"support":support(pp),"descriptive":summary(pp,["delta_rate","delta_dry"])}
    su=support(p)
    result["temporal_slope"]={"status":"unresolved_support"}
    if su["areas"]>=20 and su["blocks"]>=15 and len(su["continents"])>=3:
        X=p.delta_dry.to_numpy();Y=p.delta_rate.to_numpy();W=resample(p)
        bs=np.array([corr(X,Y,w) for w in W])
        result["temporal_slope"]={"status":"estimated","r":iv(bs[0,0],bs[1:,0]),"slope":iv(bs[0,1],bs[1:,1])}
        def dm(v,w):
            a=v.copy()
            for c in p.continent.unique():
                ix=p.continent.eq(c).to_numpy();den=w[ix].sum()
                if den>0:a[ix]-=w[ix]@v[ix]/den
            return a
        bs=np.array([corr(dm(X,w),dm(Y,w),w) for w in W])
        result["temporal_slope"]["continent_demeaned_slope"]=iv(bs[0,1],bs[1:,1])
        if min(result["increasing"]["support"]["areas"],result["decreasing"]["support"]["areas"])>=10:
            g=X>0;l=X<0
            with np.errstate(divide="ignore",invalid="ignore"):df=(W[:,g]@Y[g])/(W[:,g].sum(1))-(W[:,l]@Y[l])/(W[:,l].sum(1))
            result["increasing_minus_decreasing"]=iv(df[0],df[1:])
    return result,x,p
result={"schema":"kanso.forc_biomass_flux_macro.v1","source_head":HEAD,"source_receipts":receipts,"source_rows":{"full":len(raw),"simplified_before_duplicate_exclusion":len(d)+dup_n+replicate_n,"duplicate_simplified_rows":dup_n,"replicate_aggregates_removed":replicate_n,"target_replicate_rows_removed":target_n,"conversion_max_abs_error_before_replicate_exclusion":float(err),"remaining_target_conversion_max_error":remain,"wood_unmanaged_undisturbed":len(q)},"climate":climate_status,"panels":{}}
for name,t in [("primary",q[q["history.no.info"].eq(0)]),("unknown_history_included",q)]:
    a,x=flux(t);b,y,p=biomass(t);c,yy,pp=biomass(t,True)
    x.to_csv(O/(name+"_matched_flux.csv"),index=False);y.to_csv(O/(name+"_stock_intervals.csv"),index=False);p.to_csv(O/(name+"_adjacent_intervals.csv"),index=False)
    # For flux temporal exposure, exact adjacent reported intervals only.
    er=[]
    for z in x.to_dict("records"):
        e=exposure(z["lat"],z["lon"],z["start"],z["end"])
        if e:er.append({**z,**e})
    e=pd.DataFrame(er) if er else pd.DataFrame(columns=K+["geo","continent","block","start","end"])
    nextrows=[]
    for _,g in e.groupby(K):
        for r,s in zip(g.sort_values("start").to_dict("records")[:-1],g.sort_values("start").to_dict("records")[1:]):
            if r["end"]==s["start"]:
                nextrows.append({**s,"delta_dry":s["dry_fraction"]-r["dry_fraction"],"delta_GPP":s["GPP"]-r["GPP"],"delta_wood":s["wood"]-r["wood"]})
    t2=pd.DataFrame(nextrows) if nextrows else pd.DataFrame(columns=K+["geo","continent","block"])
    a["climate_matched"]=support(e);a["adjacent_flux_intervals"]=support(t2)
    fs=support(t2)
    a["temporal_drought_association"]={"status":"unresolved_support"}
    if fs["areas"]>=20 and fs["blocks"]>=15 and len(fs["continents"])>=3:
        W=resample(t2);p1=t2.delta_dry.to_numpy()
        v={}
        for k in ["delta_GPP","delta_wood"]:
            z=np.array([corr(p1,t2[k].to_numpy(),w) for w in W]);v[k]=iv(z[0,1],z[1:,1])
        a["temporal_drought_association"]={"status":"estimated","slopes":v}
    result["panels"][name]={"flux":a,"biomass":b,"strict_stock_metadata":c}
# Separate European forest reserve source preflight: official CKAN dataset resources, no outcomes.
try:
    u="https://www.envidat.ch/api/3/action/package_show?id=biomass-dynamics-temperate-forests-in-europe"
    rr=requests.get(u,timeout=25);rr.raise_for_status();v=rr.json()["result"]
    a=[]
    for z in v["resources"]:
        if str(z.get("name","")).lower().endswith((".rds",".rmd")) and "climspace" not in z["name"]:
            p=O/pathlib.Path(z["name"]).name
            try:r=get(z["url"],p);r["file"]=p.name;a.append(r)
            except Exception as e:a.append({"file":p.name,"error":str(e)})
    result["europe_preflight"]={"status":"metadata_and_resource_attempts","title":v["title"],"resources":a}
except Exception as e:result["europe_preflight"]={"status":"blocked","error":str(e)}
result["new_confirmatory_endpoints"]=0
(O/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("FORC_MACRO_JSON",json.dumps(result,allow_nan=False),flush=True)
