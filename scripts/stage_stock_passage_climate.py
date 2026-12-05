#!/usr/bin/env python3
"""Climate-stratified standing stock vs longitudinal size passage; 15-state pilot."""
import argparse, json, math, pathlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import niche_demographic_divergence_fia_pilot as p
import stage_structured_fia_forecast as s

ROOT=pathlib.Path(__file__).resolve().parents[1]
REGIONS={**s.REGIONS,"central_hardwoods":("OH","IN","IL"),"southern_uplands":("KY","TN","NC")}
s.TABLES["TREE"]=s.TABLES["TREE"]+["RECONCILECD","PREV_STATUS_CD"]
STAGES=("early","late","adult")

def linked_pairs(v):
    a=v[(v.arm==1)&v.year.between(2013,2018)][["CN","key","year","LAT","LON"]].rename(columns={"CN":"t0","year":"year0"})
    b=v[v.arm==1][["CN","key","year","PREV_PLT_CN"]].rename(columns={"CN":"t1","year":"year1"})
    q=a.merge(b,left_on=["key","t0"],right_on=["key","PREV_PLT_CN"],how="inner")
    q["dt"]=q.year1-q.year0
    return q[q.dt.between(4,8)].sort_values(["year0","year1","t0","t1"]).drop_duplicates("key").copy()

def state_data(root,state):
    v=s.read(root,state,"PLOT")
    assert v.CN.notna().all() and not v.CN.duplicated().any()
    v=v.dropna(subset=["STATECD","UNITCD","COUNTYCD","PLOT","LAT","LON","MEASYEAR"]).copy()
    v["key"]=p.physical(v);v["year"]=v.MEASYEAR;v["arm"]=v.key.map(p.arm)
    v=v[v.year.between(2004,2024)&v.PLOT_STATUS_CD.eq(1)&v.DESIGNCD.eq(1)].copy()
    audit={"state":state,"design_visits":len(v)}
    c=s.read(root,state,"COND");c=c[c.PLT_CN.isin(v.CN)].copy()
    c["ok"]=c.COND_STATUS_CD.eq(1)&np.isclose(c.CONDPROP_UNADJ,1,atol=1e-6)&np.isclose(c.MICRPROP_UNADJ,1,atol=1e-6)&np.isclose(c.SUBPPROP_UNADJ,1,atol=1e-6)&c[["TRTCD1","TRTCD2","TRTCD3"]].fillna(0).eq(0).all(axis=1)
    c=c.groupby("PLT_CN").agg(n=("ok","size"),ok=("ok","all"))
    sub=s.read(root,state,"SUBPLOT");sub=sub[sub.PLT_CN.isin(v.CN)&sub.SUBP.isin([1,2,3,4])].copy()
    sub["ok"]=sub.SUBP_STATUS_CD.eq(1)
    u=sub.groupby("PLT_CN").agg(n=("ok","size"),k=("SUBP","nunique"),ok=("ok","all"))
    v=v[v.CN.isin(c[(c.n==1)&c.ok].index)&v.CN.isin(u[(u.n==4)&(u.k==4)&u.ok].index)].copy()
    audit["complete_area_visits"]=len(v)
    t=s.read(root,state,"TREE");t=t[t.PLT_CN.isin(v.CN)].copy()
    assert t.CN.notna().all() and not t.CN.duplicated().any()
    sp=pd.to_numeric(t.SPCD,errors="coerce")
    t["sp"]=sp.where(sp.notna()&sp.gt(0)&sp.eq(np.floor(sp))).astype("Int64").astype("string")
    t["stage"]=s.stage_of(t)
    bad=(t.STATUSCD.eq(1)&(t.sp.isna()|~t.SUBP.isin([1,2,3,4])|t.stage.eq("other")))|t.STATUSCD.isna()
    v=v[~v.CN.isin(set(t.loc[bad,"PLT_CN"]))].copy()
    audit["invalid_visit_exclusions"]=int(t.loc[bad,"PLT_CN"].nunique())
    ref=v[(v.arm==0)&v.year.between(2004,2012)].sort_values(["year","CN"]).drop_duplicates("key").copy()
    q=linked_pairs(v)
    assert not set(ref.key)&set(q.key)
    climate=p.climate_frame(v[v.CN.isin(set(ref.CN)|set(q.t0))][["CN","LAT","LON"]].copy(),root/"climate.zip")
    climate["bin"]=np.floor(climate.mat/2).astype(int).astype(str)+"|"+np.floor(climate["map"]/200).astype(int).astype(str)
    ref=ref[["CN","key"]].merge(climate[["CN","bin"]],on="CN",validate="one_to_one")
    q=q.merge(climate[["CN","bin","mat","map"]],left_on="t0",right_on="CN",validate="one_to_one").drop(columns="CN")
    q["block"]=np.floor(q.LAT).astype(int).astype(str)+"|"+np.floor(q.LON).astype(int).astype(str)
    needed=set(ref.CN)|set(q.t0)|set(q.t1)
    t=t[t.PLT_CN.isin(needed)].copy()
    live=t[t.stage.isin(STAGES)].copy()
    ref_counts=live[live.PLT_CN.isin(ref.CN)].groupby(["PLT_CN","sp","stage"],as_index=False).size().rename(columns={"size":"n"})
    ref_counts=ref_counts.merge(ref[["CN","bin"]],left_on="PLT_CN",right_on="CN",validate="many_to_one").drop(columns="CN")
    base=live[live.PLT_CN.isin(q.t0)].copy()
    base["ba"]=np.where(base.stage.eq("adult"),np.pi*(base.DIA/2)**2*base.TPA_UNADJ,0.)
    base["sap"]=base.stage.isin(["early","late"]).astype(int)
    plot=base.groupby("PLT_CN").agg(ba_all=("ba","sum"),sap_all=("sap","sum")).reset_index()
    own=base.groupby(["PLT_CN","sp"],as_index=False).agg(ba_own=("ba","sum"))
    old=base[base.stage.isin(["early","late"])][["CN","PLT_CN","sp","SUBP","DIA","stage"]].merge(q,left_on="PLT_CN",right_on="t0",validate="many_to_one")
    old=old.merge(plot,on="PLT_CN",validate="many_to_one").merge(own,on=["PLT_CN","sp"],validate="many_to_one")
    nxt=t[t.PLT_CN.isin(q.t1)&t.PREV_TRE_CN.notna()][["PLT_CN","PREV_TRE_CN","sp","SUBP","DIA","stage","STATUSCD","RECONCILECD","PREV_STATUS_CD"]].copy()
    du=nxt.duplicated(["PLT_CN","PREV_TRE_CN"],keep=False)
    audit["ambiguous_link_rows"]=int(du.sum());nxt=nxt[~du]
    nxt=nxt.rename(columns={k:k+"_next" for k in ("sp","SUBP","DIA","stage")})
    nxt=nxt.rename(columns={"PLT_CN":"t1"})
    d=old.merge(nxt,left_on=["t1","CN"],right_on=["t1","PREV_TRE_CN"],how="left",validate="one_to_one")
    identity=d.sp_next.notna()&d.sp.eq(d.sp_next).fillna(False)&d.SUBP.eq(d.SUBP_next)
    usable=identity&~d.RECONCILECD.isin([3,4,6,7,8,9])&(d.PREV_STATUS_CD.isna()|d.PREV_STATUS_CD.eq(1))
    alive=usable&d.STATUSCD.eq(1)&d.stage_next.isin(STAGES)
    shrink=usable&d.STATUSCD.eq(0)&d.RECONCILECD.eq(5)
    loss=usable&d.STATUSCD.isin([2,3])
    known=alive|shrink|loss
    threshold=np.where(d.stage.eq("early"),3.,5.)
    d["passage"]=np.where(known,(alive&d.DIA_next.ge(threshold)).astype(float),np.nan)
    d["loss"]=np.where(known,loss.astype(float),np.nan)
    d["passage_given_measured_live"]=np.where(alive,d.DIA_next.ge(threshold).astype(float),np.nan)
    d["growth_given_measured_live"]=np.where(alive,(d.DIA_next-d.DIA)/d.dt,np.nan)
    d["known"]=known;d["state"]=state
    audit.update({"reference_plots":len(ref),"evaluation_plots":len(q),"baseline_saplings":len(d),"explicit_known":int(known.sum()),"measured_live":int(alive.sum()),"dead_removed":int(loss.sum()),"known_shrunk":int(shrink.sum()),"unresolved":int((~known).sum())})
    assert int(known.sum())==int(alive.sum()+shrink.sum()+loss.sum())
    print("STATE",json.dumps(audit),flush=True)
    cols=["key","block","state","year0","dt","bin","mat","map","sp","stage","DIA","ba_all","ba_own","sap_all","passage","loss","passage_given_measured_live","growth_given_measured_live","known"]
    return ref,ref_counts,d[cols].copy(),audit

def ref_scores(ref,c,up,down):
    av=ref.bin.value_counts()
    c=c[c.bin.isin(av[av>=10].index)&c.stage.isin([up,down])].copy()
    a=c.groupby(["sp","stage"]).agg(occupied=("PLT_CN","nunique"),stems=("n","sum"))
    occ=a.occupied.unstack(fill_value=0).reindex(columns=[up,down],fill_value=0)
    totals=a.stems.unstack(fill_value=0).reindex(columns=[up,down],fill_value=0)
    good=occ[(occ[up]>=40)&(occ[down]>=40)].index
    b=c[c.sp.isin(good)].groupby(["sp","bin","stage"]).agg(occupied=("PLT_CN","nunique"),stems=("n","sum"))
    if b.empty:return pd.DataFrame(columns=["sp","bin","R"]),{"reference_species":len(good),"supported_species_bins":0}
    occ_b=b.occupied.unstack(fill_value=0).reindex(columns=[up,down],fill_value=0)
    n_b=b.stems.unstack(fill_value=0).reindex(columns=[up,down],fill_value=0)
    good_b=occ_b[(occ_b[up]>=5)&(occ_b[down]>=5)].index
    rows=[]
    for sp,cl in good_b:
        n0,n1=n_b.loc[(sp,cl),[up,down]]
        g0,g1=totals.loc[sp,[up,down]]
        r=math.log2((n0+.5)/(n1+.5))-math.log2((g0+.5)/(g1+.5))
        rows.append((sp,cl,r,int(n0),int(n1),int(occ_b.loc[(sp,cl),up]),int(occ_b.loc[(sp,cl),down])))
    return pd.DataFrame(rows,columns=["sp","bin","R","up_stems","down_stems","up_plots","down_plots"]),{"reference_species":len(good),"supported_species_bins":len(rows),"supported_climate_bins":int((av>=10).sum())}

def design(d,climate=False):
    x=np.column_stack([d.DIA,d.DIA**2,d.dt,d.year0,np.log1p(d.ba_all),np.log1p(d.ba_own),np.log1p(d.sap_all)])
    if climate:x=np.column_stack([x,d.mat,d["map"]])
    sd=x.std(axis=0);sd=np.where(sd>1e-10,sd,1.)
    x=(x-x.mean(axis=0))/sd
    dum=pd.get_dummies(d[["sp","state"]],drop_first=True,dtype=float).to_numpy()
    return np.column_stack([d.R.to_numpy(),np.ones(len(d)),x,dum])

def slope_gram(g,h):
    # FWL via nuisance pseudoinverse, including dropped bootstrap species levels.
    z=g[1:,1:];r=g[1:,0]
    proj=np.linalg.lstsq(z,r,rcond=1e-10)[0]
    denom=g[0,0]-g[0,1:]@proj
    if denom<=1e-8:return None
    return float((h[0]-proj@h[1:])/denom)

def estimate(d,outcome,climate=False,bounds=False):
    y0=d[outcome].to_numpy(float)
    known=np.isfinite(y0)
    # Outcome-specific support; all eligible stems used in the missing-fate bounds.
    z=d.loc[known].copy()
    out={"eligible":len(d),"resolved":len(z),"unknown":int((~known).sum()),"plots":int(z.key.nunique()),"species":int(z.sp.nunique()),"blocks":int(z.block.nunique())}
    if len(z)<100 or z.block.nunique()<8 or z.sp.nunique()<2:
        return {**out,"status":"unresolved_support"}
    X=design(z,climate);y=z[outcome].to_numpy(float)
    w=1/z.groupby("key")[outcome].transform("size").to_numpy()
    Xw=X*np.sqrt(w[:,None]);yw=y*np.sqrt(w)
    g=Xw.T@Xw;h=Xw.T@yw
    b=slope_gram(g,h)
    if b is None:return {**out,"status":"unresolved_rank"}
    # Refit every spatial-block bootstrap; reference estimates fixed.
    bmat=[];bvec=[]
    for idx in z.groupby("block").indices.values():
        a=Xw[idx];bmat.append(a.T@a);bvec.append(a.T@yw[idx])
    m=np.stack(bmat);v=np.stack(bvec)
    rng=np.random.default_rng(284329);samples=[]
    for i in range(500):
        k=rng.integers(0,len(m),len(m))
        bb=slope_gram(m[k].sum(axis=0),v[k].sum(axis=0))
        if bb is not None and np.isfinite(bb):samples.append(bb)
    out.update({"status":"evaluated","slope_per_doubling":b,"conditional_ci95":np.quantile(samples,[.025,.975]).tolist() if len(samples)>=400 else None,"valid_bootstraps":len(samples),"raw_mean_among_resolved":float(y.mean()),"plot_equal_mean_among_resolved":float(np.average(y,weights=w))})
    if bounds:
        A=design(d,climate);w0=1/d.groupby("key")["R"].transform("size").to_numpy()
        rr=A[:,0];N=A[:,1:]
        sq=np.sqrt(w0)
        residual=rr-N@np.linalg.lstsq(N*sq[:,None],rr*sq,rcond=1e-10)[0]
        denom=float(np.sum(w0*residual**2))
        if denom>1e-8:
            influence=w0*residual/denom
            k=float(influence[known]@y0[known]);h0=influence[~known]
            lo=k+float(np.minimum(h0,0).sum());hi=k+float(np.maximum(h0,0).sum())
            out["all_eligible_ols_identification_bounds_unknown_0_1"]=[lo,hi]
            out["all_eligible_lower_passage_fraction"]=float(np.nansum(y0)/len(d))
            out["all_eligible_upper_passage_fraction"]=float((np.nansum(y0)+(~known).sum())/len(d))
            # Independent check: direct fit on outcome vectors attaining extremes.
            for target,values in ((lo,np.where(influence<0,1.,0.)),(hi,np.where(influence>0,1.,0.))):
                yy=np.where(known,y0,values)
                direct=slope_gram((A*sq[:,None]).T@(A*sq[:,None]),A.T@(w0*yy))
                assert direct is not None and np.isclose(direct,target,atol=1e-8)
    return out

def analyze(ref,counts,d,out,up,down):
    scores,a=ref_scores(ref,counts,up,down)
    if scores.empty:return {"reference":a,"status":"unresolved_reference_support"}
    scores.to_csv(out/f"reference_{up}_{down}.csv",index=False)
    d=d[d.stage.eq(up)].merge(scores[["sp","bin","R"]],on=["sp","bin"],validate="many_to_one").copy()
    n=d.groupby("sp").agg(n=("R","size"),plots=("key","nunique"),bins=("bin","nunique"))
    keep=n[(n.n>=100)&(n.plots>=20)&(n.bins>=3)].index
    d=d[d.sp.isin(keep)].reset_index(drop=True)
    a.update({"baseline_supported_stems":len(d),"baseline_supported_plots":int(d.key.nunique()),"baseline_supported_species":int(d.sp.nunique())})
    r={"reference":a,"status":"evaluated" if len(d) else "unresolved_support"}
    if not len(d):return r
    r["primary_passage"]=estimate(d,"passage",bounds=True)
    r["passage_adjusted_climate"]=estimate(d,"passage",climate=True)
    for outcome in ("loss","passage_given_measured_live","growth_given_measured_live"):
        r[outcome]=estimate(d,outcome)
    # Report exact conditional fate counts per species-bin, no plot coordinates or IDs.
    d["resolved_passage"]=d.passage.notna().astype(int)
    d.groupby(["sp","bin"],as_index=False).agg(R=("R","first"),baseline=("R","size"),resolved=("resolved_passage","sum"),passed=("passage","sum"),loss=("loss","sum"),plots=("key","nunique")).to_csv(out/f"evaluation_{up}_{down}.csv",index=False)
    return r

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--region",choices=REGIONS,required=True);ap.add_argument("--data",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);args=ap.parse_args()
    args.data.mkdir(parents=True,exist_ok=True);args.out.mkdir(parents=True,exist_ok=True)
    pins=json.loads((ROOT/"config/stage_structured_fia_sources_sha256_v1.json").read_text())
    ext=json.loads((ROOT/"config/stage_forecast_four_census_sources_sha256_v1.json").read_text())
    pins.update({k:v["sha256"] for k,v in ext.items()});assert len(pins)==61
    urls=[(p.CLIMATE,args.data/"climate.zip")]+[(f"{p.BASE}{st}_{t}.zip",args.data/f"{st}_{t}.zip") for st in REGIONS[args.region] for t in s.TABLES]
    prov={}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for (_,f),rec in zip(urls,ex.map(lambda u:p.acquire(*u),urls)):
            if rec["sha256"]!=pins[f.name]:raise ValueError("SOURCE_VERSION_CHANGED "+f.name)
            prov[f.name]=rec;print("VERIFIED_SOURCE",f.name,flush=True)
    (args.out/"provenance.json").write_text(json.dumps(prov,indent=2)+"\n")
    items=[state_data(args.data,st) for st in REGIONS[args.region]]
    ref,c,d=[pd.concat([x[i] for x in items],ignore_index=True) for i in range(3)]
    assert not set(ref.key)&set(d.key)
    result={"schema":"284b.stage_stock_passage_climate.v1","status":"exploratory_stage_stock_passage","region":args.region,"hashes_verified":len(prov),"state_audits":[x[3] for x in items],"new_confirmatory_endpoints":0}
    result["early_late"]=analyze(ref,c,d,args.out,"early","late")
    result["late_adult"]=analyze(ref,c,d,args.out,"late","adult")
    (args.out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("RESULT_JSON",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
