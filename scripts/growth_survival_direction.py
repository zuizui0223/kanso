#!/usr/bin/env python3
"""Growth-favourable climate direction vs survival and successful live growth."""
import argparse,hashlib,json,math,pathlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import niche_demographic_divergence_fia_pilot as p
import stage_structured_fia_forecast as s
ROOT=pathlib.Path(__file__).resolve().parents[1]
REGIONS={**s.REGIONS,"central_hardwoods":("OH","IN","IL"),"southern_uplands":("KY","TN","NC")}
s.TABLES["TREE"]=s.TABLES["TREE"]+["RECONCILECD","PREV_STATUS_CD"]
STAGES=("early","late","adult")
PRIMARY=("growth_success","survival","joint_success")
SECONDARY=("retention","joint_retention","growth_annual","survivor_ba_ratio","joint_live_ba_ratio")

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
    old=base[base.stage.isin(STAGES)][["CN","PLT_CN","sp","SUBP","DIA","stage"]].merge(q,left_on="PLT_CN",right_on="t0",validate="many_to_one")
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
    dead=usable&d.STATUSCD.eq(2)
    removed=usable&d.STATUSCD.eq(3)
    survive=alive|shrink
    known=survive|dead
    assert not ((alive&shrink)|(survive&dead)|(removed&known)).any()
    annual=np.full(len(d),np.nan)
    annual[alive.to_numpy()]=np.log(d.loc[alive,"DIA_next"].to_numpy()/d.loc[alive,"DIA"].to_numpy())/d.loc[alive,"dt"].to_numpy()
    grew=alive&(annual>=math.log(1.1)/5)
    d["growth_success"]=np.where(survive,grew.astype(float),np.nan)
    d["survival"]=np.where(known,survive.astype(float),np.nan)
    d["joint_success"]=np.where(known,grew.astype(float),np.nan)
    d["retention"]=np.where(known|removed,survive.astype(float),np.nan)
    d["joint_retention"]=np.where(known|removed,grew.astype(float),np.nan)
    d["growth_annual"]=annual
    d["survivor_ba_ratio"]=np.where(alive,(d.DIA_next/d.DIA)**2,np.nan)
    d["joint_live_ba_ratio"]=np.where(dead,0.,d.survivor_ba_ratio)
    d["state"]=state
    d["arm_eval"]=d.block.map(lambda b:int(hashlib.sha256(("growth-direction-v1|"+str(b)).encode()).hexdigest()[:8],16)%2)
    # Same spatial block must have same assignment in every state.
    audit.update({"reference_plots_unused_for_direction":len(ref),"evaluation_plots":len(q),"baseline_trees":len(d),
                  "known_primary":int(known.sum()),"measured_survivor":int(alive.sum()),"known_shrunk":int(shrink.sum()),
                  "explicit_dead":int(dead.sum()),"explicit_removed":int(removed.sum()),
                  "unresolved_excluding_removed":int((~(known|removed)).sum())})
    assert len(d)==audit["known_primary"]+audit["explicit_removed"]+audit["unresolved_excluding_removed"]
    assert audit["known_primary"]==audit["measured_survivor"]+audit["known_shrunk"]+audit["explicit_dead"]
    print("STATE",json.dumps(audit),flush=True)
    cols=["key","block","state","arm_eval","year0","dt","mat","map","sp","stage","DIA","ba_all","ba_own","sap_all",
          "growth_success","survival","joint_success","retention","joint_retention","growth_annual","survivor_ba_ratio","joint_live_ba_ratio"]
    return d[cols].copy(),audit


def base_support(d):
    return {"n":len(d),"plots":int(d.key.nunique()),"blocks":int(d.block.nunique()),
            "MAT_range":float(d.mat.max()-d.mat.min()) if len(d) else 0.}
def enough(a):
    return a["n"]>=100 and a["plots"]>=20 and a["blocks"]>=5 and a["MAT_range"]>=2.
def design(d):
    ld=np.log(d.DIA.to_numpy(float))
    x=np.column_stack([d["map"]/200.,ld,ld**2,d.dt,d.year0,np.log1p(d.ba_all),np.log1p(d.ba_own),np.log1p(d.sap_all)])
    sd=x.std(axis=0);sd=np.where(sd>1e-10,sd,1.)
    x=(x-x.mean(axis=0))/sd
    dum=pd.get_dummies(d.state,drop_first=True,dtype=float).to_numpy()
    return np.column_stack([d.mat/2.,np.ones(len(d)),x,dum])
def gram_beta(g,h):
    # Solve the residualized temperature coefficient with a nuisance pseudoinverse.
    # Batched dimensions: (...,p,p), (...,p).
    z=g[...,1:,1:];r=g[...,1:,0]
    coef=np.matmul(np.linalg.pinv(z,rcond=1e-10,hermitian=True),r[...,None])[...,0]
    den=g[...,0,0]-np.sum(g[...,0,1:]*coef,axis=-1)
    num=h[...,0]-np.sum(coef*h[...,1:],axis=-1)
    with np.errstate(divide="ignore",invalid="ignore"):
        return np.where(den>1e-8,num/den,np.nan)
def weighted_blocks(d,X,outcome,indices=None):
    y=d[outcome].to_numpy(float);m=np.isfinite(y)
    z=d.loc[m].copy()
    if len(z)<50 or z.block.nunique()<5:return None
    A=X[m];yy=y[m];w=1/z.groupby("key")[outcome].transform("size").to_numpy(float)
    Aw=A*np.sqrt(w[:,None]);yw=yy*np.sqrt(w)
    g=Aw.T@Aw;h=Aw.T@yw
    b=float(gram_beta(g,h))
    if not np.isfinite(b):return None
    info={"coefficient":b,"n":len(z),"plots":int(z.key.nunique()),"blocks":int(z.block.nunique()),"mean":float(np.average(yy,weights=w))}
    if indices is None:return info
    nblocks=len(indices);dim=A.shape[1]
    gs=np.zeros((nblocks,dim,dim));hs=np.zeros((nblocks,dim))
    for k,i in z.groupby("block").indices.items():
        a=Aw[i];gs[indices[k]]=a.T@a;hs[indices[k]]=a.T@yw[i]
    assert np.allclose(gs.sum(axis=0),g,rtol=1e-9,atol=1e-8)
    assert np.allclose(hs.sum(axis=0),h,rtol=1e-9,atol=1e-8)
    return info,gs,hs
def bounds(d,X,outcome,sign):
    y=d[outcome].to_numpy(float);known=np.isfinite(y)
    w=1/d.groupby("key")["mat"].transform("size").to_numpy(float)
    sq=np.sqrt(w);N=X[:,1:];r=X[:,0]
    residual=r-N@np.linalg.lstsq(N*sq[:,None],r*sq,rcond=1e-10)[0]
    den=np.sum(w*residual**2)
    if den<=1e-8:return None
    influence=sign*w*residual/den
    k=float(influence[known]@y[known]);u=influence[~known]
    lo=k+float(np.minimum(u,0).sum());hi=k+float(np.maximum(u,0).sum())
    for expected,fill in ((lo,(influence<0).astype(float)),(hi,(influence>0).astype(float))):
        yy=np.where(known,y,fill)
        direct=sign*float(gram_beta((X*sq[:,None]).T@(X*sq[:,None]),X.T@(w*yy)))
        assert np.isclose(direct,expected,atol=1e-8,rtol=1e-7)
    return [lo,hi]
def stat(point,draw):
    draw=np.asarray(draw);v=draw[np.isfinite(draw)]
    return {"estimate":float(point),"conditional_ci95":np.quantile(v,[.025,.975]).tolist() if len(v)>=400 else None,"valid_bootstraps":len(v)}
def aggregate(panels,stage,draws):
    if not panels:return {"status":"unresolved_no_paired_species"}
    out={"status":"evaluated","species":len(panels),"stems_direction":sum(a["base_direction"]["n"] for a in panels),
         "stems_validation":sum(a["base_validation"]["n"] for a in panels),
         "warm_direction_species":sum(a["orientation"]==1 for a in panels),
         "growth_direction_agrees":sum(a["validation"]["growth_success"]["oriented"]>0 for a in panels),"outcomes":{}}
    for k in PRIMARY+SECONDARY:
        available=[a for a in panels if k in a["validation"]]
        if not available:continue
        values=np.array([a["validation"][k]["oriented"] for a in available])
        b=np.stack([draws[(a["sp"],stage,k)] for a in available])
        # all selected species contribute to a valid draw; no changing composition
        res=stat(values.mean(),b.mean(axis=0))
        res["species"]=len(available)
        res["resolved_validation_stems"]=sum(a["validation"][k]["n"] for a in available)
        if k in ("survival","joint_success"):
            bs=[a["validation"][k].get("all_eligible_bounds") for a in available]
            if all(v is not None for v in bs):
                res["mean_all_eligible_bounds"]=np.mean(bs,axis=0).tolist()
        out["outcomes"][k]=res
    return out

def analyze(d,out):
    d=d.reset_index(drop=True)
    assert d.groupby("block").arm_eval.nunique().max()==1
    assert not set(d.loc[d.arm_eval==0,"key"])&set(d.loc[d.arm_eval==1,"key"])
    blocks=sorted(d.loc[d.arm_eval==1,"block"].unique())
    ind={b:i for i,b in enumerate(blocks)}
    rng=np.random.default_rng(284630)
    ix=rng.integers(0,len(blocks),(500,len(blocks)))
    # bootstrap block multiplicity, shared across every outcome and species
    freq=np.stack([np.bincount(r,minlength=len(blocks)) for r in ix]).astype(float)
    support=[];panels={};draws={}
    for sp,g in d.groupby("sp",sort=True):
        parts={}
        for stage in STAGES:
            a=g[g.stage.eq(stage)&g.arm_eval.eq(0)].copy()
            b=g[g.stage.eq(stage)&g.arm_eval.eq(1)].copy()
            parts[stage]=(a,b,base_support(a),base_support(b))
        if not all(enough(parts[st][k]) for st in ("early","adult") for k in (2,3)):
            continue
        for stage in STAGES:
            a,b,sa,sb=parts[stage]
            if not enough(sa) or not enough(sb):
                support.append({"sp":str(sp),"stage":stage,"status":"baseline_support_failed","direction":sa,"validation":sb});continue
            X0=design(a);X1=design(b)
            train={k:weighted_blocks(a,X0,k) for k in PRIMARY}
            val={k:weighted_blocks(b,X1,k,ind) for k in PRIMARY}
            if any(train[k] is None or val[k] is None for k in PRIMARY):
                support.append({"sp":str(sp),"stage":stage,"status":"primary_outcome_support_failed","direction":sa,"validation":sb,
                               "direction_estimable":[k for k,v in train.items() if v is not None],"validation_estimable":[k for k,v in val.items() if v is not None]})
                continue
            sign=1 if train["growth_success"]["coefficient"]>=0 else -1
            q={"sp":str(sp),"stage":stage,"orientation":sign,"base_direction":sa,"base_validation":sb,"direction":train,"validation":{}}
            val.update({k:weighted_blocks(b,X1,k,ind) for k in SECONDARY})
            for k,pack in val.items():
                if pack is None:continue
                info,gs,hs=pack;info["oriented"]=sign*info["coefficient"]
                if k in ("survival","joint_success"):
                    info["all_eligible_bounds"]=bounds(b,X1,k,sign)
                q["validation"][k]=info
                gg=np.einsum("rb,bpq->rpq",freq,gs)
                hh=freq@hs
                draws[(str(sp),stage,k)]=sign*gram_beta(gg,hh)
            panels[(str(sp),stage)]=q
    pairs=sorted({sp for sp,st in panels if st=="early"}&{sp for sp,st in panels if st=="adult"})
    info={"baseline_stems":len(d),"baseline_plots":int(d.key.nunique()),"baseline_species":int(d.sp.nunique()),
          "direction_blocks":int(d.loc[d.arm_eval==0,"block"].nunique()),"validation_blocks":len(blocks),
          "paired_species":len(pairs),"paired_species_codes":pairs,"support_failures":support,"stages":{},"adult_minus_early":{}}
    for st in STAGES:
        ps=[panels[(sp,st)] for sp in pairs if (sp,st) in panels]
        info["stages"][st]=aggregate(ps,st,draws)
    if pairs:
        info["same_thermal_direction_species"]=sum(panels[(sp,"early")]["orientation"]==panels[(sp,"adult")]["orientation"] for sp in pairs)
        for k in PRIMARY:
            point=np.mean([panels[(sp,"adult")]["validation"][k]["oriented"]-panels[(sp,"early")]["validation"][k]["oriented"] for sp in pairs])
            b=np.stack([draws[(sp,"adult",k)]-draws[(sp,"early",k)] for sp in pairs]).mean(axis=0)
            info["adult_minus_early"][k]=stat(point,b)
    rows=[]
    for (sp,stage),a in sorted(panels.items()):
        for k,x in a["validation"].items():
            rows.append({"sp":sp,"stage":stage,"included_matched_primary_species":sp in pairs,
                         "orientation":a["orientation"],"direction_growth_coefficient":a["direction"]["growth_success"]["coefficient"],
                         "outcome":k,"validation_raw_coefficient":x["coefficient"],"validation_oriented_coefficient":x["oriented"],
                         "n":x["n"],"plots":x["plots"],"blocks":x["blocks"],"mean":x["mean"],
                         "bounds_lo":(x.get("all_eligible_bounds") or [None,None])[0],
                         "bounds_hi":(x.get("all_eligible_bounds") or [None,None])[1]})
    pd.DataFrame(rows).to_csv(out/"species_stage_coefficients.csv",index=False)
    info["status"]="evaluated" if pairs else "unresolved_paired_species"
    return info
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
    d=pd.concat([v[0] for v in items],ignore_index=True)
    r={"schema":"284b.growth_survival_direction.v1","region":args.region,"source_hashes_verified":len(prov),
       "state_audits":[v[1] for v in items],"new_confirmatory_endpoints":0}
    if len(d):r.update(analyze(d,args.out))
    else:r["status"]="unresolved_no_baseline_trees"
    (args.out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RESULT_JSON",json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
