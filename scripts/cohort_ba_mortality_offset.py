#!/usr/bin/env python3
"""Paired-cohort basal-area accounting on pinned FIA trees, no new sealed endpoint."""
from __future__ import annotations
import argparse, json, pathlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import growth_survival_direction as g

ROOT=pathlib.Path(__file__).resolve().parents[1]
REGIONS=g.REGIONS
OUTCOMES=("survivor_only","gain","mortality","net")
WEIGHTS=("initial_ba","equal_stem")

def weights(d,mode):
    a=d.DIA.to_numpy(float)**2 if mode=="initial_ba" else np.ones(len(d))
    w=a/pd.Series(a,index=d.index).groupby(d.key).transform("sum").to_numpy()
    if not np.allclose(pd.Series(w,index=d.index).groupby(d.key).sum(),1):raise ValueError("plot weight")
    return w

def fit_matrix(d,X,Y,mode,blocks,mult):
    """Fixed design/weights; shared block multipliers; direct FWL point check."""
    if len(d)<50 or d.block.nunique()<5:return None
    w=weights(d,mode);sq=np.sqrt(w)
    A=X*sq[:,None];B=Y*sq[:,None]
    dim=X.shape[1];k=Y.shape[1]
    gs=np.zeros((len(blocks),dim,dim));hs=np.zeros((len(blocks),dim,k))
    for block,i in d.groupby("block").indices.items():
        x=A[i];y=B[i];gs[blocks[block]]=x.T@x;hs[blocks[block]]=x.T@y
    G=gs.sum(axis=0);H=hs.sum(axis=0)
    # Direct residualized WLS is independent of gram-matrix computation.
    z=A[:,1:];r=A[:,0];e=r-z@np.linalg.lstsq(z,r,rcond=1e-10)[0]
    den=float(e@e)
    if den<=1e-8:return None
    point=e@B/den
    check=np.array([float(g.gram_beta(G,H[:,i])) for i in range(k)])
    if not np.all(np.isfinite(check)) or not np.allclose(point,check,atol=1e-6,rtol=1e-5):return None
    GG=np.einsum("rb,bpq->rpq",mult,gs);HH=np.einsum("rb,bpk->rpk",mult,hs)
    # Solve nuisance residualization once for all outcomes.
    Z=GG[...,1:,1:];R=GG[...,1:,0]
    C=(np.linalg.pinv(Z,rcond=1e-10,hermitian=True)@R[...,None])[...,0]
    D=GG[...,0,0]-np.sum(GG[...,0,1:]*C,axis=1)
    Num=HH[:,0,:]-np.einsum("rp,rpk->rk",C,HH[:,1:,:])
    with np.errstate(divide="ignore",invalid="ignore"):
        draw=np.where(D[:,None]>1e-8,Num/D[:,None],np.nan)
    return point,draw

def ba_panel(b,X,sign,mode,blocks,mult):
    measured=np.isfinite(b.survivor_ba_ratio.to_numpy(float))
    dead=b.survival.eq(0).to_numpy()
    if np.any(measured&dead):raise ValueError("survivor/death collision")
    keep=measured|dead
    all_ba=float(np.sum(b.DIA.to_numpy(float)**2))
    excluded_ba=float(np.sum(b.loc[~keep,"DIA"].to_numpy(float)**2))
    info={"baseline":len(b),"known_ba":int(keep.sum()),"measured_live":int(measured.sum()),"dead":int(dead.sum()),
          "excluded":int((~keep).sum()),"excluded_initial_ba_fraction":excluded_ba/all_ba,
          "plots_known":int(b.loc[keep,"key"].nunique()),"blocks_known":int(b.loc[keep,"block"].nunique())}
    z=b.loc[keep].copy();Y=z.joint_live_ba_ratio.to_numpy(float)
    G=np.where(z.survival.eq(1),Y-1,0.);M=z.survival.eq(0).to_numpy(float)
    if not np.isfinite(Y).all() or not np.allclose(Y,1+G-M,atol=1e-12,rtol=1e-12):raise ValueError("individual accounting")
    c=fit_matrix(z,X[keep],np.column_stack([G,M,Y]),mode,blocks,mult)
    a=b.loc[measured].copy()
    f=fit_matrix(a,X[measured],a.survivor_ba_ratio.to_numpy(float)[:,None],mode,blocks,mult)
    if c is None or f is None:return None,info
    p,draw=c;pc,dc=f
    if not np.isclose(p[2],p[0]-p[1],atol=1e-8,rtol=1e-8):raise ValueError("point decomposition")
    valid=np.isfinite(draw).all(axis=1)
    if not np.allclose(draw[valid,2],draw[valid,0]-draw[valid,1],atol=1e-6,rtol=1e-6):raise ValueError("bootstrap decomposition")
    result=sign*np.r_[pc,p];boots=sign*np.column_stack([dc,draw])
    w=weights(z,mode)
    info["observed_cohort_mean_ratio"]=float(w@Y/w.sum())
    info["observed_gain"]=float(w@G/w.sum());info["observed_mortality"]=float(w@M/w.sum())
    return (result,boots),info

def stat(p,x):
    x=np.asarray(x);f=x[np.isfinite(x)]
    return {"estimate":float(p),"conditional_ci95":np.quantile(f,[.025,.975]).tolist() if len(f)>=800 else None,"valid_bootstraps":len(f)}

def summarize(panels):
    if not panels:return {"status":"unresolved_no_species"}
    point=np.array([x["point"] for x in panels]);draw=np.stack([x["draw"] for x in panels])
    P=point.mean(axis=0);D=draw.mean(axis=0)
    if not np.isclose(P[3],P[1]-P[2],atol=1e-8):raise ValueError("aggregate identity")
    valid=np.isfinite(D).all(axis=1)
    if not np.allclose(D[valid,3],D[valid,1]-D[valid,2],atol=1e-6,rtol=1e-6):raise ValueError("aggregate bootstrap identity")
    metrics={k:stat(P[i],D[:,i]) for i,k in enumerate(OUTCOMES)}
    ci=lambda k:metrics[k]["conditional_ci95"]
    positive=lambda k:ci(k) is not None and ci(k)[0]>0
    negative=lambda k:ci(k) is not None and ci(k)[1]<0
    offset=positive("survivor_only") and positive("gain") and positive("mortality")
    return {"status":"evaluated","species":len(panels),"species_codes":[x["sp"] for x in panels],
            "known_ba_stems":sum(x["info"]["known_ba"] for x in panels),"baseline_stems":sum(x["info"]["baseline"] for x in panels),
            "excluded_ba_fraction_range":[min(x["info"]["excluded_initial_ba_fraction"] for x in panels),max(x["info"]["excluded_initial_ba_fraction"] for x in panels)],
            "metrics":metrics,"mortality_offset_supported":offset,"strong_reversal_supported":offset and negative("net"),
            "species_point_gain_positive_mortality_positive_net_negative":int(np.sum((point[:,1]>0)&(point[:,2]>0)&(point[:,3]<0))),
            "species_point_survivor_positive_net_negative":int(np.sum((point[:,0]>0)&(point[:,3]<0))),
            "species_point_gain_positive":int(np.sum(point[:,1]>0)),"species_point_mortality_positive":int(np.sum(point[:,2]>0))}

def analyze(d,region,out,old):
    expected=old["regions"][region]["summary"]
    assert len(d)==expected["baseline_stems"] and d.key.nunique()==expected["baseline_plots"]
    assert d.groupby("block").arm_eval.nunique().max()==1
    assert not set(d.loc[d.arm_eval==0,"key"])&set(d.loc[d.arm_eval==1,"key"])
    archived=json.loads((ROOT/"config/cohort_ba_original_growth_orientations_v1.json").read_text())["orientations"][region]
    prior=set(expected["paired_species_codes"])
    blocks={b:i for i,b in enumerate(sorted(d.loc[d.arm_eval==1,"block"].unique()))}
    mult=np.random.default_rng(284602).exponential(size=(1000,len(blocks)))
    checked={};failure=[];panels={m:{} for m in WEIGHTS};records=[]
    for sp,dd in d.groupby("sp",sort=True):
        sp=str(sp)
        for stage in ("adult","early","late"):
            key=f"{sp}|{stage}"
            if stage!="adult" and key not in archived:continue
            a=dd[dd.stage.eq(stage)&dd.arm_eval.eq(0)].copy()
            b=dd[dd.stage.eq(stage)&dd.arm_eval.eq(1)].copy()
            sa,sb=g.base_support(a),g.base_support(b)
            if not g.enough(sa) or not g.enough(sb):
                failure.append({"sp":sp,"stage":stage,"reason":"baseline_support","direction":sa,"validation":sb});continue
            A,B=g.design(a),g.design(b)
            tr={k:g.weighted_blocks(a,A,k) for k in g.PRIMARY}
            va={k:g.weighted_blocks(b,B,k) for k in g.PRIMARY}
            if any(tr[k] is None or va[k] is None for k in g.PRIMARY):
                failure.append({"sp":sp,"stage":stage,"reason":"original_outcome_support"});continue
            sign=1 if tr["growth_success"]["coefficient"]>=0 else -1
            if key in archived:
                if sign!=archived[key]:raise ValueError("original orientation changed "+key)
                checked[key]=sign
            for mode in WEIGHTS:
                p,info=ba_panel(b,B,sign,mode,blocks,mult)
                if p is None:
                    failure.append({"sp":sp,"stage":stage,"weighting":mode,"reason":"BA_fit_support",**info});continue
                point,draw=p
                row={"sp":sp,"stage":stage,"mode":mode,"orientation":sign,"original_paired":sp in prior,
                     "point":point,"draw":draw,"info":info}
                panels[mode][(sp,stage)]=row
                for i,k in enumerate(OUTCOMES):
                    st=stat(point[i],draw[:,i])
                    ci=st["conditional_ci95"] or [None,None]
                    records.append({"sp":sp,"stage":stage,"weighting":mode,"orientation":sign,
                         "original_paired":sp in prior,"outcome":k,"estimate":st["estimate"],
                         "ci_low":ci[0],"ci_high":ci[1],"valid_bootstraps":st["valid_bootstraps"],**info})
    if checked!=archived:raise ValueError("not all prior orientations reproduced")
    res={"baseline_stems":len(d),"baseline_plots":int(d.key.nunique()),"verified_original_orientations":len(checked),
         "original_paired_species":len(prior),"support_failures":failure,"weights":{}}
    common_adult=set(k for k in panels["initial_ba"] if k[1]=="adult")&set(k for k in panels["equal_stem"] if k[1]=="adult")
    for mode,dic in panels.items():
        a=[dic[k] for k in sorted(common_adult)]
        matched=set(sp for sp in prior if (sp,"adult") in dic and (sp,"early") in dic)
        groups={"all_adult_same_weight_support":a,
                "paired_adult":[dic[(sp,"adult")] for sp in sorted(matched)],
                "paired_early":[dic[(sp,"early")] for sp in sorted(matched)],
                "original_late":[dic[k] for k in sorted(dic) if k[1]=="late" and k[0] in prior]}
        ans={k:summarize(v) for k,v in groups.items()}
        if matched:
            P=np.mean([dic[(sp,"adult")]["point"]-dic[(sp,"early")]["point"] for sp in sorted(matched)],axis=0)
            D=np.mean([dic[(sp,"adult")]["draw"]-dic[(sp,"early")]["draw"] for sp in sorted(matched)],axis=0)
            ans["paired_adult_minus_early"]={"species":len(matched),"metrics":{k:stat(P[i],D[:,i]) for i,k in enumerate(OUTCOMES)}}
        res["weights"][mode]=ans
    pd.DataFrame(records).to_csv(out/"species_ba_decomposition.csv",index=False)
    res["status"]="evaluated" if common_adult else "unresolved_no_adult_support"
    return res

def self_test():
    # Known cohort with mixed survival, exact weighted identity and excluded unknown.
    rng=np.random.default_rng(204)
    n=600;b=pd.DataFrame({"key":np.repeat(np.arange(60),10),"block":np.repeat(np.arange(10),60),
        "DIA":rng.uniform(5,20,n)})
    live=rng.random(n)>.25; ratio=1+rng.uniform(0,.5,n)
    b["survival"]=live.astype(float);b["survivor_ba_ratio"]=np.where(live,ratio,np.nan)
    b["joint_live_ba_ratio"]=np.where(live,ratio,0.)
    b.loc[0,["survival","survivor_ba_ratio","joint_live_ba_ratio"]]=np.nan
    X=np.column_stack([rng.normal(size=n),np.ones(n),rng.normal(size=n)])
    mul=rng.exponential(size=(1000,10))
    for mode in WEIGHTS:
        t,info=ba_panel(b,X,1,mode,{i:i for i in range(10)},mul)
        assert t is not None and info["known_ba"]==n-1 and info["excluded"]==1
        P,D=t;assert np.isclose(P[3],P[1]-P[2])
        assert np.allclose(D[:,3],D[:,1]-D[:,2],atol=1e-8)
        assert np.isclose(info["observed_cohort_mean_ratio"],1+info["observed_gain"]-info["observed_mortality"])
        t2,_=ba_panel(b,X,-1,mode,{i:i for i in range(10)},mul)
        assert np.allclose(t2[0],-P)
    print("SELF_TEST_OK",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--region",choices=REGIONS);ap.add_argument("--data",type=pathlib.Path);ap.add_argument("--out",type=pathlib.Path);a=ap.parse_args()
    if a.self_test:self_test();return
    if not (a.region and a.data and a.out):ap.error("region/data/out required")
    a.data.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    old=json.loads((ROOT/"results/growth_survival_direction_v1.json").read_text())
    pins=json.loads((ROOT/"config/stage_structured_fia_sources_sha256_v1.json").read_text())
    ext=json.loads((ROOT/"config/stage_forecast_four_census_sources_sha256_v1.json").read_text())
    pins.update({k:v["sha256"] for k,v in ext.items()});assert len(pins)==61
    urls=[(g.p.CLIMATE,a.data/"climate.zip")]+[(f"{g.p.BASE}{st}_{t}.zip",a.data/f"{st}_{t}.zip") for st in REGIONS[a.region] for t in g.s.TABLES]
    prov={}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for (_,f),v in zip(urls,ex.map(lambda u:g.p.acquire(*u),urls)):
            if v["sha256"]!=pins[f.name]:raise ValueError("SOURCE_VERSION_CHANGED "+f.name)
            prov[f.name]=v;print("VERIFIED_SOURCE",f.name,flush=True)
    (a.out/"provenance.json").write_text(json.dumps(prov,indent=2)+"\n")
    items=[g.state_data(a.data,st) for st in REGIONS[a.region]]
    original={v["state"]:v for v in old["regions"][a.region]["summary"]["state_audits"]}
    assert all(v[1]==original[v[1]["state"]] for v in items)
    d=pd.concat([v[0] for v in items],ignore_index=True)
    r={"schema":"284b.cohort_ba_mortality_offset.v1","region":a.region,"source_hashes_verified":len(prov),
       "prior_cohort_audits_reproduced":True,"state_audits":[v[1] for v in items],"new_confirmatory_endpoints":0}
    r.update(analyze(d,a.region,a.out,old))
    (a.out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RESULT_JSON",json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
