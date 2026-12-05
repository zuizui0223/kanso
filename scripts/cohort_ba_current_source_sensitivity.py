#!/usr/bin/env python3
"""Separate updated-source sensitivity; original pinned rerun remains failed."""
from __future__ import annotations
import argparse, datetime, hashlib, json, pathlib, zipfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import cohort_ba_mortality_offset as m
import growth_survival_direction as g
from cohort_ba_mortality_offset import ROOT, REGIONS, WEIGHTS, OUTCOMES, ba_panel, summarize, stat

def capture_source(url,path,old_hash):
    result=g.p.acquire(url,path)
    result["old_sha256"]=old_hash
    result["same_as_historic_sha256"]=result["sha256"]==old_hash
    result["captured_utc"]=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with zipfile.ZipFile(path) as z:
        entries=[i for i in z.infolist() if not i.is_dir()]
        if not entries:raise ValueError("empty archive "+path.name)
        if z.testzip() is not None:raise ValueError("CRC failure "+path.name)
        result["entries"]=[{"name":i.filename,"crc32":f"{i.CRC:08x}","bytes":i.file_size,"zip_timestamp":list(i.date_time)} for i in entries]
    return result

def analyze(d,region,out,old):
    expected=old["regions"][region]["summary"]
    old_baseline={"stems":expected["baseline_stems"],"plots":expected["baseline_plots"]}
    assert d.groupby("block").arm_eval.nunique().max()==1
    assert not set(d.loc[d.arm_eval==0,"key"])&set(d.loc[d.arm_eval==1,"key"])
    archived=json.loads((ROOT/"config/cohort_ba_original_growth_orientations_v1.json").read_text())["orientations"][region]
    prior=set(expected["paired_species_codes"])
    blocks={b:i for i,b in enumerate(sorted(d.loc[d.arm_eval==1,"block"].unique()))}
    mult=np.random.default_rng(284602).exponential(size=(1000,len(blocks)))
    checked={};changes=[];failure=[];panels={m:{} for m in WEIGHTS};records=[]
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
                checked[key]=sign
                if sign!=archived[key]:changes.append({"key":key,"archived_sign":archived[key],"current_training_sign":sign})
                sign=archived[key]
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
    res={"baseline_stems":len(d),"baseline_plots":int(d.key.nunique()),"historic_baseline":old_baseline,
         "historical_orientation_count":len(archived),"historical_orientation_supported":len(checked),
         "historical_orientation_changed_in_training":changes,
         "historical_orientation_lost_support":sorted(set(archived)-set(checked)),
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


def main():
    ap=argparse.ArgumentParser();ap.add_argument("--region",choices=REGIONS,required=True);ap.add_argument("--data",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args()
    a.data.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    old=json.loads((ROOT/"results/growth_survival_direction_v1.json").read_text())
    pins=json.loads((ROOT/"config/stage_structured_fia_sources_sha256_v1.json").read_text())
    ext=json.loads((ROOT/"config/stage_forecast_four_census_sources_sha256_v1.json").read_text())
    pins.update({k:v["sha256"] for k,v in ext.items()});assert len(pins)==61
    urls=[(g.p.CLIMATE,a.data/"climate.zip")]+[(f"{g.p.BASE}{st}_{t}.zip",a.data/f"{st}_{t}.zip") for st in REGIONS[a.region] for t in g.s.TABLES]
    prov={}
    with ThreadPoolExecutor(max_workers=4) as ex:
        args=[(u,f,pins[f.name]) for u,f in urls]
        for (_,f),v in zip(urls,ex.map(lambda z:capture_source(*z),args)):
            prov[f.name]=v
            print("CAPTURED_SOURCE",f.name,v["sha256"],"same" if v["same_as_historic_sha256"] else "changed",flush=True)
    (a.out/"provenance.json").write_text(json.dumps(prov,indent=2)+"\n")
    assert prov["climate.zip"]["same_as_historic_sha256"],"unexpected climate source version"
    # Before opening individual outcomes, seal all actual source byte identities.
    assert len(prov)==13
    for _,f in urls:
        assert hashlib.sha256(f.read_bytes()).hexdigest()==prov[f.name]["sha256"]
    items=[g.state_data(a.data,st) for st in REGIONS[a.region]]
    old_aud={v["state"]:v for v in old["regions"][a.region]["summary"]["state_audits"]}
    audits=[v[1] for v in items]
    diff={q["state"]:{k:{"historic":old_aud[q["state"]].get(k),"current":v}
              for k,v in q.items() if k!="state" and v!=old_aud[q["state"]].get(k)} for q in audits}
    d=pd.concat([v[0] for v in items],ignore_index=True)
    if not len(d):raise ValueError("no qualified current cohort")
    # Preserve minimal analytic cohort for next run: no raw plot ID or raw coordinates.
    d["key"]=d.key.map(lambda x:hashlib.sha256(("284b-cohort-v1|"+str(x)).encode()).hexdigest())
    path=a.out/"analysis_cohort.csv.gz"
    d.to_csv(path,index=False,compression={"method":"gzip","compresslevel":6,"mtime":0},float_format="%.17g")
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    re=pd.read_csv(path,dtype={"key":str,"sp":str,"state":str,"stage":str,"block":str},float_precision="round_trip")
    assert len(re)==len(d) and re.key.nunique()==d.key.nunique() and re.key.equals(d.key)
    for k in ("DIA","mat","map","survival","survivor_ba_ratio","joint_live_ba_ratio"):
        assert np.allclose(re[k],d[k],rtol=1e-12,atol=1e-12,equal_nan=True)
    r={"schema":"284b.cohort_ba_current_source_sensitivity.v1","region":a.region,
       "source_snapshot_mode":"current_source_not_historical_reproduction","source_archives_captured":len(prov),
       "changed_archive_names":[k for k,v in prov.items() if not v["same_as_historic_sha256"]],
       "cohort_sha256":digest,"state_audits":audits,"state_audit_changes":diff,
       "new_confirmatory_endpoints":0}
    r.update(analyze(re,a.region,a.out,old))
    (a.out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RESULT_JSON",json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
