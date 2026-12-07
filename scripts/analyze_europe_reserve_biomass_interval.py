#!/usr/bin/env python3
"""Within-plot interval differences, Swiss permanent forest reserves."""
import hashlib,json,pathlib
import numpy as np,pandas as pd,pyreadr
SRC=pathlib.Path("build/europe_source");O=pathlib.Path("build/europe_reserve_interval");O.mkdir(parents=True,exist_ok=True)
receipt=json.loads(pathlib.Path("results/europe_reserve_biomass_schema_20261207.json").read_text())
for k in ["dat_biomass.RDS","dat_biomass_change.RDS","Long_term_biomass_script.Rmd"]:
    assert hashlib.sha256((SRC/k).read_bytes()).hexdigest()==receipt[k]["sha256"]
s=pyreadr.read_r(str(SRC/"dat_biomass.RDS"))[None];d=pyreadr.read_r(str(SRC/"dat_biomass_change.RDS"))[None]
assert len(s)==695 and s.fg_tf.nunique()==224 and s.reserve.nunique()==37
assert len(d)==471 and d.fg_tf.nunique()==199 and d.reserve.nunique()==31
assert not s.duplicated(["fg_tf","aj"]).any() and not d.duplicated(["fg_tf","aj"]).any()
assert s.groupby("fg_tf")[["reserve","area_ha"]].nunique().eq(1).all().all()
d["start"]=d.aj-d.diff_aj
assert (d.diff_aj>0).all()
lookup=s.set_index(["fg_tf","aj"])
records=[];fail=[];err=0.;nerr=0
for r in d.to_dict("records"):
    k1=(r["fg_tf"],r["start"]);k2=(r["fg_tf"],r["aj"])
    if k1 not in lookup.index or k2 not in lookup.index:
        fail.append({"plot":r["fg_tf"],"end":int(r["aj"]),"reason":"unmatched_census"});continue
    a=lookup.loc[k1];b=lookup.loc[k2]
    assert a.reserve==b.reserve==r["reserve"] and abs(a.area_ha-b.area_ha)<1e-9 and abs(b.area_ha-r["area_ha"])<1e-9
    dr=float(b.bio_living_ha-a.bio_living_ha);rate=dr/r["diff_aj"]
    e=max(abs(dr-r["diff_bio_living"]),abs(rate-r["diff_bio_living_aj"]),abs(b.bio_living_ha-r["bio_living_ha"]))
    err=max(err,e)
    if e>1e-6:fail.append({"plot":r["fg_tf"],"end":int(r["aj"]),"reason":"stock_arithmetic_mismatch","max_error":e});continue
    nerr+=1
    records.append({**r,"stock_start":float(a.bio_living_ha),"stock_end":float(b.bio_living_ha),"rate":float(rate),"midyear":float((r["start"]+r["aj"])/2),"tscm_start":float(a.tscm)})
g=pd.DataFrame(records);assert len(g)>0
g["prev_n_num"]=pd.to_numeric(g.prev_n_ha,errors="coerce")
P=[]
for key,t in g.groupby("fg_tf"):
    x=t.sort_values("aj").to_dict("records")
    for a,b in zip(x[:-1],x[1:]):
        if a["aj"]!=b["start"]:continue
        vals={"reserve":b["reserve"],"plot":key,"t0":int(a["start"]),"t1":int(a["aj"]),"t2":int(b["aj"]),"rate_early":a["rate"],"rate_late":b["rate"],"delta_rate":b["rate"]-a["rate"],"delta_precip100":(b["prcp_tot_y"]-a["prcp_tot_y"])/100,"delta_dds100":(b["dds_tot_y"]-a["dds_tot_y"])/100,"delta_mid10":(b["midyear"]-a["midyear"])/10,"delta_duration10":(b["diff_aj"]-a["diff_aj"])/10,"first_mid10":(a["midyear"]-1980)/10,"delta_BA":(b["prev_Ba_ha"]-a["prev_Ba_ha"])/10,"delta_log_density":float(np.log(b["prev_n_num"]/a["prev_n_num"])) if min(b["prev_n_num"],a["prev_n_num"])>0 and np.isfinite([b["prev_n_num"],a["prev_n_num"]]).all() else np.nan}
        P.append(vals)
p=pd.DataFrame(P);p.to_csv(O/"adjacent_inventory_pairs.csv",index=False)
g.to_csv(O/"verified_inventory_intervals.csv",index=False)
rng=np.random.default_rng(202612072);B=2000
def sup(x):return {"pairs":len(x),"plots":int(x["plot"].nunique()),"reserves":int(x.reserve.nunique())}
def wt(x):
    n=x[["reserve","plot"]].drop_duplicates().groupby("reserve").size()
    return (1/x.groupby(["reserve","plot"])["plot"].transform("size")/x.reserve.map(n)).to_numpy(float)
def boot(x):
    regs=sorted(x.reserve.unique());w=wt(x);idx=np.searchsorted(regs,x.reserve.to_numpy())
    I=rng.integers(len(regs),size=(B,len(regs)))
    a=np.vstack([np.ones(len(regs)),np.stack([np.bincount(i,minlength=len(regs)) for i in I])])
    return a[:,idx]*w
def iv(v,b):
    b=np.asarray(b);q=b[np.isfinite(b)]
    return dict(estimate=float(v) if np.isfinite(v) else None,lo=float(np.quantile(q,.025)) if len(q) else None,hi=float(np.quantile(q,.975)) if len(q) else None,valid_draws=len(q))
def describe(x):
    if not len(x):return {"support":sup(x)}
    W=boot(x);cols=["rate_early","rate_late","delta_rate","delta_precip100","delta_dds100"];z=W@x[cols].to_numpy()/W.sum(1)[:,None]
    return {"support":sup(x),"means":{k:iv(z[0,j],z[1:,j]) for j,k in enumerate(cols)}}
def fit(x,cols,fe):
    x=x.copy().reset_index(drop=True);support=sup(x)
    if support["plots"]<50 or support["reserves"]<15:return {"status":"unresolved_support","support":support}
    w=wt(x);W=boot(x);Y=x.delta_rate.to_numpy(copy=True);X=x[cols].to_numpy(copy=True)
    if fe:
        # Within-reserve weighted means invariant to reserve multiplicity.
        for reg,t in x.groupby("reserve"):
            i=t.index.to_numpy();Y[i]-=np.average(Y[i],weights=w[i]);X[i]-=np.average(X[i],axis=0,weights=w[i])
    else:X=np.column_stack([np.ones(len(x)),X])
    target=0 if fe else 1
    def f(W,idx=None):
        if idx is None:idx=np.arange(len(x))
        z=np.sqrt(W[idx]);a=X[idx]*z[:,None];b=Y[idx]*z
        if np.linalg.matrix_rank(a)<a.shape[1]:return np.full(a.shape[1],np.nan)
        return np.linalg.lstsq(a,b,rcond=None)[0]
    b=np.array([f(v) for v in W])
    if not np.isfinite(b[0]).all() or np.isfinite(b[1:]).all(1).sum()<.95*B:return {"status":"unresolved_rank","support":support}
    names=cols if fe else ["intercept"]+cols
    loo={r:float(f(w,np.flatnonzero(x.reserve.ne(r)))[target]) for r in sorted(x.reserve.unique())}
    loo={k:v for k,v in loo.items() if np.isfinite(v)}
    return {"status":"estimated","support":support,"reserve_FE":fe,"effects":{k:iv(b[0,j],b[1:,j]) for j,k in enumerate(names)},"leave_one_reserve_out_precip_range":[min(loo.values()),max(loo.values())] if loo else None,"leave_one_reserve_out":loo}
main=["delta_precip100","delta_dds100","delta_mid10","delta_duration10"]
assert p[["delta_rate"]+main].notna().all().all()
sub=p.dropna(subset=["delta_BA","delta_log_density"])
out={"schema":"kanso.europe_reserve_biomass_interval.v1","source": "10.16904/envidat.475","stock_rows":len(s),"interval_rows":len(d),"verified_intervals":len(g),"arithmetic_max_error":err,"failed_intervals":fail,"support":sup(p),"groups":{k:describe(x) for k,x in [("all",p),("precip_increase",p[p.delta_precip100>0]),("precip_decrease",p[p.delta_precip100<0]),("precip_equal",p[p.delta_precip100==0])]},"models":{"simple":fit(p,["delta_precip100"],True),"main":fit(p,main,True),"without_reserve_FE":fit(p,main,False),"period":fit(p,main+["first_mid10"],True),"structure_common":fit(sub,main,True),"structure_adjusted":fit(sub,main+["delta_BA","delta_log_density"],True)},"scope":"Swiss reserve total live biomass dry mass (above+belowground), not carbon or annual drought exposure; inventory interval means; no causal or global claim","new_confirmatory_endpoints":0}
(O/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("EUROPE_INTERVAL_JSON",json.dumps(out,allow_nan=False),flush=True)
