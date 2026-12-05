#!/usr/bin/env python3
"""Sustained drought: matched treatment-control trajectories, independent block forecasts."""
import hashlib,json,pathlib,numpy as np,pandas as pd,pyreadr
from scipy.stats import spearmanr
src=pathlib.Path("build/grassland_schema/all_data.RData");out=pathlib.Path("build/grassland_trajectory");out.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(src.read_bytes()).hexdigest()=="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
d=pyreadr.read_r(str(src))["com_biomass"].copy()
assert len(d)==764 and set(d.columns)=={"site","year","block","trt","biomass","country"}
d["year"]=d.year.map({"1st":1,"2nd":2,"3rd":3,"4th":4})
assert d.year.notna().all() and not d.duplicated(["site","year","block","trt"]).any()
assert set(d.trt)=={"Control","Drought"} and np.isfinite(d.biomass).all() and (d.biomass>=0).all()
sites={"CN":["ERG","MUR","TAR","URA","XLL","XLS"],"US":["CHY","HYS","KNZ","SBK","SBL","SGS"]}
assert set(d.site)==set(sites["CN"]+sites["US"])
rng=np.random.default_rng(20261205);B=5000
def stat(a):
    # array: paired blocks x year x [control,drought]
    m=a.mean(axis=-3)
    rr=np.log(m[...,1]/m[...,0])
    early=rr[...,:2].mean(axis=-1);late=rr[...,2:].mean(axis=-1)
    return np.stack([early,late,late-early],axis=-1)
def desc(a):
    return {"mean":float(np.mean(a)),"lo":float(np.quantile(a,.025)),"hi":float(np.quantile(a,.975))}
rows=[];boot={};annual=[];half={};support=[]
for country,ss in sites.items():
    for s in ss:
        z=d[d.site==s];assert set(z.country)=={country}
        w=z.pivot(index="block",columns=["year","trt"],values="biomass").reindex(columns=pd.MultiIndex.from_product([range(1,5),["Control","Drought"]],names=["year","trt"]))
        full=w.dropna();assert len(full)>=4
        a=full.to_numpy(float).reshape(-1,4,2)
        assert (a.mean(0)>0).all()
        st=stat(a);idx=rng.integers(0,len(a),(B,len(a)))
        draws=stat(a[idx]);assert np.isfinite(draws).all()
        boot[s]=draws
        support.append({"site":s,"country":country,"observed_blocks":len(w),"complete_blocks":len(full),"excluded_blocks":list(map(float,w.index.difference(full.index)))})
        row={"country":country,"site":s,"n_blocks":len(full),"early":float(st[0]),"late":float(st[1]),"amplification":float(st[2]),"early_pct":100*np.expm1(st[0]),"late_pct":100*np.expm1(st[1]),"amplification_pct_ratio":100*np.expm1(st[2])}
        for j,n in enumerate(["early","late","amplification"]):
            row[n+"_lo"]=float(np.quantile(draws[:,j],.025));row[n+"_hi"]=float(np.quantile(draws[:,j],.975))
        available=[]
        for y in range(1,5):
            p=w[y].dropna();m=p.mean()
            assert (m>0).all()
            available.append(float(np.log(m.Drought/m.Control)))
            c,t=a[:,y-1,:].mean(0)
            annual.append({"country":country,"site":s,"year":y,"blocks":len(full),"control":c,"drought":t,"log_rr":np.log(t/c),"available_pairs":len(p),"available_log_rr":available[-1]})
        row["available_amplification"]=float(np.mean(available[2:])-np.mean(available[:2]))
        if (a>0).all():
            q=np.log(a[...,1]/a[...,0]).mean(0);row["mean_log_pair_amplification"]=float(q[2:].mean()-q[:2].mean())
        else:row["mean_log_pair_amplification"]=None
        half[s]=[stat(a[::2]),stat(a[1::2])]
        rows.append(row)
r=pd.DataFrame(rows);ann=pd.DataFrame(annual)
def pool(names):
    q=r.set_index("site").loc[names];point=q[["early","late","amplification"]].mean().to_numpy()
    arr=np.stack([boot[s] for s in names],axis=1)
    ix=rng.integers(0,len(names),(B,len(names)))
    draws=arr[np.arange(B)[:,None],ix].mean(1)
    return {"n_sites":len(names),"point":dict(zip(["early","late","amplification"],map(float,point))),"ci":{n:[float(np.quantile(draws[:,j],.025)),float(np.quantile(draws[:,j],.975))] for j,n in enumerate(["early","late","amplification"])},"n_amplification_negative":int((q.amplification<0).sum()),"leave_one_out_amplification":{s:float(q.drop(index=s).amplification.mean()) for s in names}}
pools={c:pool(ss) for c,ss in sites.items()};pools["all"]=pool(sites["CN"]+sites["US"])
# Continental difference using within-continent site resampling, preserving six per region.
def pool_draw(names):
    a=np.stack([boot[s] for s in names],axis=1);ix=rng.integers(0,len(names),(B,len(names)))
    return a[np.arange(B)[:,None],ix].mean(1)
dif=pool_draw(sites["CN"])-pool_draw(sites["US"])
contrast={n:{"point":pools["CN"]["point"][n]-pools["US"]["point"][n],"lo":float(np.quantile(dif[:,j],.025)),"hi":float(np.quantile(dif[:,j],.975))} for j,n in enumerate(["early","late","amplification"])}
def corr(x,y):
    return {"pearson":float(np.corrcoef(x,y)[0,1]),"spearman":float(spearmanr(x,y).statistic)}
def dem(x,c):
    return np.array([v-x[c==k].mean() for v,k in zip(x,c)])
ind=[]
for i in range(2):
    x=np.array([half[s][i][0] for s in r.site]);c=r.country.to_numpy()
    late=np.array([half[s][1-i][1] for s in r.site]);delta=np.array([half[s][1-i][2] for s in r.site])
    preds=[];base=[]
    for j in range(len(x)):
        tr=np.arange(len(x))!=j;g=(c=="US").astype(float)
        X=np.column_stack([np.ones(len(x)),g,x]);assert np.linalg.matrix_rank(X[tr])==3
        preds.append(float(X[j]@np.linalg.lstsq(X[tr],late[tr],rcond=None)[0]));base.append(float(late[tr&(c==c[j])].mean()))
    e=np.mean((late-preds)**2);e0=np.mean((late-base)**2)
    ind.append({"early_half":i,"late_half":1-i,"early_vs_amplification":corr(x,delta),"within_country_early_vs_amplification":corr(dem(x,c),dem(delta,c)),"early_vs_late":corr(x,late),"within_country_early_vs_late":corr(dem(x,c),dem(late,c)),"late_prediction_mse":float(e),"country_mean_mse":float(e0),"relative_mse_gain":float(1-e/e0)})
r.to_csv(out/"site_trajectories.csv",index=False);ann.to_csv(out/"annual_trajectories.csv",index=False)
summary={"schema":"kanso.grassland_drought_trajectory.v1","source_rows":len(d),"complete_blocks":int(r.n_blocks.sum()),"sites":r.to_dict("records"),"support":support,"pools":pools,"CN_minus_US":contrast,"independent_halves":ind,"scope":"four sustained drought years; not rewetting; exploratory site-level contrasts on published study","new_confirmatory_endpoints":0}
(out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("TRAJECTORY_JSON",json.dumps(summary,allow_nan=False))
