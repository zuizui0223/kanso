#!/usr/bin/env python3
"""Group cover compensation, matched to frozen ANPP cohort, plus species schema."""
import hashlib,json,pathlib,numpy as np,pandas as pd,pyreadr
from scipy.stats import spearmanr
SRC=pathlib.Path("build/grassland_schema/all_data.RData")
OUT=pathlib.Path("build/grassland_compensation");OUT.mkdir(parents=True,exist_ok=True)
OLD=pathlib.Path("build/prior_composition/matched_measurements.csv")
SHA="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
assert hashlib.sha256(SRC.read_bytes()).hexdigest()==SHA
SITES={"CN":["ERG","MUR","TAR","URA","XLL","XLS"],"US":["CHY","HYS","KNZ","SBK","SBL","SGS"]}
NAMES=SITES["CN"]+SITES["US"];countries=np.array(["CN"]*6+["US"]*6);B=5000
rng=np.random.default_rng(20261208)
old=pd.read_csv(OLD)
keys=["country","site","block","year","trt"]
vs=["biomass","comcover","rich","cover_dominant","cover_subordinate","rich_dominant","rich_subordinate"]
assert not old.duplicated(keys).any()
ref=json.loads(pathlib.Path("results/grassland_biomass_composition_v1_20261205.json").read_text())
A={};blockids={};support=[]
for s in NAMES:
    d=old[old.site==s];w=d.pivot(index="block",columns=["year","trt"],values=vs).reindex(columns=pd.MultiIndex.from_product([vs,range(1,5),["Control","Drought"]]))
    f=w.dropna();ids=f.index.to_numpy(float);n=len(f)
    assert n>=4
    expected=next(z for z in ref["composition_panel"]["support"] if z["site"]==s)
    assert n==expected["complete"] and set(w.index.difference(ids))==set(expected["excluded"])
    blockids[s]=ids;A[s]=f.to_numpy(float).reshape(n,len(vs),4,2).transpose(0,2,3,1)
    support.append({"site":s,"blocks":ids.tolist()})
assert sum(map(len,A.values()))==87
# n blocks x 4 years x 2 treatments x 7 endpoints
metrics=["dominant","subordinate","net","gains","losses","ANPP_log_rr","opposite_dom_loss_sub_gain","opposite_sub_loss_dom_gain"]
phases=["early","late","late_minus_early"]
def calc(x):
    m=x.mean(axis=-4);c=m[...,0,:];d=m[...,1,:]
    denom=c[...,3:5].sum(axis=-1)
    assert (denom>0).all() and (c[...,0]>0).all() and (d[...,0]>0).all()
    r=(d[...,3:5]-c[...,3:5])/denom[...,None]
    y=np.log(d[...,0]/c[...,0])
    raw=np.concatenate([r,y[...,None]],axis=-1)
    e=raw[...,:2,:].mean(axis=-2);l=raw[...,2:,:].mean(axis=-2);q=np.stack([e,l,l-e],axis=-2)
    rr=q[...,:2];g=np.maximum(rr,0).sum(axis=-1);loss=np.maximum(-rr,0).sum(axis=-1)
    net=rr.sum(axis=-1);assert np.max(abs(g-loss-net))<1e-10
    return np.concatenate([rr,net[...,None],g[...,None],loss[...,None],q[...,2:3],((rr[...,0]<0)&(rr[...,1]>0))[...,None],((rr[...,1]<0)&(rr[...,0]>0))[...,None]],axis=-1)
def stat(p,d):
    out={}
    for i,ph in enumerate(phases):
        out[ph]={k:dict(estimate=float(p[i,j]),lo=float(np.quantile(d[:,i,j],.025)),hi=float(np.quantile(d[:,i,j],.975))) for j,k in enumerate(metrics)}
        rat=d[:,i,3]/np.where(d[:,i,4]>0,d[:,i,4],np.nan)
        finite=np.isfinite(rat)
        out[ph]["offset_G_over_L"]={"estimate":float(p[i,3]/p[i,4]) if p[i,4]>0 else None,"lo":float(np.quantile(rat[finite],.025)) if finite.any() else None,"hi":float(np.quantile(rat[finite],.975)) if finite.any() else None,"valid_draws":int(finite.sum())}
    return out
pt={};dr={};halves={};sites=[]
for s in NAMES:
    x=A[s];p=calc(x);b=calc(x[rng.integers(len(x),size=(B,len(x)))])
    pt[s]=p;dr[s]=b;halves[s]=[calc(x[::2]),calc(x[1::2])]
    oldp=next(z for z in ref["composition_panel"]["sites"] if z["site"]==s)["effects"]
    for i,ph in enumerate(phases):
        assert abs(p[i,0]-oldp["cover_dominant"][ph]["estimate"])<1e-9
        assert abs(p[i,1]-oldp["cover_subordinate"][ph]["estimate"])<1e-9
        assert abs(p[i,5]-oldp["ANPP_log_rr"][ph]["estimate"])<1e-9
    sites.append({"site":s,"blocks":len(x),"effects":stat(p,b)})
def pool(ss):
    p=np.stack([pt[s] for s in ss]).mean(0);b=np.stack([dr[s] for s in ss],axis=1)
    i=rng.integers(len(ss),size=(B,len(ss)));d=b[np.arange(B)[:,None],i].mean(1)
    return {"sites":len(ss),"effects":stat(p,d),"opposite_counts":{ph:{"dominant_loss_subordinate_gain":int(sum(pt[s][j,6] for s in ss)),"subordinate_loss_dominant_gain":int(sum(pt[s][j,7] for s in ss)),"both_loss":int(sum((pt[s][j,0]<0)&(pt[s][j,1]<0) for s in ss))} for j,ph in enumerate(phases)}}
pools={g:pool(ss) for g,ss in {**SITES,"all":NAMES}.items()}
def dm(x,g):
    return np.array([v-x[g==k].mean() for v,k in zip(x,g)])
def corr(x,y,g):
    x=dm(x,g);y=dm(y,g)
    if np.std(x)<1e-12 or np.std(y)<1e-12:return None
    return float(np.corrcoef(x,y)[0,1])
def rel(x,y):
    r=corr(x,y,countries)
    loo=[corr(np.delete(x,i),np.delete(y,i),np.delete(countries,i)) for i in range(len(x))]
    loo=[v for v in loo if v is not None]
    return {"within_country_r":r,"loo_range":[min(loo),max(loo)] if loo else None}
assoc={}
for ph,pi in zip(phases,range(3)):
    pairs=[]
    for i in range(2):
        x=np.array([halves[s][i][pi] for s in NAMES]);y=np.array([halves[s][1-i][pi,5] for s in NAMES])
        X=np.column_stack([np.ones(len(x)),countries=="US",x[:,3],x[:,4]])
        model={"status":"unresolved_rank"}
        if np.linalg.matrix_rank(X)==4:
            coef=np.linalg.lstsq(X,y,rcond=None)[0]
            model={"status":"estimated","gain_coefficient":float(coef[2]),"loss_coefficient":float(coef[3])}
        pairs.append({"early_late_phase":ph,"predictor_half":i,"relationships":{k:rel(x[:,j],y) for j,k in enumerate(metrics[:5])},"gain_loss_partial":model})
    assoc[ph]=pairs
# Source structure only; do not compute species-level outcomes yet.
objs=pyreadr.read_r(str(SRC));pre={}
for key in ["spe_cover0","species_cover_group_infor","spe_cover","species_rank"]:
    if key not in objs:
        pre[key]={"status":"absent"};continue
    d=objs[key];q={"rows":len(d),"columns":{str(c):{"dtype":str(d[c].dtype),"nonmissing":int(d[c].notna().sum()),"unique":int(d[c].nunique(dropna=True))} for c in d.columns}}
    if "site" in d:
        q["site_year_structure"]={str(s):{"years":sorted(str(v) for v in t.year.unique()) if "year" in t else [],"blocks":sorted(str(v) for v in t.block.unique()) if "block" in t else [],"species_count":int(t.species.nunique()) if "species" in t else None,"rows":len(t)} for s,t in d.groupby("site",observed=True)}
    k=[v for v in ["site","year","block","subplot","species"] if v in d.columns]
    if "species" in k:q["duplicate_design_keys"]=int(d.duplicated(k).sum())
    if "dom_nondom" in d:q["native_group_labels"]=sorted(str(x) for x in d.dom_nondom.dropna().unique())
    pre[key]=q
code=(SRC.parent/"all.R").read_text(encoding="utf-8",errors="replace")
lines=[{"line":i,"text":line.strip()} for i,line in enumerate(code.splitlines(),1) if any(k in line for k in ["spe_cover0","species_cover_group_infor","spe_cover <-","spe_cover_US","year -","year-","2013","2014","2015","2016","2017","2018"])]
summary={"schema":"kanso.grassland_group_compensation.v1","source_sha256":SHA,"blocks":87,"support":support,"sites":sites,"pools":pools,"cross_half_associations":assoc,"species_schema":pre,"source_design_lines":lines[:160],"scope":"relative cover contrast, no species biomass, no causal replacement or post-drought recovery","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("GROUP_COMPENSATION_JSON",json.dumps(summary,allow_nan=False),flush=True)
