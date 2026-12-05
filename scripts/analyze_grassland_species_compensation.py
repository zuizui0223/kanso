#!/usr/bin/env python3
"""Species-level positive and negative cover contributions on explicit complete grids."""
import hashlib,json,pathlib
import numpy as np
import pandas as pd
import pyreadr
from scipy.stats import spearmanr
SRC=pathlib.Path("build/grassland_schema/all_data.RData")
OUT=pathlib.Path("build/grassland_species_compensation");OUT.mkdir(parents=True,exist_ok=True)
SHA="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
assert hashlib.sha256(SRC.read_bytes()).hexdigest()==SHA
r=json.loads(pathlib.Path("results/grassland_group_compensation_v1_20261205.json").read_text())
old=pd.read_csv("build/prior_composition/matched_measurements.csv")
SITES={"CN":["ERG","MUR","TAR","URA","XLL","XLS"],"US":["CHY","HYS","KNZ","SBK","SBL","SGS"]}
NAMES=SITES["CN"]+SITES["US"]
FIRST={s:2015 if s in SITES["CN"] else 2013 if s in ["SBK","SBL"] else 2014 for s in NAMES}
KEY=["country","site","year","block","species"]
PHASE=["early","late","late_minus_early"]
B=5000;rng=np.random.default_rng(20261209)
objs=pyreadr.read_r(str(SRC));d=objs["spe_cover0"].copy();sub=objs["species_cover_group_infor"].copy()
assert len(d)==22236 and len(sub)==86300 and not d.duplicated(KEY).any() and not sub.duplicated(KEY+["subplot"]).any()
assert d[KEY+["Control","Drought"]].notna().all().all()
assert (d[["Control","Drought"]]>=0).all().all() and np.isfinite(d[["Control","Drought"]]).all().all()
assert set(sub.dom_nondom)=={"Ordinate","Subordinate"}
for z in (d,sub):
    assert set(z.site)==set(NAMES)
    assert all(set(t.year)==set(range(FIRST[s],FIRST[s]+4)) for s,t in z.groupby("site"))
    assert all(set(z.loc[z.site==s,"country"])=={g} for g,ss in SITES.items() for s in ss)
    z["year"]=(z.year-z.site.map(FIRST)+1).astype(int)
group=sub[["site","species","dom_nondom"]].drop_duplicates()
assert not group.duplicated(["site","species"]).any()
d=d.merge(group,on=["site","species"],how="left",validate="many_to_one")
assert d.dom_nondom.notna().all()
# Compare source-processed block rows to available subplot means, never impute or replace.
avg=sub.groupby(KEY,observed=True)[["Control","Drought"]].mean().reset_index()
audit=d.merge(avg,on=KEY,how="outer",suffixes=("_block","_sub"),indicator=True,validate="one_to_one")
agg_audit={"merge":{str(k):int(v) for k,v in audit._merge.value_counts().items()}}
for arm in ["Control","Drought"]:
    err=(audit[arm+"_block"]-audit[arm+"_sub"]).dropna()
    agg_audit[arm]={"n":len(err),"n_equal_1e_8":int((abs(err)<1e-8).sum()),"max_abs":float(abs(err).max()),"mean":float(err.mean())}
agg=d.groupby(["country","site","year","block","dom_nondom"],observed=True)[["Control","Drought"]].sum().reset_index()
agg=agg.melt(id_vars=["country","site","year","block","dom_nondom"],value_vars=["Control","Drought"],var_name="trt",value_name="species_sum")
comp=agg.merge(old,on=["country","site","year","block","trt"],how="inner",validate="many_to_one")
comp["old_group"]=np.where(comp.dom_nondom=="Ordinate",comp.cover_dominant,comp.cover_subordinate)
err=(comp.species_sum-comp.old_group).dropna()
agg_audit["source_group"]={"n":len(err),"n_equal_1e_8":int((abs(err)<1e-8).sum()),"max_abs":float(abs(err).max()),"mean":float(err.mean())}
prior={z["site"]:z["blocks"] for z in r["support"]}
MET=["net","gains","losses","dominant_net","subordinate_net","dominant_gains","subordinate_gains","dominant_losses","subordinate_losses","group_gains","group_losses","n_gain_species","n_loss_species","ANPP_log_rr"]
def calc(x,dom,bio):
    m=x.mean(axis=-4);c=m[...,0,:];a=m[...,1,:]
    den=c.sum(axis=-1);assert (den>0).all()
    u=(a-c)/den[...,None]
    e=u[...,:2,:].mean(axis=-2);l=u[...,2:,:].mean(axis=-2)
    v=np.stack([e,l,l-e],axis=-2)
    gain=np.maximum(v,0);loss=np.maximum(-v,0)
    dn=v[...,dom].sum(axis=-1);sn=v[...,~dom].sum(axis=-1)
    net=v.sum(axis=-1);G=gain.sum(axis=-1);L=loss.sum(axis=-1)
    assert np.max(abs(net-G+L))<1e-10 and np.max(abs(net-dn-sn))<1e-10
    bg=bio.mean(axis=-3)
    assert (bg>0).all()
    y=np.log(bg[...,1]/bg[...,0]);ye=y[...,:2].mean(axis=-1);yl=y[...,2:].mean(axis=-1)
    Y=np.stack([ye,yl,yl-ye],axis=-1)
    z=np.stack([net,G,L,dn,sn,gain[...,dom].sum(axis=-1),gain[...,~dom].sum(axis=-1),loss[...,dom].sum(axis=-1),loss[...,~dom].sum(axis=-1),np.maximum(dn,0)+np.maximum(sn,0),np.maximum(-dn,0)+np.maximum(-sn,0),(v>0).sum(axis=-1),(v<0).sum(axis=-1),Y],axis=-1)
    return z,v
def interval(p,ds):
    ds=np.asarray(ds);x=ds[np.isfinite(ds)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(x,.025)) if len(x) else None,"hi":float(np.quantile(x,.975)) if len(x) else None,"valid_draws":int(len(x))}
def divide(a,b):
    return np.divide(a,b,out=np.full(np.broadcast_shapes(np.shape(a),np.shape(b)),np.nan),where=np.asarray(b)>0)
def pack(p,b):
    o={}
    for i,ph in enumerate(PHASE):
        z={k:interval(p[i,j],b[:,i,j]) for j,k in enumerate(MET)}
        z["offset_ratio"]=interval(divide(p[i,1],p[i,2]),divide(b[:,i,1],b[:,i,2]))
        z["group_offset_ratio"]=interval(divide(p[i,9],p[i,10]),divide(b[:,i,9],b[:,i,10]))
        z["subordinate_share_of_gains"]=interval(divide(p[i,6],p[i,1]),divide(b[:,i,6],b[:,i,1]))
        o[ph]=z
    o["offset_ratio_late_minus_early"]=interval(divide(p[1,1],p[1,2])-divide(p[0,1],p[0,2]),divide(b[:,1,1],b[:,1,2])-divide(b[:,0,1],b[:,0,2]))
    o["group_offset_ratio_late_minus_early"]=interval(divide(p[1,9],p[1,10])-divide(p[0,9],p[0,10]),divide(b[:,1,9],b[:,1,10])-divide(b[:,0,9],b[:,0,10]))
    return o
support=[];points={};draws={};halves={};records=[];site_rows=[];half_sign={}
for s in NAMES:
    t=d[d.site==s];sp=sorted(t.species.unique());dom=t[["species","dom_nondom"]].drop_duplicates().set_index("species").loc[sp].dom_nondom.to_numpy()=="Ordinate"
    ids=sorted(prior[s]);eligible=[];excluded=[]
    for b in ids:
        q=t[t.block==b]
        if len(q)!=len(sp)*4 or set(q.year)!=set(range(1,5)) or any(set(a.species)!=set(sp) for _,a in q.groupby("year")):
            excluded.append({"block":float(b),"explicit_rows":len(q),"expected_rows":len(sp)*4})
        else:eligible.append(b)
    support.append({"site":s,"species":len(sp),"dominant_species":int(dom.sum()),"prior_blocks":len(ids),"complete_blocks":len(eligible),"excluded":excluded})
    if len(eligible)<4:continue
    t=t[t.block.isin(eligible)]
    idx=pd.MultiIndex.from_product([eligible,range(1,5),sp],names=["block","year","species"])
    t=t.set_index(["block","year","species"]).reindex(idx)
    assert t[["Control","Drought"]].notna().all().all()
    x=t[["Control","Drought"]].to_numpy().reshape(len(eligible),4,len(sp),2).transpose(0,1,3,2)
    b=old[(old.site==s)&old.block.isin(eligible)].pivot(index="block",columns=["year","trt"],values="biomass").reindex(index=eligible,columns=pd.MultiIndex.from_product([range(1,5),["Control","Drought"]]))
    assert b.notna().all().all()
    y=b.to_numpy().reshape(len(eligible),4,2)
    p,v=calc(x,dom,y);i=rng.integers(len(x),size=(B,len(x)));z,_=calc(x[i],dom,y[i])
    points[s]=p;draws[s]=z
    half=[calc(x[::2],dom,y[::2]),calc(x[1::2],dom,y[1::2])]
    halves[s]=[a[0] for a in half]
    ss=[]
    for i in range(2):
        a=half[i][1];b=half[1-i][1]
        sign=[]
        for j,ph in enumerate(PHASE):
            g=a[j]>0;l=a[j]<0;k=a[j]==0
            sign.append({"phase":ph,"n_gain_class":int(g.sum()),"n_loss_class":int(l.sum()),"heldout_gain_class_sum":float(b[j,g].sum()),"heldout_loss_class_sum":float(b[j,l].sum()),"heldout_zero_class_sum":float(b[j,k].sum()),"gain_sign_agreement":float((b[j,g]>0).mean()) if g.any() else None,"loss_sign_agreement":float((b[j,l]<0).mean()) if l.any() else None})
        ss.append(sign)
    half_sign[s]=ss
    site_rows.append({"site":s,"blocks":len(eligible),"species":len(sp),"effects":pack(p,z)})
    for j,n in enumerate(sp):
        records.append({"site":s,"species":n,"group":"dominant" if dom[j] else "subordinate",**{ph:float(v[i,j]) for i,ph in enumerate(PHASE)}})
eligible=[s for s in NAMES if s in points];counts={g:sum(s in eligible for s in ss) for g,ss in SITES.items()}
valid=len(eligible)>=6 and min(counts.values())>=2
def pool(ss):
    p=np.stack([points[s] for s in ss]).mean(0);b=np.stack([draws[s] for s in ss],axis=1)
    i=rng.integers(len(ss),size=(B,len(ss)));z=b[np.arange(B)[:,None],i].mean(1)
    return {"sites":ss,"effects":pack(p,z),"site_offset_declined":int(sum(divide(points[s][1,1],points[s][1,2])<divide(points[s][0,1],points[s][0,2]) for s in ss))}
def dm(x,g):
    return np.array([v-x[g==k].mean() for v,k in zip(x,g)])
def corr(x,y,g):
    a=dm(x,g);b=dm(y,g)
    return float(np.corrcoef(a,b)[0,1]) if min(np.std(a),np.std(b))>1e-12 else None
associations={};pools={};sign_summary=[]
if valid:
    pools={g:pool([s for s in ss if s in points]) for g,ss in {**SITES,"all":NAMES}.items()}
    g=np.array(["CN" if s in SITES["CN"] else "US" for s in eligible])
    for j,ph in enumerate(PHASE):
        pairs=[]
        for i in range(2):
            x=np.array([halves[s][i][j] for s in eligible]);y=np.array([halves[s][1-i][j,13] for s in eligible])
            rel={}
            for k in range(5):
                rr=corr(x[:,k],y,g);loo=[corr(np.delete(x[:,k],h),np.delete(y,h),np.delete(g,h)) for h in range(len(g))];loo=[v for v in loo if v is not None]
                rel[MET[k]]={"r":rr,"loo_range":[min(loo),max(loo)] if loo else None}
            X=np.column_stack([np.ones(len(g)),g=="US",x[:,1],x[:,2]])
            fit={"status":"unresolved_rank"}
            if np.linalg.matrix_rank(X)==4:
                b=np.linalg.lstsq(X,y,rcond=None)[0];fit={"status":"estimated","gain_coefficient":float(b[2]),"loss_coefficient":float(b[3])}
            pairs.append({"predictor_half":i,"relationships":rel,"partial":fit})
            h=[half_sign[s][i][j] for s in eligible]
            sign_summary.append({"phase":ph,"classification_half":i,"mean_heldout_gain_sum":float(np.mean([a["heldout_gain_class_sum"] for a in h])),"mean_heldout_loss_sum":float(np.mean([a["heldout_loss_class_sum"] for a in h])),"mean_gain_sign_agreement":float(np.mean([a["gain_sign_agreement"] for a in h if a["gain_sign_agreement"] is not None])) if any(a["gain_sign_agreement"] is not None for a in h) else None})
        associations[ph]=pairs
summary={"schema":"kanso.grassland_species_compensation.v1","source_sha256":SHA,"primary_all12_status":"estimated" if len(eligible)==12 else "unresolved_complete_species_grid","secondary_status":"estimated" if valid else "unresolved_support","eligible_sites":eligible,"country_counts":counts,"complete_blocks":sum(z["complete_blocks"] for z in support if z["site"] in eligible),"support":support,"aggregation_audit":agg_audit,"sites":site_rows,"pools":pools,"heldout_sign_summary":sign_summary,"heldout_sign_by_site":half_sign,"cross_half_associations":associations,"scope":"explicit species-level cover in fixed eligible cohort; not species biomass or causal substitution","new_confirmatory_endpoints":0}
pd.DataFrame(records).to_csv(OUT/"species_responses.csv",index=False)
(OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("SPECIES_COMPENSATION_JSON",json.dumps(summary,allow_nan=False),flush=True)
