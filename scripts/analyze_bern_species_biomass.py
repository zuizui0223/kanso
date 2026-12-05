#!/usr/bin/env python3
"""Measured species dry-mass recovery after drought, no fabricated community totals."""
import hashlib,json,pathlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SRC=pathlib.Path("build/bern_source")
OUT=pathlib.Path("build/bern_recovery");OUT.mkdir(parents=True,exist_ok=True)
MAIN="Final_data_Home_23_24_JGCBC.csv"
for name,sha in [(MAIN,"471f3ffb51da4fa49f040b8a6f4240b7d5dc61909b92fde1664a37820aec1bdb"),("Baseline.csv","2bee5c61800c49a3615cb50537566ec30d129061a0c2e89f51aaf86e76492056")]:
    assert hashlib.sha256((SRC/name).read_bytes()).hexdigest()==sha
d=pd.read_csv(SRC/MAIN);b=pd.read_csv(SRC/"Baseline.csv")
P=sorted(d.Plot.unique());S=sorted(d.Species.unique());T=sorted(d.Temp_Treatment.unique())
YE=[23,24];SE=["Early","Peak","End"]
ARM=["Control","Drought"]
NATIVE=["Bromus erectus","Centaurea jacea","Holcus lanatus","Lotus corniculatus","Salvia pratensis","Taraxacum officinale","Trifolium pratense"]
SLOW=["Bromus erectus","Centaurea jacea","Lotus corniculatus","Salvia pratensis"]
FAST=["Holcus lanatus","Taraxacum officinale","Trifolium pratense"]
PAIR=[("Bromus erectus","Holcus lanatus"),("Centaurea jacea","Taraxacum officinale"),("Lotus corniculatus","Trifolium pratense")]
B=5000;rng=np.random.default_rng(20261205)
assert len(d)==2160 and len(b)==360 and len(P)==40 and len(S)==9 and len(T)==4
assert not d.duplicated(["Plot","Species","Year","Season"]).any()
assert set(d.Year)==set(YE) and set(d.Season)==set(SE)
assert d.Dry_W_net.notna().sum()==2040 and b.Dry_W_net.notna().sum()==324
assert (d.Dry_W_net.dropna()>=0).all() and (b.Dry_W_net.dropna()>=0).all()
assert np.isfinite(d.Dry_W_net.dropna()).all() and np.isfinite(b.Dry_W_net.dropna()).all()
assert set(S)==set(NATIVE+["Prunella vulgaris","Solidago canadensis"])
post=d[d.Season.isin(["Peak","End"])]
design=post[["Plot","Temp_Treatment","Drought_Treatment","Column"]].drop_duplicates()
assert len(design)==40 and not design.Plot.duplicated().any()
design=design.set_index("Plot").loc[P]
assert set(design.Drought_Treatment)==set(ARM)
cells={(t,a):np.flatnonzero((design.Temp_Treatment==t)&(design.Drought_Treatment==a)) for t in T for a in ARM}
assert all(len(i)==5 for i in cells.values())
# The source forced plotting labels are not used, including early observations.
meta=d[["Species","Origin","Kind_of_growth","Family"]].drop_duplicates()
assert len(meta)==9
idx=pd.MultiIndex.from_product([P,YE,SE,S],names=["Plot","Year","Season","Species"])
q=d.set_index(["Plot","Year","Season","Species"]).reindex(idx)
assert q.ID_Plants.notna().all()
A=q.Dry_W_net.to_numpy(float).reshape(40,2,3,9)
base=b.set_index(["Plot","Species"]).reindex(pd.MultiIndex.from_product([P,S],names=["Plot","Species"])).Dry_W_net.to_numpy(float).reshape(40,9)
def iv(p,a):
    a=np.asarray(a,float);z=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(z,.025)) if len(z) else None,"hi":float(np.quantile(z,.975)) if len(z) else None,"valid_draws":int(len(z))}
def weighted_means(x,w):
    ok=np.isfinite(x);filled=np.where(ok,x,0)
    n=np.einsum("rp,p...->r...",w,ok.astype(float));a=np.einsum("rp,p...->r...",w,filled)
    return np.divide(a,n,out=np.full_like(a,np.nan),where=n>0)
def treatment_means(x,w):
    arr=[]
    for t in T:
        arr.append(np.stack([weighted_means(x[cells[t,a]],w[:,cells[t,a]]) for a in ARM],axis=1))
    return np.stack(arr,axis=1)
def ratios(means):
    c=means[:,:,0];a=means[:,:,1]
    return np.divide(a,c,out=np.full_like(a,np.nan),where=c>0)-1
def create_weights(keep=None,mode="plot"):
    if keep is None:keep=np.ones(40,bool)
    w=np.zeros((B+1,40));w[0,keep]=1
    if mode=="plot":
        for key,ids in cells.items():
            ids=ids[keep[ids]]
            assert len(ids)>=3
            for j in range(1,B+1):w[j,ids]=np.bincount(rng.integers(len(ids),size=len(ids)),minlength=len(ids))
    else:
        col=design.Column.to_numpy();u=np.unique(col);w[1:]=rng.exponential(size=(B,len(u)))[:,np.searchsorted(u,col)]*keep
    return w
def select_weights(h):
    w=np.zeros((1,40))
    for ids in cells.values():w[0,ids[h::2]]=1
    return w
def species_effects(w,sp,years=[0,1],seasons=[1,2]):
    k=[S.index(s) for s in sp];x=A[:,years][:,:,seasons][:,:,:,k]
    # means dims draw,temp,arm,year,season,species
    m=treatment_means(x,w);r=ratios(m)
    return r.mean(axis=(1,2)),r,m
def index(v):
    g=np.maximum(v,0).mean(axis=-1);l=np.maximum(-v,0).mean(axis=-1)
    net=v.mean(axis=-1);mag=np.abs(v).mean(axis=-1)
    assert np.allclose(net,g-l,equal_nan=True) and np.allclose(mag,g+l,equal_nan=True)
    return np.stack([net,mag,g,l,np.minimum(g,l)/np.where(np.maximum(g,l)>0,np.maximum(g,l),np.nan)],axis=-1)
def support(sp,years=[0,1],seasons=[1,2],keep=None,min_n=3):
    if keep is None:keep=np.ones(40,bool)
    k=[S.index(s) for s in sp];x=A[:,years][:,:,seasons][:,:,:,k]
    rows=[]
    for (t,a),ids in cells.items():
        ids=ids[keep[ids]];v=np.isfinite(x[ids]).sum(axis=0)
        for j,y in enumerate(years):
            for h,p in enumerate(seasons):
                for n,s in enumerate(sp):
                    rows.append({"temp":t,"arm":a,"year":YE[y],"season":SE[p],"species":s,"n":int(v[j,h,n]),"planned":len(ids)})
    return rows,all(r["n"]>=min_n for r in rows)
def evaluate(sp,years=[0,1],seasons=[1,2],keep=None,mode="plot"):
    sup,ok=support(sp,years,seasons,keep)
    if not ok:return {"status":"unresolved_support","support":sup}
    w=create_weights(keep,mode);v,r,m=species_effects(w,sp,years,seasons)
    if not np.isfinite(v[0]).all():return {"status":"unresolved_control_mean","support":sup}
    valid=np.isfinite(v).all(axis=(1,2));n=int(valid[1:].sum())
    if n<.95*B:return {"status":"unresolved_bootstrap","valid_draws":n,"support":sup}
    vv=v[1:][valid[1:]];I=index(v);IB=index(vv)
    fields=["net","absolute_magnitude","gross_positive","gross_negative","offset_index"]
    result={"status":"estimated","support":sup,"valid_draws":n,"phases":{},"species_effects":{}}
    for i,ph in enumerate(seasons):
        label=SE[ph]
        result["phases"][label]={k:iv(I[0,i,j],IB[:,i,j]) for j,k in enumerate(fields)}
        result["phases"][label]["positive_species"]=int((v[0,i]>0).sum());result["phases"][label]["negative_species"]=int((v[0,i]<0).sum())
        result["species_effects"][label]={s:iv(v[0,i,j],vv[:,i,j]) for j,s in enumerate(sp)}
    if len(seasons)==2:
        result["End_minus_Peak"]={k:iv(I[0,1,j]-I[0,0,j],IB[:,1,j]-IB[:,0,j]) for j,k in enumerate(fields)}
    if sp==NATIVE and len(seasons)==2:
        fi=[sp.index(s) for s in FAST];sl=[sp.index(s) for s in SLOW]
        pairf=[sp.index(t[1]) for t in PAIR];pairs=[sp.index(t[0]) for t in PAIR]
        strat=v[...,fi].mean(axis=-1)-v[...,sl].mean(axis=-1)
        fam=v[...,pairf].mean(axis=-1)-v[...,pairs].mean(axis=-1)
        result["fast_minus_slow"]={SE[p]:iv(strat[0,i],strat[1:,i][valid[1:]]) for i,p in enumerate(seasons)}
        result["family_paired_fast_minus_slow"]={SE[p]:iv(fam[0,i],fam[1:,i][valid[1:]]) for i,p in enumerate(seasons)}
    result["stratum_species_effects"]=[{"temp":t,"year":YE[y],"phase":SE[p],"species":s,"response":float(r[0,j,i,h,k]),"control_mean_g":float(m[0,j,0,i,h,k]),"drought_mean_g":float(m[0,j,1,i,h,k])} for j,t in enumerate(T) for i,y in enumerate(years) for h,p in enumerate(seasons) for k,s in enumerate(sp)]
    return result
primary=evaluate(NATIVE)
complete=np.isfinite(A[:,:,1:,[S.index(s) for s in NATIVE]]).all(axis=(1,2,3))
secondary=evaluate(NATIVE,keep=complete)
column=evaluate(NATIVE,mode="column")
invasive=evaluate(["Solidago canadensis"])
prunella=evaluate(["Prunella vulgaris"],years=[1])
legacy=evaluate(NATIVE,years=[1],seasons=[0])
baseline={}
for s in S:
    j=S.index(s);v=base[:,j];n=np.isfinite(v).sum()
    baseline[s]={"measured_plots":int(n),"mean_g":float(np.nanmean(v)) if n else None}
    for a in ARM:
        ix=np.flatnonzero(design.Drought_Treatment==a)
        z=v[ix];baseline[s][a+"_mean_g"]=float(np.nanmean(z)) if np.isfinite(z).any() else None
def correlation(a,b):
    if min(np.std(a),np.std(b))<=1e-12:return {"pearson":None,"spearman":None}
    return {"pearson":float(np.corrcoef(a,b)[0,1]),"spearman":float(spearmanr(a,b).statistic)}
baseline_rel={}
if primary["status"]=="estimated" and all(baseline[s]["measured_plots"]>=20 and baseline[s]["mean_g"]>0 for s in NATIVE):
    x=np.log([baseline[s]["mean_g"] for s in NATIVE])
    for ph in ["Peak","End"]:
        y=np.array([primary["species_effects"][ph][s]["estimate"] for s in NATIVE]);baseline_rel[ph]={"signed":correlation(x,y),"absolute":correlation(x,abs(y))}
    baseline_rel["scope"]="seven species, descriptive not independent experimental replicates"
hs=[]
for h in range(2):
    w=select_weights(h);w2=select_weights(1-h)
    r,_,_=species_effects(w,NATIVE);r2,_,_=species_effects(w2,NATIVE)
    if not np.isfinite(r).all() or not np.isfinite(r2).all():
        hs.append({"half":h,"status":"unresolved_cell_means"});continue
    z=[]
    for i,ph in enumerate(["Peak","End"]):
        a=r[0,i];b=r2[0,i];g=a>0;l=a<0
        z.append({"phase":ph,"gain_species":int(g.sum()),"loss_species":int(l.sum()),"heldout_gain_class_mean_contribution":float(b[g].sum()/len(NATIVE)),"heldout_loss_class_mean_contribution":float(b[l].sum()/len(NATIVE)),"gain_sign_agreement":float((b[g]>0).mean()) if g.any() else None,"loss_sign_agreement":float((b[l]<0).mean()) if l.any() else None,"heldout_mean_abs":float(abs(b).mean())})
    hs.append({"half":h,"status":"estimated","phases":z})
summary={"schema":"kanso.bern_species_biomass_recovery.v1","source_rows":2160,"measured_biomass":2040,"plots":40,"baseline_measured":324,"primary_species":NATIVE,"source_species_metadata":meta.to_dict("records"),"treatment_cells":[{"temp":t,"arm":a,"plots":[P[i] for i in ids]} for (t,a),ids in cells.items()],"complete_native_plots":int(complete.sum()),"complete_cells":[{"temp":t,"arm":a,"n":int(complete[ids].sum())} for (t,a),ids in cells.items()],"primary":primary,"column_sensitivity":column,"complete_sensitivity":secondary,"prunella_2024":prunella,"solidago":invasive,"legacy_2024_early":legacy,"baseline":baseline,"baseline_relationship":baseline_rel,"independent_halves":hs,"scope":"species-specific dry mass, not area-based ANPP or additive total; post-rewetting snapshots; no acute drought biomass","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("BERN_RECOVERY_JSON",json.dumps(summary,allow_nan=False),flush=True)
