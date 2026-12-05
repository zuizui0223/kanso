#!/usr/bin/env python3
"""Measured species dry-mass recovery after drought, no fabricated community totals."""
import hashlib,json,pathlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SRC=pathlib.Path("build/bern_source")
OUT=pathlib.Path("build/bern_mass_difference");OUT.mkdir(parents=True,exist_ok=True)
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

# Separate estimand, not a replacement of the failed ratio primary.
rprior=json.loads(pathlib.Path("results/bern_species_biomass_recovery_ratio_v1_20261205.json").read_text())
assert rprior["primary"]["status"]=="unresolved_bootstrap"
K=[S.index(s) for s in NATIVE]
assert np.isfinite(A[:,:,1:,:][:,:,:,K]).all() and np.isfinite(base[:,K]).all()
def contrasts(w):
    m=treatment_means(A[:,:,1:,:][:,:,:,K],w)
    v=(m[:,:,1]-m[:,:,0]).mean(axis=(1,2))
    ref=weighted_means(base[:,K],w)
    assert (ref>0).all()
    return v,v/ref[:,None,:],ref,m
def stat(v):
    return np.stack([v.mean(axis=-1),abs(v).mean(axis=-1),np.maximum(v,0).mean(axis=-1),np.maximum(-v,0).mean(axis=-1)],axis=-1)
def summarize(w):
    raw,scaled,ref,m=contrasts(w);out={}
    for name,v in [("raw_g",raw),("baseline_scaled",scaled)]:
        z=stat(v);assert np.max(abs(z[...,0]-z[...,2]+z[...,3]))<1e-10
        fields=["net","absolute_magnitude","gross_positive","gross_negative"]
        rr={"phases":{},"species":{}}
        for i,p in enumerate(["one_month","four_month"]):
            rr["phases"][p]={k:iv(z[0,i,j],z[1:,i,j]) for j,k in enumerate(fields)}
            rr["species"][p]={s:iv(v[0,i,j],v[1:,i,j]) for j,s in enumerate(NATIVE)}
            rr["phases"][p].update(positive=int((v[0,i]>0).sum()),negative=int((v[0,i]<0).sum()))
        rr["four_minus_one"]={k:iv(z[0,1,j]-z[0,0,j],z[1:,1,j]-z[1:,0,j]) for j,k in enumerate(fields)}
        out[name]=rr
    pairs=[(NATIVE.index(a),NATIVE.index(b)) for a,b in PAIR]
    diff=np.stack([scaled[...,f]-scaled[...,s] for s,f in pairs],axis=-1).mean(-1)
    out["family_fast_minus_slow"]={p:iv(diff[0,i],diff[1:,i]) for i,p in enumerate(["one_month","four_month"])}
    return out,raw[0],scaled[0],ref[0],m[0]
p,raw,scaled,ref,m=summarize(create_weights());c,*_=summarize(create_weights(mode="column"))
def cor(x,y):return {"pearson":float(np.corrcoef(x,y)[0,1]),"spearman":float(spearmanr(x,y).statistic)}
br={ph:{"raw_signed":cor(np.log(ref),raw[i]),"raw_absolute":cor(np.log(ref),abs(raw[i])),"scaled_signed":cor(np.log(ref),scaled[i]),"scaled_absolute":cor(np.log(ref),abs(scaled[i]))} for i,ph in enumerate(["one_month","four_month"])}
halves=[]
for h in range(2):
    a=contrasts(select_weights(h))[0][0];b=contrasts(select_weights(1-h))[0][0]
    z={}
    for name,x,y in [("raw_g",a,b),("baseline_scaled",a/ref,b/ref)]:
        z[name]={}
        for j,ph in enumerate(["one_month","four_month"]):
            g=x[j]>0;l=x[j]<0
            z[name][ph]={"gain_class":int(g.sum()),"loss_class":int(l.sum()),"heldout_gain_mean_contribution":float(y[j,g].sum()/len(NATIVE)),"heldout_loss_mean_contribution":float(y[j,l].sum()/len(NATIVE)),"heldout_abs":float(abs(y[j]).mean()),"gain_sign_agreement":float((y[j,g]>0).mean()) if g.any() else None,"loss_sign_agreement":float((y[j,l]<0).mean()) if l.any() else None}
        z[name]["heldout_abs_four_minus_one"]=float(abs(y[1]).mean()-abs(y[0]).mean())
    halves.append({"classification_half":h,"effects":z})
res={"schema":"kanso.bern_mass_difference_followup.v1","plots":40,"species":NATIVE,"post_records":1120,"baseline_records":280,"ratio_primary_status":rprior["primary"]["status"],"main":p,"column_sensitivity":c,"baseline_mean_g":dict(zip(NATIVE,map(float,ref))),"baseline_relationship":br,"independent_halves":halves,"scope":"measured species sample dry mass, equal species means, no community total or acute drought loss","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("BERN_MASS_JSON",json.dumps(res,allow_nan=False),flush=True)
