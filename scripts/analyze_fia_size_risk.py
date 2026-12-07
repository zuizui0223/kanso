import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/size_risk");O.mkdir(parents=True,exist_ok=True)
prior=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
water=json.loads(Path("results/fia_water_stress_v1_20261207.json").read_text())
files=sorted(Path("build/prior").rglob("*_plots.csv.gz"))
assert {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}==prior["input_file_sha256"]
raw=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
p=list(Path("build/water").rglob("matched_exposures.csv.gz"));c=list(Path("build/water").rglob("cell_year_climate.csv.gz"))
assert len(p)==len(c)==1
q=pd.read_csv(p[0]);cl=pd.read_csv(c[0])
assert len(raw)==17455 and len(q)==water["matched_climate_rows"]==17422
assert q.cell.nunique()==water["matched_cells"]==50
old=raw[raw.cell.isin(q.cell.unique())].copy()
assert len(old)==len(q)
for k in raw:
    if pd.api.types.is_numeric_dtype(raw[k]):
        assert np.allclose(old[k],q[k],rtol=1e-10,atol=1e-8,equal_nan=True),k
    else:assert old[k].astype(str).reset_index(drop=True).equals(q[k].astype(str).reset_index(drop=True)),k
q["ordinal"]=old.index.to_numpy()
assert q.ordinal.is_unique
assert q.strict.sum()<=13645 and q.near.sum()<=15861
assert len(q[q.strict & q.cell.isin(q[q.strict].groupby("cell").size().loc[lambda a:a>=10].index)])==water["strict"]["plots"]
assert len(q[q.near & q.cell.isin(q[q.near].groupby("cell").size().loc[lambda a:a>=10].index)])==water["near"]["plots"]
assert cl.groupby("cell").year.nunique().eq(70).all() and set(cl.cell)==set(q.cell)
assert not cl.duplicated(["cell","year"]).any()
norm=cl[cl.year.between(1950,2000)].groupby("cell")[["soil","vpd_proxy"]].mean()
assert np.isfinite(norm).all().all()


geo=json.loads(Path("results/fia_geographic_budget_diagnostic_v1_20261207.json").read_text())
forecast=json.loads(Path("results/fia_replenishment_forecast_v1_20261207.json").read_text())
hashes={p[0].name:hashlib.sha256(p[0].read_bytes()).hexdigest(),c[0].name:hashlib.sha256(c[0].read_bytes()).hexdigest()}
assert hashes==geo["input_file_sha256"]==forecast["input_file_sha256"]
q["H"]=q.G+q.R-q.Q;q["U"]=q.U1-q.U0;q["N_id"]=q.H-q.M;q["loss"]=(q.N<0).astype(float)
assert np.allclose(q.N,q.N_id+q.U,atol=1e-8)
assert np.allclose(q.M,q.M0+q.M1+q.M2,atol=1e-8)
assert (q[["M","A","M0","M1","M2"]]>=-1e-10).all().all()
out={"status":"complete","input_rows":len(q),"input_file_sha256":hashes,"new_sealed_284b_endpoints":0}
rng=np.random.default_rng(20261207)
def iv(p,b):
    x=np.asarray(b);x=x[np.isfinite(x)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(x,.025)) if len(x)>=1900 else None,"hi":float(np.quantile(x,.975)) if len(x)>=1900 else None,"valid_draws":len(x)}
def ratio(a,b):return a/b if b>1e-15 else np.nan
def cov(a,b,w):
    x=np.average(a,weights=w);y=np.average(b,weights=w)
    return np.average((a-x)*(b-y),weights=w)
def corr(a,b,w):
    return ratio(cov(a,b,w),np.sqrt(max(0,cov(a,a,w)*cov(b,b,w))))
def tail_weights(a,frac=.1):
    # Exactly 10% of plots, distributing boundary ties uniformly.
    a=np.asarray(a,float);k=len(a)*frac
    v,inv,n=np.unique(a,return_inverse=True,return_counts=True)
    above=np.cumsum(n[::-1])[::-1]-n
    w=np.clip((k-above)/n,0,1)[inv]
    assert abs(w.sum()-k)<1e-8
    return w

from sklearn.linear_model import LogisticRegression,PoissonRegressor
from sklearn.metrics import roc_auc_score
from sklearn.exceptions import ConvergenceWarning
import warnings
cols=["B00","B01","B02"]
assert set(cols)<=set(q.columns),list(q.columns)
B=q[cols].to_numpy(float);M=q[["M0","M1","M2"]].to_numpy(float)
assert np.allclose(B.sum(1),q.B0,atol=1e-8,rtol=1e-10)
assert (B>=-1e-10).all() and (M>=-1e-10).all()
assert (M*q.dt.to_numpy()[:,None]<=B+1e-7).all()
S=B/q.B0.to_numpy()[:,None]
assert np.allclose(S[:,2],q.large_share,atol=1e-10)
q["small_share10"]=10*S[:,0];q["large_share10"]=10*S[:,2]
q["size_entropy"]=-(S*np.log(np.maximum(S,1e-300))).sum(1)
q["soil_normal"]=q.cell.map(norm.soil);q["vpd_normal"]=q.cell.map(norm.vpd_proxy)
q["lat_idx"]=q.cell.str.split("|",regex=False).str[0].astype(float)
q["lon_idx"]=q.cell.str.split("|",regex=False).str[1].astype(float)
out["baseline_size_columns"]=cols
out["accounting_max_error"]={"initial":float(np.max(np.abs(B.sum(1)-q.B0))),"death":float(np.max(np.abs(M.sum(1)-q.M)))}
base=["logB","logn","logdiv","year","year2","dt","precip_frac","soil_frac","vpd_frac","soil_z","vpd_z","soil_normal","vpd_normal","lat_idx","lon_idx","exposed"]
sz=["small_share10","large_share10","size_entropy"]
inter=[x+"_x" for x in sz]
models={"B":base,"S":base+sz,"I":base+sz+inter}
def support(d,minimum):
    counts=d.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=d[d.cell.isin(counts.index[(counts>=minimum).all(axis=1)])].copy()
    n=d.exposed.value_counts()
    s={"plots":len(d),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"groups":{str(k):int(v) for k,v in n.items()}}
    s["status"]="estimated" if s["cells"]>=20 and s["blocks"]>=10 and len(n)==2 and min(n)>=100 else "descriptive_low_support"
    return d,s
def prepared(d,exp):
    d=d.copy();d["exposed"]=d[exp].astype(int)
    d,s=support(d,10)
    if not len(d):return d,s
    d=d.sort_values("ordinal").copy()
    d["tail"]=0.
    for _,x in d.groupby(["cell","exposed"]):
        d.loc[x.index,"tail"]=tail_weights(x.M.to_numpy())
    assert np.allclose(d.groupby(["cell","exposed"])["tail"].mean(),.1)
    d["w"]=1/d.groupby(["cell","exposed"]).exposed.transform("size")/2
    for x in sz:d[x+"_x"]=d[x]*d.exposed
    return d,s
def panels(d):
    cells=sorted(d.cell.unique())
    assert d.groupby("cell").block.nunique().max()==1
    blocks=d.groupby("cell").block.first().reindex(cells)
    return cells,blocks
def summarize_arrays(X,keys,blocks,derive):
    m=len(X);pt=[derive(dict(zip(keys,z))) for z in X.mean(0)]
    ret={}
    for lab in ["cell","block"]:
        code=np.arange(m) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1);draw=[]
        for _ in range(2000):
            w=rng.multinomial(n,np.repeat(1/n,n))[code]
            a=np.average(X,axis=0,weights=w)
            draw.append([derive(dict(zip(keys,z))) for z in a])
        ret[lab]={"groups":{str(g):{k:iv(pt[g][k],[v[g][k] for v in draw]) for k in pt[g]} for g in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[v[1][k]-v[0][k] for v in draw]) for k in pt[0]}}
    return ret
def observed(d,s):
    cells,blocks=panels(d)
    def row(x):
        t=x["tail"].to_numpy();m=x.M.to_numpy();b=x.B0.to_numpy()
        z={}
        for k in range(3):
            bk=x["B0"+str(k)].to_numpy();mk=x["M"+str(k)].to_numpy()
            z["B"+str(k)]=bk.mean();z["M"+str(k)]=mk.mean()
        z["M"]=m.mean();z["B"]=b.mean()
        for k in ["tail","rest"]:
            w=t if k=="tail" else 1-t
            z[k+"_M"]=np.mean(w*m);z[k+"_M2"]=np.mean(w*x.M2);z[k+"_expected_M2"]=np.mean(w*m*x.B02/b)
        return z
    def derive(z):
        ret=dict(z)
        for k in range(3):
            a=z["B"+str(k)];m=z["M"+str(k)]
            ret["rate"+str(k)]=100*ratio(m,a);ret["stock_share"+str(k)]=ratio(a,z["B"]);ret["death_share"+str(k)]=ratio(m,z["M"])
            ret["enrichment"+str(k)]=ratio(ret["death_share"+str(k)],ret["stock_share"+str(k)])
        for k in ["tail","rest"]:
            ret[k+"_observed_large_share"]=ratio(z[k+"_M2"],z[k+"_M"]);ret[k+"_expected_large_share"]=ratio(z[k+"_expected_M2"],z[k+"_M"]);ret[k+"_large_enrichment"]=ratio(z[k+"_M2"],z[k+"_expected_M2"])
            ret[k+"_excess_large_share"]=ret[k+"_observed_large_share"]-ret[k+"_expected_large_share"]
        return ret
    v=[[row(d[(d.cell==c)&(d.exposed==g)]) for g in [0,1]] for c in cells];keys=list(v[0][0]);X=np.array([[[z[k] for k in keys] for z in a] for a in v])
    return {"support":s,**summarize_arrays(X,keys,blocks,derive)}
def paired(d,classes):
    x=d[(d[["B0"+str(k) for k in classes]]>0).all(axis=1)].copy()
    x,s=support(x,5)
    if not len(x):return {"support":s}
    cells,blocks=panels(x)
    def row(z):
        w=z[["B0"+str(k) for k in classes]].min(axis=1)/z.B0
        w=w.to_numpy(float);assert w.sum()>0
        ret={str(k):float(np.average(100*z["M"+str(k)]/z["B0"+str(k)],weights=w)) for k in classes}
        ret["effective_n"]=float(w.sum()**2/(w*w).sum())
        return ret
    def derive(z):
        ret=dict(z);ret["large_minus_small"]=z["2"]-z["0"]
        if 1 in classes:ret["large_minus_medium"]=z["2"]-z["1"];ret["medium_minus_small"]=z["1"]-z["0"]
        return ret
    v=[[row(x[(x.cell==c)&(x.exposed==g)]) for g in [0,1]] for c in cells];keys=list(v[0][0]);X=np.array([[[z[k] for k in keys] for z in a] for a in v])
    return {"support":s,**summarize_arrays(X,keys,blocks,derive)}
def prob(tr,X,Z,y,w):
    yy=tr[y].to_numpy(float)
    if np.sum(w*yy)<=1e-14 or np.sum(w*(1-yy))<=1e-14:return np.full(len(Z),np.average(yy,weights=w)),True
    # fractional labels represent tied membership, preserving weight exactly
    if y=="tail":
        X1=np.concatenate([X,X],axis=0);lab=np.r_[np.ones(len(X)),np.zeros(len(X))];ww=np.r_[w*yy,w*(1-yy)];ix=ww>0
        X1=X1[ix];lab=lab[ix];ww=ww[ix]
    else:X1=X;lab=yy.astype(int);ww=w
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always",ConvergenceWarning)
        m=LogisticRegression(C=100,max_iter=2000,tol=1e-8).fit(X1,lab,sample_weight=ww)
    return m.predict_proba(Z)[:,1],not any(issubclass(v.category,ConvergenceWarning) for v in ws)
def predict(d):
    pred=d[["ordinal","cell","block","exposed","tail","loss","M","N","B0","large_share10","small_share10","size_entropy","dt"]].copy();audit=[]
    for b in sorted(d.block.unique()):
        tr=d[d.block!=b];te=d[d.block==b]
        assert not set(tr.cell)&set(te.cell)
        w=tr.w.to_numpy(float);w=w/w.sum()
        rec={"block":str(b),"train":len(tr),"test":len(te),"models":{}}
        for name,terms in models.items():
            X=tr[terms].to_numpy(float);Z=te[terms].to_numpy(float)
            mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w));sd=np.where(sd>1e-12,sd,1.)
            X=(X-mu)/sd;Z=(Z-mu)/sd
            rec["models"][name]={}
            for y in ["tail","loss"]:
                v,ok=prob(tr,X,Z,y,w);pred.loc[te.index,name+"_"+y]=v;rec["models"][name][y+"_converged"]=ok
            yy=(100*tr.M/tr.B0).to_numpy(float)
            if np.max(yy)==0:v=np.zeros(len(te));ok=True
            else:
                with warnings.catch_warnings(record=True) as ws:
                    warnings.simplefilter("always",ConvergenceWarning)
                    mod=PoissonRegressor(alpha=.01,max_iter=1500,tol=1e-8).fit(X,yy,sample_weight=w)
                v=mod.predict(Z)*te.B0.to_numpy()/100;ok=not any(issubclass(a.category,ConvergenceWarning) for a in ws)
            pred.loc[te.index,name+"_M"]=v
            rec["models"][name].update(M_converged=ok,M_above_stock=int(np.sum(v*te.dt.to_numpy()>te.B0.to_numpy()+1e-8)))
        audit.append(rec)
    assert pred.ordinal.is_unique and np.isfinite(pred[[m+"_"+k for m in models for k in ["tail","loss","M"]]].to_numpy(float)).all()
    return pred,audit
def auc(y,p):
    w=np.r_[y,1-y];lab=np.r_[np.ones(len(y)),np.zeros(len(y))];s=np.r_[p,p];mask=w>0
    if np.sum(y)<=0 or np.sum(1-y)<=0:return np.nan
    return roc_auc_score(lab[mask],s[mask],sample_weight=w[mask])
def evaluate(d,cluster):
    cells,blocks=panels(d)
    def row(x):
        z={"mean_M":float(x.M.mean()),"loss_prevalence":float(x.loss.mean()),"tail_prevalence":float(x["tail"].mean())}
        for m in models:
            for k in ["tail","loss"]:
                y=x[k].to_numpy(float);p=x[m+"_"+k].to_numpy(float)
                z[m+"_"+k+"_Brier"]=np.mean(y*(1-p)**2+(1-y)*p**2);z[m+"_"+k+"_bias"]=np.mean(p-y)
                a=auc(y,p);z[m+"_"+k+"_auc_sum"]=0. if not np.isfinite(a) else a;z[m+"_"+k+"_auc_n"]=float(np.isfinite(a))
                # weighted conditional predictions accumulated with denominator separately
                z[m+"_"+k+"_positive_p"]=float(np.mean(y*p));z[m+"_"+k+"_negative_p"]=float(np.mean((1-y)*p))
            z[m+"_M_MAE"]=float(np.mean(np.abs(x[m+"_M"]-x.M)));z[m+"_M_bias"]=float(np.mean(x[m+"_M"]-x.M))
        return z
    def derive(z):
        ret=dict(z)
        for m in models:
            for k in ["tail","loss"]:
                ret[m+"_"+k+"_AUC"]=ratio(z[m+"_"+k+"_auc_sum"],z[m+"_"+k+"_auc_n"])
                ret[m+"_"+k+"_positive_p"]=ratio(z[m+"_"+k+"_positive_p"],z[k+"_prevalence"])
                ret[m+"_"+k+"_negative_p"]=ratio(z[m+"_"+k+"_negative_p"],1-z[k+"_prevalence"])
        for new,old in [("S","B"),("I","S"),("I","B")]:
            for k in ["tail_Brier","loss_Brier","M_MAE"]:
                ret[new+"_minus_"+old+"_"+k]=z[new+"_"+k]-z[old+"_"+k]
                ret[new+"_vs_"+old+"_"+k+"_skill"]=-ratio(ret[new+"_minus_"+old+"_"+k],z[old+"_"+k])
            for k in ["tail_AUC","loss_AUC"]:ret[new+"_minus_"+old+"_"+k]=ret[new+"_"+k]-ret[old+"_"+k]
        return ret
    v=[[row(d[(d.cell==c)&(d.exposed==g)]) for g in [0,1]] for c in cells];keys=list(v[0][0]);X=np.array([[[z[k] for k in keys] for z in a] for a in v])
    return summarize_arrays(X,keys,blocks,derive)
def assoc(d,entropy):
    terms=[k for k in base if k not in ["soil_normal","vpd_normal","lat_idx","lon_idx"]]+sz+inter
    if not entropy:terms=[k for k in terms if k not in ["size_entropy","size_entropy_x"]]
    ys=["M","N","tail","loss","H"]
    x=d[terms+ys].to_numpy(float);w=d.w.to_numpy(float);gc=pd.Categorical(d.cell);code=gc.codes
    mu=np.zeros((len(gc.categories),x.shape[1]));np.add.at(mu,code,x*w[:,None]);mu/=np.bincount(code,weights=w)[:,None]
    x=x-mu[code];a=x[:,:len(terms)];y=x[:,len(terms):]
    ret={}
    for clus in ["cell","block"]:
        gc=pd.Categorical(d[clus]);xx=[];xy=[]
        for k in range(len(gc.categories)):
            m=gc.codes==k;xx.append((a[m].T*w[m])@a[m]);xy.append((a[m].T*w[m])@y[m])
        xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0);p=len(terms);rank=int(np.linalg.matrix_rank(S))
        z={"rank":rank,"parameters":p,"clusters":len(xx),"condition":float(np.linalg.cond(S)) if rank==p else None}
        if rank<p:ret[clus]={**z,"status":"rank_deficient"};continue
        B=np.linalg.solve(S,T);D=np.full((2000,p,len(ys)),np.nan)
        for k in range(2000):
            c=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));ss=np.einsum("i,ijk->jk",c,xx)
            if np.linalg.matrix_rank(ss)==p:D[k]=np.linalg.solve(ss,np.einsum("i,ijk->jk",c,xy))
        z["status"]="estimated";z["effects"]={}
        for v in ["small_share10","large_share10"]:
            i=terms.index(v);j=terms.index(v+"_x");z["effects"][v]={}
            for lab,b,dr in [("unexposed",B[i],D[:,i]),("exposed",B[i]+B[j],D[:,i]+D[:,j]),("interaction",B[j],D[:,j])]:
                z["effects"][v][lab]={k:iv(b[t],dr[:,t]) for t,k in enumerate(ys)}
        ret[clus]=z
    return ret
for name,d,exp in [("strict_gpcc",q[q.strict],"dry"),("near_gpcc",q[q.near],"dry"),("strict_soil",q[q.strict],"soil_any")]:
    d,s=prepared(d,exp);out[name]={"support":s}
    print("SUPPORT",name,json.dumps(s),flush=True)
    if not len(d) or d.block.nunique()<2:continue
    pred,audit=predict(d)
    fn=O/(name+"_predictions.csv.gz");pred.to_csv(fn,index=False,compression="gzip")
    out[name].update(observed=observed(d,s),paired_all=paired(d,[0,1,2]),paired_small_large=paired(d,[0,2]),prediction=evaluate(pred,"cell"),fit_audits=audit,prediction_sha256=hashlib.sha256(fn.read_bytes()).hexdigest(),association=assoc(d,True),association_no_entropy=assoc(d,False))
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("SIZE_RISK_RESULT",json.dumps(out,allow_nan=False),flush=True)
