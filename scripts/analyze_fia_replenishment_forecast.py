import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/replenishment_forecast");O.mkdir(parents=True,exist_ok=True)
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

Y=["G","R","Q","M","U","H","N","loss"]
C=["logB","logn","logdiv","large_share","year","year2","dt","soil_z","vpd_z"]
D=["logB","logn","logdiv","large_share","year","year2","dt","soil_z","vpd_z","precip_frac","soil_frac","vpd_frac","soil_normal","vpd_normal","lat_idx","lon_idx","exposed"]
q["H"]=q.G+q.R-q.Q;q["U"]=q.U1-q.U0;q["loss"]=(q.N<0).astype(float)
assert np.allclose(q.N,q.H-q.M+q.U,atol=1e-8)
q["soil_normal"]=q.cell.map(norm.soil);q["vpd_normal"]=q.cell.map(norm.vpd_proxy)
q["lat_idx"]=q.cell.str.split("|",regex=False).str[0].astype(float);q["lon_idx"]=q.cell.str.split("|",regex=False).str[1].astype(float)
from sklearn.linear_model import LogisticRegression
from sklearn.exceptions import ConvergenceWarning
import warnings
old_receipt=json.loads(Path("results/fia_geographic_budget_diagnostic_v1_20261207.json").read_text())
hashes={p[0].name:hashlib.sha256(p[0].read_bytes()).hexdigest(),c[0].name:hashlib.sha256(c[0].read_bytes()).hexdigest()}
assert hashes==old_receipt["input_file_sha256"]
out={"status":"complete","source_run":47760505000,"input_file_sha256":hashes,"input_rows":len(q),"new_sealed_284b_endpoints":0}
rng=np.random.default_rng(20261207)
def iv(p,b):
    a=np.asarray(b);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def refs(d,exposure,adjust):
    d=d.copy()
    d["exposed"]=d[exposure].astype(int)
    d["hash"]=d.ordinal.map(lambda x:hashlib.sha256(("fia-replenishment-reference-v1|"+str(x)).encode()).hexdigest())
    zero=d[d.exposed==0].sort_values(["cell","hash","ordinal"]).copy()
    zero["ref"]=(zero.groupby("cell").cumcount()%2==0)
    a=zero[zero.ref].copy();e=pd.concat([zero[~zero.ref],d[d.exposed==1]],ignore_index=True)
    na=a.groupby("cell").size();ne=e.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    cells=sorted(set(na[na>=5].index)&set(ne.index[(ne>=5).all(axis=1)]))
    a=a[a.cell.isin(cells)].copy();e=e[e.cell.isin(cells)].copy()
    assert not set(a.ordinal)&set(e.ordinal)
    support={"cells":len(cells),"blocks":int(e.block.nunique()),"reference_plots":len(a),"evaluation_plots":len(e),"reference_min_n":int(a.groupby("cell").size().min()) if len(a) else None,"group_n":{str(k):int(v) for k,v in e.exposed.value_counts().items()}}
    support["status"]="estimated" if len(cells)>=20 and e.block.nunique()>=10 and e.exposed.nunique()==2 and min(e.exposed.value_counts())>=100 else "descriptive_low_support"
    if not cells:return None,None,support
    prof=a.groupby("cell")[["H","M","G","R","Q"]].mean()
    if adjust:
        w=1/a.groupby("cell").cell.transform("size").to_numpy(float)
        x=a[C].to_numpy(float);y=a[["H","M","G","R","Q"]].to_numpy(float)
        mean=np.average(x,axis=0,weights=w);sd=np.sqrt(np.average((x-mean)**2,axis=0,weights=w))
        x=(x-mean)/np.where(sd>1e-12,sd,1)
        codes=pd.Categorical(a.cell,categories=cells).codes
        xx=np.zeros((len(cells),len(C)));yy=np.zeros((len(cells),5))
        np.add.at(xx,codes,x*w[:,None]);np.add.at(yy,codes,y*w[:,None])
        den=np.bincount(codes,weights=w);xx/=den[:,None];yy/=den[:,None]
        X=x-xx[codes];Z=y-yy[codes];S=(X.T*w)@X
        support["reference_adjust_rank"]=int(np.linalg.matrix_rank(S));support["reference_adjust_condition"]=float(np.linalg.cond(S))
        if np.linalg.matrix_rank(S)<len(C):return None,None,{**support,"status":"rank_deficient"}
        beta=np.linalg.solve(S,(X.T*w)@Z)
        prof=pd.DataFrame(yy-xx@beta,index=cells,columns=["H","M","G","R","Q"])
    assert np.allclose(prof.H,prof.G+prof.R-prof.Q,atol=1e-8)
    support["profile_ranges"]={k:[float(prof[k].min()),float(prof[k].max())] for k in prof}
    support["reference_cell_correlation_H_M"]=float(prof.H.corr(prof.M))
    e["ref_H"]=e.cell.map(prof.H);e["ref_M"]=e.cell.map(prof.M)
    e["ref_Hx"]=e.ref_H*e.exposed;e["ref_Mx"]=e.ref_M*e.exposed
    e["w"]=1/e.groupby(["cell","exposed"]).exposed.transform("size")/2
    return e,prof,support
models={"B":D,"H":D+["ref_H"],"M":D+["ref_M"],"HM":D+["ref_H","ref_M"],"HMI":D+["ref_H","ref_M","ref_Hx","ref_Mx"]}
comparisons=[("HM","M"),("HM","H"),("HM","B"),("H","B"),("M","B"),("HMI","HM"),("H","M")]
targets=["G","R","Q","M","U"]
def transform(train,test,terms):
    w=train.w.to_numpy(float);w=w/w.sum()
    x=train[terms].to_numpy(float);y=test[terms].to_numpy(float)
    mu=np.average(x,weights=w,axis=0);sd=np.sqrt(np.average((x-mu)**2,weights=w,axis=0));sd=np.where(sd>1e-12,sd,1.)
    return np.column_stack([np.ones(len(x)),(x-mu)/sd]),np.column_stack([np.ones(len(y)),(y-mu)/sd]),w
def predict(e):
    ret=e[["ordinal","cell","block","exposed","N","loss","H","M","G","R","Q","U","ref_H","ref_M"]].copy()
    audit=[]
    for block in sorted(e.block.unique()):
        tr=e[e.block!=block];te=e[e.block==block]
        if tr.empty or te.empty:raise ValueError("empty fold")
        assert not set(tr.cell)&set(te.cell)
        rec={"block":str(block),"train":len(tr),"test":len(te),"models":{}}
        for model,terms in models.items():
            X,Z,w=transform(tr,te,terms);pen=np.eye(X.shape[1])*.01;pen[0,0]=0
            beta=np.linalg.solve((X.T*w)@X+pen,(X.T*w)@tr[targets].to_numpy(float))
            v=pd.DataFrame(Z@beta,columns=targets,index=te.index)
            v["H"]=v.G+v.R-v.Q;v["N"]=v.H-v.M+v.U
            if tr.loss.nunique()==1:
                v["loss"]=float(tr.loss.iloc[0]);converged=True
            else:
                with warnings.catch_warnings(record=True) as ws:
                    warnings.simplefilter("always",ConvergenceWarning)
                    mod=LogisticRegression(C=100,fit_intercept=True,max_iter=2000,tol=1e-8).fit(X[:,1:],tr.loss.astype(int),sample_weight=w)
                v["loss"]=mod.predict_proba(Z[:,1:])[:,1];converged=not any(issubclass(x.category,ConvergenceWarning) for x in ws)
            rec["models"][model]={"logistic_converged":converged,"negative_R_predictions":int((v.R<0).sum()),"negative_M_predictions":int((v.M<0).sum())}
            for k in Y:ret.loc[te.index,model+"_"+k]=v[k]
        audit.append(rec)
    assert np.isfinite(ret[[m+"_"+k for m in models for k in Y]]).all().all()
    assert ret.ordinal.is_unique
    return ret,audit
def evaluate(t,cluster):
    targets=["N","loss","H","M","G","R"]
    cols=[]
    for m in models:
        for y in targets:
            err=(t[m+"_"+y]-t[y]);t[m+"_err_"+y]=err**2 if y=="loss" else err.abs();t[m+"_bias_"+y]=err
            cols += [m+"_err_"+y,m+"_bias_"+y,m+"_"+y]
    cols+=targets
    b=t.groupby(["cell","exposed"])[cols].mean().unstack()
    X=np.stack([b.xs(k,level="exposed",axis=1)[cols].to_numpy() for k in [0,1]],axis=1)
    code=np.arange(len(b)) if cluster=="cell" else pd.Categorical(t.groupby("cell").block.first().reindex(b.index)).codes
    n=int(code.max()+1);v=X.mean(0);draw=[]
    for _ in range(2000):
        c=rng.multinomial(n,np.repeat(1/n,n))[code];draw.append(np.einsum("i,ijk->jk",c,X)/c.sum())
    A=np.array(draw)
    ans={"clusters":n,"groups":{},"dry_minus_reference_free":{}}
    for k in [0,1]:
        g={"observed":{y:iv(v[k,cols.index(y)],A[:,k,cols.index(y)]) for y in targets},"models":{},"comparisons":{}}
        for m in models:
            g["models"][m]={y:{"error":iv(v[k,cols.index(m+"_err_"+y)],A[:,k,cols.index(m+"_err_"+y)]),"bias":iv(v[k,cols.index(m+"_bias_"+y)],A[:,k,cols.index(m+"_bias_"+y)])} for y in targets}
        for new,base in comparisons:
            a={}
            for y in targets:
                i=cols.index(new+"_err_"+y);j=cols.index(base+"_err_"+y);delta=v[k,i]-v[k,j];d=A[:,k,i]-A[:,k,j]
                a[y]={"error_difference":iv(delta,d),"skill":iv(-delta/v[k,j] if v[k,j]>0 else np.nan,np.divide(-d,A[:,k,j],out=np.full(len(d),np.nan),where=A[:,k,j]>0))}
            g["comparisons"][new+"_minus_"+base]=a
        ans["groups"][str(k)]=g
    for y in ["N","loss","H","M"]:
        ans["dry_minus_reference_free"][y]={m:iv(v[1,cols.index(y if m=="observed" else m+"_"+y)]-v[0,cols.index(y if m=="observed" else m+"_"+y)],A[:,1,cols.index(y if m=="observed" else m+"_"+y)]-A[:,0,cols.index(y if m=="observed" else m+"_"+y)]) for m in ["observed"]+list(models)}
    if n>1:
        ans["loo_primary_dry"]={}
        for y in ["N","loss"]:
            diff=[]
            for k in range(n):
                a=X[code!=k].mean(0)
                diff.append(float(a[1,cols.index("HM_err_"+y)]-a[1,cols.index("M_err_"+y)]))
            ans["loo_primary_dry"][y]=[min(diff),max(diff)]
    return ans
def association(e,cluster):
    # fixed standardization of H/M by equal-cell reference values; baseline controls standardized.
    x=e[D].to_numpy(float);w=e.w.to_numpy(float);mu=np.average(x,weights=w,axis=0);sd=np.sqrt(np.average((x-mu)**2,weights=w,axis=0))
    x=(x-mu)/np.where(sd>1e-12,sd,1)
    z=e[["ref_H","ref_M"]].to_numpy(float);mu=np.average(z,weights=w,axis=0);sd=np.sqrt(np.average((z-mu)**2,weights=w,axis=0))
    if np.any(sd<=1e-12):return {"status":"zero_reference_variance"}
    z=(z-mu)/sd
    X=np.column_stack([np.ones(len(e)),x,z,z*e.exposed.to_numpy()[:,None]])
    yy=e[["N","loss","H","M"]].to_numpy(float);gc=pd.Categorical(e[cluster]);xx=[];xy=[]
    for k in range(len(gc.categories)):
        m=gc.codes==k;xx.append((X[m].T*w[m])@X[m]);xy.append((X[m].T*w[m])@yy[m])
    xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0);p=X.shape[1];rank=int(np.linalg.matrix_rank(S))
    ans={"rank":rank,"parameters":p,"clusters":len(xx),"condition":float(np.linalg.cond(S)) if rank==p else None}
    if rank<p:return {**ans,"status":"rank_deficient"}
    B=np.linalg.solve(S,T);draw=np.full((2000,p,4),np.nan)
    for k in range(2000):
        c=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));s=np.einsum("i,ijk->jk",c,xx)
        if np.linalg.matrix_rank(s)==p:draw[k]=np.linalg.solve(s,np.einsum("i,ijk->jk",c,xy))
    ans["status"]="estimated"
    for lab,idx in [("H",p-4),("M",p-3)]:
        ans[lab]={}
        for n,(i,j) in {"unexposed":(idx,None),"exposed":(idx,idx+2),"interaction":(idx+2,None)}.items():
            a=B[i] if j is None else B[i]+B[j];d=draw[:,i] if j is None else draw[:,i]+draw[:,j]
            ans[lab][n]={k:iv(a[t],d[:,t]) for t,k in enumerate(["N","loss","H","M"])}
    return ans
def medians(e,prof):
    ans={}
    for k in ["H","M"]:
        high=set(prof.index[prof[k]>=prof[k].median()]);a=e.copy();a["high"]=a.cell.isin(high)
        m=a.groupby(["cell","high","exposed"])[["N","loss","H","M"]].mean().reset_index()
        ans[k]={str((bool(h),int(g))):{"cells":int(z.cell.nunique()),**{k:float(z[k].mean()) for k in ["N","loss","H","M"]}} for (h,g),z in m.groupby(["high","exposed"])}
    return ans
for name,d,exposure,adjust in [("strict_gpcc",q[q.strict],"dry",False),("near_gpcc",q[q.near],"dry",False),("strict_gpcc_adjusted_reference",q[q.strict],"dry",True),("strict_soil",q[q.strict],"soil_any",False)]:
    e,prof,s=refs(d,exposure,adjust);out[name]={"support":s}
    print("SUPPORT",name,json.dumps(s),flush=True)
    if e is None or e.block.nunique()<2:continue
    pred,audit=predict(e)
    dest=O/(name+"_predictions.csv.gz");pred.to_csv(dest,index=False,compression="gzip")
    prof.to_csv(O/(name+"_reference.csv"))
    out[name].update(fold_audits=audit,prediction_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),cell=evaluate(pred.copy(),"cell"),block=evaluate(pred.copy(),"block"),association_cell=association(e,"cell"),association_block=association(e,"block"),median_diagnostic=medians(e,prof))
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("REPLENISHMENT_FORECAST_RESULT",json.dumps(out,allow_nan=False),flush=True)
