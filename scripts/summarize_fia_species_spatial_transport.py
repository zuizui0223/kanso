import json,hashlib,warnings
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.linear_model import PoissonRegressor
from sklearn.exceptions import ConvergenceWarning
root=Path("build/merged");out=Path("build/spatial_transport_summary");out.mkdir(parents=True,exist_ok=True)
prior=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
pf=sorted(root.rglob("*_plots.csv.gz"));hf=sorted(root.rglob("*_cohorts.csv.gz"));receipts=[json.loads(p.read_text()) for p in sorted(root.rglob("*_receipt.json"))]
states={x["state"] for x in receipts};expected=set(prior["states"])
result={"states":sorted(states),"missing_states":sorted(expected-states),"receipts":receipts,"new_sealed_284b_endpoints":0}
if not pf:
    result["status"]="no_data";(out/"result.json").write_text(json.dumps(result));print("TRANSPORT_RESULT",json.dumps(result));raise SystemExit(0)
assert len(pf)==len(hf)==len(receipts)==len(states) and states<=expected
w=pd.concat([pd.read_csv(p) for p in pf],ignore_index=True)
h=pd.concat([pd.read_csv(p,dtype={"sp":str}) for p in hf],ignore_index=True)
assert w["plot"].is_unique and set(w["plot"])==set(h["plot"])
assert set(w.state)==states and (w.loc[w.split=="train","y1"]<=2011).all() and (w.loc[w.split=="test","y0"]>=2012).all()
assert not set(w.loc[w.split=="train","plot"])&set(w.loc[w.split=="test","plot"])
result["status"]="complete" if states==expected else "incomplete_descriptive_only"
result["rows"]=len(w);result["cohort_rows"]=len(h)
result["source_file_sha256"]={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in pf+hf}
old=json.loads(Path("results/fia_species_temporal_transport_v1_20261207.json").read_text())
assert result["source_file_sha256"]==old["source_file_sha256"] and result["status"]=="complete"
assert len(w)==7976 and len(h)==63380
result["support_before_matching"]={str(k):int(v) for k,v in w.groupby(["split","dry"]).size().items()}
Y=["P","shrink","M","Q","R","G","A","N","O"]
rng=np.random.default_rng(20261207)
def iv(p,b):
    d=np.asarray(b);d=d[np.isfinite(d)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(d,.025)) if len(d)>=1900 else None,"hi":float(np.quantile(d,.975)) if len(d)>=1900 else None}
def prep(d,holdout):
    d=d.copy()
    d["period"]=d.split.eq("test").astype(float)
    d["split"]=np.where(d.block.eq(holdout),"test","train")
    d["logB"]=np.log(d.B0);d["logn"]=np.log(d.n0);d["P"]=d.A-d.R;d["O"]=np.minimum(d.A,d.M)
    d["year"]=(d.y0-2010)/10
    d["lat_idx"]=d.cell.str.split("|",regex=False).str[0].astype(float)
    d["lon_idx"]=d.cell.str.split("|",regex=False).str[1].astype(float)
    d["weight"]=1/d.groupby(["split","cell","dry"]).dry.transform("size")/2
    t=h.merge(d[["plot","state","cell","split","dry","logB","logn","logdiv","large_share","dt","weight","year","period","lat_idx","lon_idx"]],on="plot",validate="many_to_one")
    t["logmass"]=np.log(t.B0/t.n0);t["dry_logmass"]=t.dry*t.logmass
    t["size"]=t["size"].astype(str);t["size_dry"]=t["size"]+"|"+t.dry.astype(str)
    t["weight"]=t.weight*t.B0/t.groupby("plot").B0.transform("sum")
    assert np.allclose(t.groupby("plot").weight.sum().sort_index(),d.set_index("plot").weight.sort_index())
    train=t[t.split=="train"]
    n=train.groupby("sp").n0.sum();p=train.groupby(["sp","dry"])["plot"].nunique().unstack().reindex(columns=[0,1]).fillna(0)
    keep=set(n[n>=100].index)&set(p.index[(p>=20).all(axis=1)])
    t["species"]=t.sp.where(t.sp.isin(keep),"OTHER")
    test=t[(t.split=="test")&(t.dry==1)]
    ret={"holdout_block":str(holdout),"train_plots":int(d.split.eq("train").sum()),"test_plots":int(d.split.eq("test").sum()),"species_supported":len(keep),"dry_test_known_species_mass_fraction":float(np.average(test.sp.isin(keep),weights=test.B0)) if len(test) else None}
    return d,t,ret
def matrices(d,num,cat):
    tr=d.split.eq("train").to_numpy()
    sc=StandardScaler().fit(d.loc[tr,num]);x=sparse.csr_matrix(sc.transform(d[num]))
    enc=OneHotEncoder(handle_unknown="ignore",sparse_output=True).fit(d.loc[tr,cat])
    return sparse.hstack([x,enc.transform(d[cat])],format="csr"),tr
def poisson(d,x,tr,targets,alpha):
    te=~tr;pred={};audit={}
    wt=d.loc[tr,"weight"].to_numpy(float)
    for k in targets:
        y=(100*d[k]/d.B0).to_numpy(float)
        assert np.isfinite(y).all() and np.min(y)>=-1e-9
        y=np.maximum(y,0)
        if np.max(y[tr])==0:
            pred[k]=np.zeros(te.sum());audit[k]={"zero_training":True};continue
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always",ConvergenceWarning)
            m=PoissonRegressor(alpha=alpha,max_iter=1500,tol=1e-7).fit(x[tr],y[tr],sample_weight=wt)
        pred[k]=m.predict(x[te])*d.loc[te,"B0"].to_numpy()/100
        assert np.isfinite(pred[k]).all() and np.min(pred[k])>=0
        audit[k]={"iterations":int(m.n_iter_),"converged":not any(issubclass(v.category,ConvergenceWarning) for v in ws)}
    return pred,audit
def fit(d,t,alpha):
    num=["logmass","logB","logn","logdiv","large_share","dt","dry","dry_logmass","year","period","lat_idx","lon_idx"];cat=["state","size","size_dry"]
    x,tr=matrices(t,num,cat)
    se=OneHotEncoder(handle_unknown="ignore",sparse_output=True).fit(t.loc[tr,["species"]])
    sp=se.transform(t[["species"]]);si=sp.multiply(t.dry.to_numpy()[:,None]).tocsr()
    xS=sparse.hstack([x,sp],format="csr");xI=sparse.hstack([xS,si],format="csr")
    px,ptr=matrices(d,["logB","logn","logdiv","large_share","dt","dry","year","period","lat_idx","lon_idx"],["state"])
    entry,ea=poisson(d,px,ptr,["R"],alpha)
    test=d.loc[~ptr,["plot","state","cell","block","dry","y0","y1"]+Y].copy().set_index("plot")
    test["R_pred"]=entry["R"]
    audit={"entry_shared":ea}
    for name,mat in [("B",x),("S",xS),("I",xI)]:
        a,au=poisson(t,mat,tr,["P","shrink","M","Q"],alpha);audit[name]=au
        z=pd.DataFrame(a);z["plot"]=t.loc[~tr,"plot"].to_numpy();z=z.groupby("plot").sum().reindex(test.index)
        assert not z.isna().any().any()
        z["R"]=test.R_pred;z["G"]=z.P-z.shrink;z["A"]=z.P+z.R;z["N"]=z.G+z.R-z.M-z.Q;z["O"]=np.minimum(z.A,z.M)
        for k in Y:test[name+"_"+k]=z[k]
    return test.reset_index(),audit
def evaluate(t,cluster):
    cols=[]
    for m in ["B","S","I"]:
        for y in Y:
            t[m+"_err_"+y]=(t[m+"_"+y]-t[y]).abs();t[m+"_bias_"+y]=t[m+"_"+y]-t[y]
            cols+=[m+"_err_"+y,m+"_bias_"+y,m+"_"+y]
    cols+=Y
    b=t.groupby(["cell","dry"])[cols].mean().unstack()
    X=np.stack([b.xs(k,level="dry",axis=1)[cols].to_numpy() for k in [0,1]],axis=1)
    if cluster=="block":
        gc=t.groupby("cell").block.first().reindex(b.index);assert t.groupby("cell").block.nunique().max()==1
        code=pd.Categorical(gc).codes
    else:code=np.arange(len(b))
    n=code.max()+1;v=X.mean(0);draw=[]
    for _ in range(2000):
        c=rng.multinomial(n,np.repeat(1/n,n))[code];draw.append(np.einsum("i,ijk->jk",c,X)/c.sum())
    D=np.array(draw)
    ret={"cells":len(b),"clusters":int(n),"groups":{},"dry_minus_no_dry":{}}
    for k in [0,1]:
        z={"observed":{y:iv(v[k,cols.index(y)],D[:,k,cols.index(y)]) for y in Y},"models":{},"contrasts":{}}
        for m in ["B","S","I"]:
            z["models"][m]={y:{"mae":iv(v[k,cols.index(m+"_err_"+y)],D[:,k,cols.index(m+"_err_"+y)]),"bias":iv(v[k,cols.index(m+"_bias_"+y)],D[:,k,cols.index(m+"_bias_"+y)])} for y in Y}
        for new,old in [("S","B"),("I","S"),("I","B")]:
            zz={}
            for y in Y:
                i=cols.index(new+"_err_"+y);j=cols.index(old+"_err_"+y);den=v[k,j];bd=D[:,k,j]
                diff=v[k,i]-den;dd=D[:,k,i]-bd
                zz[y]={"mae_difference":iv(diff,dd),"skill":iv(-diff/den if den>0 else np.nan,np.divide(-dd,bd,out=np.full(len(dd),np.nan),where=bd>0))}
            z["contrasts"][new+"_minus_"+old]=zz
        ret["groups"][str(k)]=z
    for y in Y:
        z={}
        for m in ["observed","B","S","I"]:
            i=cols.index(y if m=="observed" else m+"_"+y)
            z[m]=iv(v[1,i]-v[0,i],D[:,1,i]-D[:,0,i])
        ret["dry_minus_no_dry"][y]=z
    return ret
for name,ww in [("strict",w[w.strict]),("near",w[w.near])]:
    counts=ww.groupby(["cell","dry"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    cells=counts.index[(counts>=5).all(axis=1)]
    d=ww[ww.cell.isin(cells)].copy()
    assert d.groupby("cell").block.nunique().max()==1 if len(d) else True
    blocks=sorted(d.block.unique())
    sup={"cells":len(cells),"blocks":len(blocks),"plots":len(d),"groups":{str(k):int(v) for k,v in d.dry.value_counts().items()},"status":"estimated" if len(cells)>=20 and len(blocks)>=8 and min(d.dry.value_counts())>=100 else "descriptive_low_support"}
    result[name]={"support":sup}
    if len(blocks)<2:continue
    pred=[];audits=[]
    for block in blocks:
        d1,t,ret=prep(d,block)
        z,audit=fit(d1,t,.01);pred.append(z);audits.append({"support":ret,"fit_audit":audit})
    z=pd.concat(pred,ignore_index=True)
    assert z["plot"].is_unique and set(z["plot"])==set(d["plot"])
    p=out/(name+"_spatial_predictions.csv.gz");z.to_csv(p,index=False,compression="gzip")
    result[name].update(folds=audits,prediction_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),cell=evaluate(z.copy(),"cell"),block=evaluate(z.copy(),"block"))
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
print("SPATIAL_TRANSPORT_RESULT",json.dumps(result,allow_nan=False),flush=True)
