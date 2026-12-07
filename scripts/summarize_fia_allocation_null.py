import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
root=Path("build/merged");out=Path("build/allocation_summary");out.mkdir(parents=True,exist_ok=True)
prior=json.loads(Path("results/fia_size_species_complete_v1_20261207.json").read_text())
files=sorted(root.rglob("*_null.csv.gz"));receipts=[json.loads(p.read_text()) for p in sorted(root.rglob("*_receipt.json"))]
expected=set(prior["states"]);states={x["state"] for x in receipts}
result={"receipts":receipts,"states":sorted(states),"missing_states":sorted(expected-states),"files":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},"new_sealed_284b_endpoints":0}
if not files:
    result["status"]="no_data"
    (out/"result.json").write_text(json.dumps(result,indent=2));print("ALLOCATION_NULL_RESULT",json.dumps(result));raise SystemExit(0)
assert len(receipts)==len(states)==len(files) and states<=expected
q=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
assert set(q.state)==states
for a in receipts:
    d=q[q.state==a["state"]];assert len(d)==a["rows"] and int(d.strict.sum())==a["strict"] and int(d.near.sum())==a["near"] and a["prior_artifact_verified"]
result["total_rows"]=len(q);result["status"]="complete" if states==expected else "incomplete_descriptive_only"
if states==expected:assert len(q)==17455 and q.strict.sum()==13645 and q.near.sum()==15861
rng=np.random.default_rng(20261207)
MODES=["fine","coarse","proportional"]
def iv(p,b):
    d=np.asarray(b);d=d[np.isfinite(d)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(d,.025)) if len(d)>=1900 else None,"hi":float(np.quantile(d,.975)) if len(d)>=1900 else None,"valid_draws":len(d)}
def make_weights(d):
    s=d.groupby(["cell","dry"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=d[d.cell.isin(s.index[(s>=5).all(axis=1)])].copy()
    if len(d):d["w"]=1/d.groupby(["cell","dry"]).dry.transform("size")
    return d
def analyze(d,mode,cluster="cell"):
    if not len(d):return {"status":"no_support"}
    d=d.copy();d["expected"]=d[mode+"_X0"];d["delta"]=d[mode+"_delta"]
    d["mobile"]=d[mode+"_mobile_gain"];d["informative"]=d[mode+"_informative"]
    d["Minfo"]=d.M*d.informative;d["MCvar"]=d[mode+"_var"]/499
    cols=["M","A","cross","within","expected","delta","mobile","informative","Minfo"]
    b=d.groupby(["cell","dry"])[cols].mean().unstack()
    cellids=b.index;X=np.stack([b.xs(k,level="dry",axis=1)[cols].to_numpy() for k in [0,1]],axis=1)
    assert np.allclose(X[:,:,2]-X[:,:,4],X[:,:,5],atol=1e-8)
    v=X.mean(0);cg=d.groupby("cell").block.first().reindex(cellids)
    assert d.groupby("cell").block.nunique().max()==1
    codes=pd.Categorical(cg if cluster=="block" else cellids).codes;n=codes.max()+1
    bs=[]
    for _ in range(2000):
        counts=rng.multinomial(n,np.repeat(1/n,n));w=counts[codes]
        bs.append(np.einsum("i,ijk->jk",w,X)/w.sum())
    bs=np.array(bs)
    def ratio(a,b):return np.divide(a,b,out=np.full(np.shape(a),np.nan),where=b>0)
    metrics={"X_obs_over_M":(ratio(v[:,2],v[:,0]),ratio(bs[:,:,2],bs[:,:,0])),"X_null_over_M":(ratio(v[:,4],v[:,0]),ratio(bs[:,:,4],bs[:,:,0])),"excess_over_M":(ratio(v[:,5],v[:,0]),ratio(bs[:,:,5],bs[:,:,0])),"informative_mortality_share":(ratio(v[:,8],v[:,0]),ratio(bs[:,:,8],bs[:,:,0])),"mobile_gain_share":(ratio(v[:,6],v[:,1]),ratio(bs[:,:,6],bs[:,:,1]))}
    ret={"cells":len(b),"clusters":int(n),"plots":len(d),"group_n":{str(k):int(v) for k,v in d.dry.value_counts().items()},"groups":{},"difference":{}}
    for k in [0,1]:
        a=d[d.dry==k];se=np.sqrt(np.sum((a.w/len(b))**2*a.MCvar))
        ret["groups"][str(k)]={**{c:iv(v[k,i],bs[:,k,i]) for i,c in enumerate(cols)},**{c:iv(p[k],draw[:,k]) for c,(p,draw) in metrics.items()},"conditional_MC_se_mass":float(se),"conditional_MC_se_ratio":float(se/v[k,0]) if v[k,0]>0 else None}
    ret["difference"]={**{c:iv(v[1,i]-v[0,i],bs[:,1,i]-bs[:,0,i]) for i,c in enumerate(cols)},**{c:iv(p[1]-p[0],draw[:,1]-draw[:,0]) for c,(p,draw) in metrics.items()}}
    ret["support"]="estimated" if len(b)>=20 and min(d.dry.value_counts())>=100 and result["status"]=="complete" else "descriptive_low_or_incomplete_support"
    ret["informative_gate"]=bool(metrics["informative_mortality_share"][0][1]>=.20) if mode!="proportional" else None
    if len(b)>1:
        loo=(X.sum(0)[None,:,:]-X)/(len(b)-1);p=ratio(loo[:,:,5],loo[:,:,0]);ret["loo_excess_dry_range"]=[float(p[:,1].min()),float(p[:,1].max())];ret["loo_excess_dry_minus_no_range"]=[float((p[:,1]-p[:,0]).min()),float((p[:,1]-p[:,0]).max())]
    return ret
def diversity(d,mode,cluster="cell"):
    if not len(d):return {"status":"no_support"}
    d=d.copy();d["expected"]=d[mode+"_X0"];d["delta"]=d[mode+"_delta"]
    d["div"]=d.logdiv-np.log(2);d["dry_div"]=d.dry*d["div"];d["logB"]=np.log(d.B0);d["logn"]=np.log(d.n0);d["year"]=(d.y0-2010)/10;d["year2"]=d.year**2
    terms=["dry","div","dry_div","logB","logn","large_share","year","year2","dt"];ys=["cross","expected","delta"]
    mat=d[terms+ys].to_numpy(float);w=d.w.to_numpy(float)/2;cc=pd.Categorical(d.cell);codes=cc.codes
    mu=np.zeros((len(cc.categories),mat.shape[1]));np.add.at(mu,codes,mat*w[:,None]);mu/=np.bincount(codes,weights=w)[:,None];mat-=mu[codes]
    a=mat[:,:len(terms)];y=mat[:,len(terms):];gc=pd.Categorical(d[cluster]);xx=[];xy=[]
    for k in range(len(gc.categories)):
        m=gc.codes==k;xx.append((a[m].T*w[m])@a[m]);xy.append((a[m].T*w[m])@y[m])
    xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0)
    rank=int(np.linalg.matrix_rank(S));z={"rank":rank,"parameters":len(terms),"clusters":len(xx)}
    if rank<len(terms):return z
    B=np.linalg.solve(S,T);D=np.full((2000,len(terms),len(ys)),np.nan)
    for k in range(2000):
        m=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));s=np.einsum("i,ijk->jk",m,xx)
        if np.linalg.matrix_rank(s)==len(terms):D[k]=np.linalg.solve(s,np.einsum("i,ijk->jk",m,xy))
    assert np.allclose(B[:,0]-B[:,1],B[:,2],atol=1e-9)
    z["interaction"]={c:iv(B[2,i],D[:,2,i]) for i,c in enumerate(ys)};z["diversity_dry"]={c:iv(B[1,i]+B[2,i],D[:,1,i]+D[:,2,i]) for i,c in enumerate(ys)}
    return z
for name,subset in [("strict",q[q.strict]),("near",q[q.near])]:
    d=make_weights(subset)
    result[name]={"modes":{m:analyze(d,m) for m in MODES},"diversity":{m:diversity(d,m) for m in MODES},"fine_block":analyze(d,"fine","block"),"fine_diversity_block":diversity(d,"fine","block")}
    if result["status"]=="complete":
        assert len(d)==prior[name]["plots"] and d.cell.nunique()==prior[name]["cells"]
        assert np.isclose(result[name]["modes"]["fine"]["groups"]["1"]["X_obs_over_M"]["estimate"],prior[name]["groups"]["1"]["cross_over_M"]["estimate"],atol=1e-10)
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
print("ALLOCATION_NULL_RESULT",json.dumps(result,allow_nan=False),flush=True)
