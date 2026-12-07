import json
from pathlib import Path
import numpy as np,pandas as pd
root=Path("build/merged");out=Path("build/size_species_summary");out.mkdir(parents=True,exist_ok=True)
files=sorted(root.rglob("*_plots.csv.gz"));receipts=[json.loads(p.read_text()) for p in sorted(root.rglob("*_receipt.json"))]
result={"receipts":receipts,"files":[p.name for p in files],"new_sealed_284b_endpoints":0}
if not files:raise RuntimeError("no regional output")
q=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
result["states"]=sorted(q.state.unique().tolist());result["total_rows"]=len(q)
if __import__("os").environ.get("REQUIRE_ALL_15")=="1":
    assert sorted(p.name for p in files)==sorted([r+"_plots.csv.gz" for r in ["northeast","appalachia","great_lakes","central_hardwoods","southern_uplands"]])
    assert result["states"]==sorted(["ME","NH","VT","PA","WV","VA","MI","WI","MN","OH","IN","IL","KY","TN","NC"])
    audit=[a for rec in receipts for a in rec["audits"]]
    assert len(audit)==15 and len({a["state"] for a in audit})==15 and all("error" not in a for a in audit)
    for a in audit:
        d=q[q.state==a["state"]]
        assert len(d)==a["adult_pairs"] and int(d.strict.sum())==a["strict"] and int(d.near.sum())==a["near"]
    result["artifact_sources"]={"appalachia":{"run":47738434721,"artifact":16024841947},"northeast":{"run":47738618722,"artifact":16024609969},"central_hardwoods":{"run":47738618722,"artifact":16024739613},"great_lakes":{"run":47738618722,"artifact":16024488561},"southern_uplands":{"run":47738618722,"artifact":16024389596}}
    result["input_file_sha256"]={p.name:__import__("hashlib").sha256(p.read_bytes()).hexdigest() for p in files}
    result["audit_totals"]={k:sum(a[k] for a in audit) for k in ["full_area_pairs","adult_pairs","strict","near","baseline_adults","matched_adult_survivors","explicit_adult_deaths","confirmed_entries","unresolved_baseline_adults","unresolved_final_adults"]}
    assert np.allclose(q.N,q.G+q.R-q.M-q.Q+q.U1-q.U0,atol=1e-8)
    assert np.allclose(q.M,q.within+q.cross+q.unreplaced,atol=1e-8)
    assert np.allclose(q.A,q.A0+q.A1+q.A2,atol=1e-8)
    assert np.allclose(q.M,q.M0+q.M1+q.M2,atol=1e-8)
    result["accounting_max_error"]={"net":float((q.N-q.G-q.R+q.M+q.Q-q.U1+q.U0).abs().max()),"mortality":float((q.M-q.within-q.cross-q.unreplaced).abs().max())}
cols=["G","R","M","N","Q","A","shrink","U0","U1","within","cross","unreplaced","small_large","A0","A1","A2","M0","M1","M2","G0","G1","G2","R0","R1","R2"]
rng=np.random.default_rng(20261207)
def iv(p,b):
    d=np.asarray(b);d=d[np.isfinite(d)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(d,.025)) if len(d)>=1900 else None,"hi":float(np.quantile(d,.975)) if len(d)>=1900 else None}
def calc(d):
    s=d.groupby(["cell","dry"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=d[d.cell.isin(s.index[(s>=5).all(axis=1)])].copy()
    if not len(d):return {"status":"no_common_support"}
    b=d.groupby(["cell","dry"])[cols].mean().unstack()
    X=np.stack([b.xs(k,level="dry",axis=1)[cols].to_numpy() for k in [0,1]],axis=1)
    v=X.mean(0);bs=X[rng.integers(len(X),size=(2000,len(X)))].mean(1)
    def ratio(a,b):return np.divide(a,b,out=np.full(np.shape(a),np.nan),where=b>0)
    metrics=["within","cross","unreplaced","small_large","M0","M1","M2"]
    pairs={k:ratio(v[:,cols.index(k)],v[:,2]) for k in metrics}
    bpair={k:ratio(bs[:,:,cols.index(k)],bs[:,:,2]) for k in metrics}
    pairs["offset"]=pairs["within"]+pairs["cross"];bpair["offset"]=bpair["within"]+bpair["cross"]
    ret={"cells":len(b),"plots":len(d),"group_n":{str(k):int(v) for k,v in d.dry.value_counts().items()},"status":"estimated" if len(b)>=20 and min(d.dry.value_counts())>=100 else "descriptive_low_support","groups":{},"difference":{}}
    for k in [0,1]:
        ret["groups"][str(k)]={**{c:iv(v[k,i],bs[:,k,i]) for i,c in enumerate(cols)},**{m+"_over_M":iv(p[k],bpair[m][:,k]) for m,p in pairs.items()}}
    ret["difference"]={**{c:iv(v[1,i]-v[0,i],bs[:,1,i]-bs[:,0,i]) for i,c in enumerate(cols)},**{m+"_over_M":iv(p[1]-p[0],bpair[m][:,1]-bpair[m][:,0]) for m,p in pairs.items()}}
    # diversity interaction conditional on initial stand state
    d["div"]=d.logdiv-np.log(2);d["dry_div"]=d.dry*d["div"];d["logB"]=np.log(d.B0);d["logn"]=np.log(d.n0);d["year"]=(d.y0-2010)/10;d["year2"]=d.year**2
    d["weight"]=1/d.groupby(["cell","dry"]).dry.transform("size")/2
    terms=["dry","div","dry_div","logB","logn","large_share","year","year2","dt"]
    ys=["G","R","M","N","within","cross","unreplaced"]
    mat=d[terms+ys].to_numpy(float);w=d.weight.to_numpy(float);cc=pd.Categorical(d.cell);codes=cc.codes
    mu=np.zeros((len(cc.categories),mat.shape[1]));np.add.at(mu,codes,mat*w[:,None]);mu/=np.bincount(codes,weights=w)[:,None]
    mat-=mu[codes];a=mat[:,:len(terms)];y=mat[:,len(terms):]
    ret["diversity"]={}
    for cl in ["cell","block"]:
        gc=pd.Categorical(d[cl]);xx=[];xy=[]
        for k in range(len(gc.categories)):
            m=gc.codes==k;xx.append((a[m].T*w[m])@a[m]);xy.append((a[m].T*w[m])@y[m])
        xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0)
        rank=int(np.linalg.matrix_rank(S));z={"rank":rank,"parameters":len(terms),"clusters":len(xx)}
        if rank==len(terms):
            B=np.linalg.solve(S,T);D=np.full((2000,len(terms),len(ys)),np.nan)
            for k in range(2000):
                m=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));s=np.einsum("i,ijk->jk",m,xx)
                if np.linalg.matrix_rank(s)==len(terms):D[k]=np.linalg.solve(s,np.einsum("i,ijk->jk",m,xy))
            z["interaction"]={c:iv(B[2,i],D[:,2,i]) for i,c in enumerate(ys)}
            z["diversity_dry"]={c:iv(B[1,i]+B[2,i],D[:,1,i]+D[:,2,i]) for i,c in enumerate(ys)}
            z["dry_at_div2"]={c:iv(B[0,i],D[:,0,i]) for i,c in enumerate(ys)}
        ret["diversity"][cl]=z
    return ret
result["strict"]=calc(q[q.strict]);result["near"]=calc(q[q.near])
groups={"northeast":["ME","NH","VT"],"appalachia":["PA","WV","VA"],"great_lakes":["MI","WI","MN"],"central_hardwoods":["OH","IN","IL"],"southern_uplands":["KY","TN","NC"]}
result["regions"]={k:calc(q[q.strict&q.state.isin(v)]) for k,v in groups.items()}
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
print("SIZE_SPECIES_RESULT",json.dumps(result,allow_nan=False),flush=True)
