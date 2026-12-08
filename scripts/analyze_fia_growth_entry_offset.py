import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/growth_entry_offset");O.mkdir(parents=True,exist_ok=True)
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


prev=json.loads(Path("results/fia_count_mass_v1_20261208.json").read_text())
assert hashes==prev["input_file_sha256"]
q["P"]=q.A-q.R
assert (q[["P","R","M","shrink"]]>=-1e-8).all().all()
assert np.allclose(q.P-q.shrink,q.G,atol=1e-8)
q["O"]=np.minimum(q.A,q.M);q["unoffset"]=q.M-q.O
assert np.allclose(q.O,q["within"]+q.cross,atol=1e-8)
assert np.allclose(q.unoffset,q.unreplaced,atol=1e-8)
q["P_first"]=np.minimum(q.P,q.M);q["R_first"]=np.minimum(q.R,q.M)
q["R_marg"]=q.O-q.P_first;q["P_marg"]=q.O-q.R_first
q["R_sh"]=(q.R_first+q.R_marg)/2;q["P_sh"]=q.O-q.R_sh
for k in ["P_first","R_first","R_marg","P_marg","R_sh","P_sh","unoffset"]:
    assert (q[k]>=-1e-8).all(),k
assert np.allclose(q.P_sh,(q.P_first+q.P_marg)/2,atol=1e-8)
assert (q.R_marg<=q.R_sh+1e-8).all() and (q.R_sh<=q.R_first+1e-8).all()
assert (q.P_sh<=q.P+1e-8).all() and (q.R_sh<=q.R+1e-8).all()
assert np.allclose(q.P_sh+q.R_sh+q.unoffset,q.M,atol=1e-8)
q["gain_excess"]=q.A-q.O
q["R_excess"]=q.R-q.R_marg
q["coverage"]=np.divide(q.O.to_numpy(float),q.M.to_numpy(float),out=np.zeros(len(q)),where=q.M.to_numpy()>0)
q["mortality_positive"]=(q.M>0).astype(int)
q["fully_covered"]=((q.M>0)&(q.A>=q.M-1e-10)).astype(int)
q["growth_covers"]=((q.M>0)&(q.P>=q.M-1e-10)).astype(int)
q["entry_decisive"]=((q.M>0)&(q.P<q.M-1e-10)&(q.A>=q.M-1e-10)).astype(int)
q["entry_only_cover"]=((q.M>0)&(q.R>=q.M-1e-10)).astype(int)
out["identity_audit"]={"P_minus_shrink_G":float(np.max(np.abs(q.P-q.shrink-q.G))),"offset_vs_prior":float(np.max(np.abs(q.O-q["within"]-q.cross))),"shapley":float(np.max(np.abs(q.P_sh+q.R_sh+q.unoffset-q.M))),"plot_rows":len(q)}
K=["P","R","A","M","G","H","N","Q","U","shrink","O","unoffset","P_first","R_first","R_marg","P_marg","R_sh","P_sh","gain_excess","R_excess","within","cross","mortality_positive","fully_covered","growth_covers","entry_decisive","entry_only_cover","coverage","loss"]
def support(d):
    n=d.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=d[d.cell.isin(n.index[(n>=10).all(axis=1)])].copy();n=d.exposed.value_counts()
    s={"plots":len(d),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"groups":{str(k):int(v) for k,v in n.items()}}
    s["status"]="estimated" if s["cells"]>=20 and s["blocks"]>=10 and len(n)==2 and min(n)>=100 else "descriptive_low_support"
    return d,s
def metrics(z):
    a=dict(z)
    for k in ["P","R","A","G","O","unoffset","P_first","R_first","R_marg","P_marg","R_sh","P_sh","within","cross"]:
        a[k+"_over_M"]=100*ratio(z[k],z["M"])
    for k in ["P_sh","R_sh","R_marg","R_first","within","cross"]:
        a[k+"_over_O"]=100*ratio(z[k],z["O"])
    for k in ["fully_covered","growth_covers","entry_decisive","entry_only_cover","coverage"]:
        a[k+"_among_positive"]=100*ratio(z[k],z["mortality_positive"])
    a["R_marg_over_R"]=100*ratio(z["R_marg"],z["R"])
    a["R_sh_over_R"]=100*ratio(z["R_sh"],z["R"])
    a["P_sh_over_P"]=100*ratio(z["P_sh"],z["P"])
    if "cell_cap" in z:
        cellcap=z["cell_cap"];allcap=min(z["A"],z["M"])
        a.update(all_cap=allcap,within_cell_pooling_gap=cellcap-z["O"],between_cell_pooling_gap=allcap-cellcap,unoffset_pooled=z["M"]-allcap)
        assert min(a["within_cell_pooling_gap"],a["between_cell_pooling_gap"],a["unoffset_pooled"])>=-1e-8
        for k in ["cell_cap","all_cap","within_cell_pooling_gap","between_cell_pooling_gap","unoffset_pooled"]:a[k+"_over_M"]=100*ratio(a[k],z["M"])
        assert abs(a["P_sh"]+a["R_sh"]+a["within_cell_pooling_gap"]+a["between_cell_pooling_gap"]+a["unoffset_pooled"]-z["M"])<1e-8
    return a
def summary(d,with_tail=False):
    cells=sorted(d.cell.unique());blocks=d.groupby("cell").block.first().reindex(cells)
    if len(cells)<2:return {"status":"no_support"},[]
    rows=[];vectors=[]
    keys=K+([] if with_tail else ["cell_cap"])
    for c in cells:
        rr=[]
        for e in [0,1]:
            t=d[(d.cell==c)&(d.exposed==e)]
            vals=t[K].to_numpy(float)
            if with_tail:
                w=tail_weights(t.M.to_numpy())
                zz=[np.average(vals,axis=0,weights=w),np.average(vals,axis=0,weights=1-w)]
            else:
                z=vals.mean(0);zz=[np.r_[z,min(z[K.index("A")],z[K.index("M")])]]
            rr.append(zz)
            if not with_tail:
                a=metrics(dict(zip(keys,zz[0])))
                rows.append({"cell":c,"block":str(blocks[c]),"exposed":e,"plots":len(t),**a})
        vectors.append(rr)
    X=np.asarray(vectors)
    def calc(w):
        a=np.average(X,axis=0,weights=w)
        return [[metrics(dict(zip(keys,z))) for z in b] for b in a]
    pt=calc(np.ones(len(X)));ret={}
    for lab in ["cell","block"]:
        code=np.arange(len(X)) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1)
        dr=[calc(rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
        ans={}
        for i,part in enumerate(["tail","rest"] if with_tail else ["all"]):
            ans[part]={"groups":{str(g):{k:iv(pt[g][i][k],[a[g][i][k] for a in dr]) for k in pt[g][i]} for g in [0,1]},"difference":{k:iv(pt[1][i][k]-pt[0][i][k],[a[1][i][k]-a[0][i][k] for a in dr]) for k in pt[0][i]}}
        if with_tail:
            ans["tail_minus_rest"]={str(g):{k:iv(pt[g][0][k]-pt[g][1][k],[a[g][0][k]-a[g][1][k] for a in dr]) for k in pt[g][0]} for g in [0,1]}
        ret[lab]=ans
    return ret,rows
def assoc(d):
    ys=["P","R","P_sh","R_sh","R_marg","O","unoffset","within","cross","N","M"]
    terms=["logB","logn","large_share","year","year2","dt","precip_frac","soil_frac","vpd_frac","soil_z","vpd_z","exposed","logdiv","div_x"]
    x=d.copy();x["div_x"]=x.logdiv*x.exposed
    a=x[terms+ys].to_numpy(float);w=1/x.groupby(["cell","exposed"]).exposed.transform("size").to_numpy(float)/2
    gc=pd.Categorical(x.cell);code=gc.codes;mu=np.zeros((len(gc.categories),a.shape[1]))
    np.add.at(mu,code,a*w[:,None]);mu/=np.bincount(code,weights=w)[:,None];a=a-mu[code]
    X=a[:,:len(terms)];Y=a[:,len(terms):];ret={}
    for lab in ["cell","block"]:
        gc=pd.Categorical(x[lab]);xx=[];xy=[]
        for k in range(len(gc.categories)):
            m=gc.codes==k;xx.append((X[m].T*w[m])@X[m]);xy.append((X[m].T*w[m])@Y[m])
        xx=np.array(xx);xy=np.array(xy);S=xx.sum(0);T=xy.sum(0);p=len(terms);rank=int(np.linalg.matrix_rank(S))
        info={"rank":rank,"parameters":p,"clusters":len(xx),"condition":float(np.linalg.cond(S)) if rank==p else None}
        if rank<p:ret[lab]={**info,"status":"rank_deficient"};continue
        B=np.linalg.solve(S,T);D=np.full((2000,p,len(ys)),np.nan)
        for k in range(2000):
            c=rng.multinomial(len(xx),np.repeat(1/len(xx),len(xx)));ss=np.einsum("i,ijk->jk",c,xx)
            if np.linalg.matrix_rank(ss)==p:D[k]=np.linalg.solve(ss,np.einsum("i,ijk->jk",c,xy))
        assert np.allclose(B[:,ys.index("P_sh")]+B[:,ys.index("R_sh")],B[:,ys.index("O")],atol=1e-8)
        info["status"]="estimated";info["effects"]={}
        for n,b,dr in [("unexposed",B[-2],D[:,-2]),("exposed",B[-2]+B[-1],D[:,-2]+D[:,-1]),("interaction",B[-1],D[:,-1])]:
            info["effects"][n]={k:iv(b[i],dr[:,i]) for i,k in enumerate(ys)}
        ret[lab]=info
    return ret
q[["ordinal","state","cell","block","strict","near","dry","soil_any","P","R","M","O","unoffset","P_sh","R_sh","R_first","R_marg","within","cross"]].to_csv(O/"plot_growth_entry_offset.csv.gz",index=False,compression="gzip")
for name,sub,exp in [("strict_gpcc",q[q.strict],"dry"),("near_gpcc",q[q.near],"dry"),("strict_soil",q[q.strict],"soil_any")]:
    sub=sub.copy();sub["exposed"]=sub[exp].astype(int);d,s=support(sub)
    out[name]={"support":s}
    print("OFFSET_SUPPORT",name,json.dumps(s),flush=True)
    if s["cells"]<2:continue
    a,rows=summary(d);tail,_=summary(d,True)
    pd.DataFrame(rows).to_csv(O/(name+"_cells.csv"),index=False)
    out[name].update(budget=a,tail=tail,diversity=assoc(d))
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("GROWTH_ENTRY_OFFSET_RESULT",json.dumps(out,allow_nan=False),flush=True)
