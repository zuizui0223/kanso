import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/species_dominance_mortality");O.mkdir(parents=True,exist_ok=True)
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

NPERM=399
paths=sorted(Path("build/trees").rglob("*_baseline.csv.gz"))
receipts=[json.loads(p.read_text()) for p in sorted(Path("build/trees").rglob("*_receipt.json"))]
states={r["state"] for r in receipts};expected=set(prior["states"])
out.update(states=sorted(states),missing_states=sorted(expected-states),receipts=receipts)
if states!=expected or len(paths)!=15 or len(receipts)!=15:
    out["status"]="incomplete_source_support"
    (O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
    print("DOMINANCE_MORTALITY_RESULT",json.dumps(out),flush=True);raise SystemExit(0)
raw["state_row"]=raw.groupby("state").cumcount()
raw["ordinal"]=raw.index
q=q.merge(raw[["state","state_row","ordinal"]],on=["state","ordinal"],validate="one_to_one")
tree=[]
for p in paths:
    st=p.name.split("_")[0];rec=next(r for r in receipts if r["state"]==st)
    assert rec["prior_artifact_verified"] and hashlib.sha256(p.read_bytes()).hexdigest()==rec["baseline_sha256"]
    t=pd.read_csv(p,dtype={"species":str})
    assert len(t)==rec["tree_rows"] and t.state_row.nunique()==rec["rows"]
    t["state"]=st;tree.append(t)
trees=pd.concat(tree,ignore_index=True)
trees=trees.merge(raw[["state","state_row","ordinal"]],on=["state","state_row"],validate="many_to_one")
assert set(trees.ordinal)==set(raw.ordinal)
assert (trees.mass>0).all() and trees.fate.isin([0,1,2,3]).all()
a=trees.groupby("ordinal").mass.sum().reindex(raw.ordinal)
assert np.allclose(a,raw.B0,atol=1e-8)
assert np.allclose(trees.groupby("ordinal").size().reindex(raw.ordinal),raw.n0)
for k in [0,1,2]:
    s=trees[trees["size"]==k].groupby("ordinal").mass.sum().reindex(raw.ordinal,fill_value=0)
    assert np.allclose(s,raw["B0"+str(k)],atol=1e-8)
    s=trees[(trees["size"]==k)&(trees.fate==1)].groupby("ordinal").mass.sum().reindex(raw.ordinal,fill_value=0)
    assert np.allclose(s/raw.dt.to_numpy(),raw["M"+str(k)],atol=1e-8)
out["tree_rows"]=len(trees)
out["tree_fates"]={str(k):int(v) for k,v in trees.fate.value_counts().items()}

prev=json.loads(Path("results/fia_count_mass_v1_20261208.json").read_text())
assert hashes==prev["input_file_sha256"]
assert {r["state"]:r["baseline_sha256"] for r in receipts}=={r["state"]:r["baseline_sha256"] for r in prev["receipts"]}
assert len(trees)==prev["tree_rows"]==472802
# Full initial species structure audit (includes unresolved and threshold exits).
sp=trees.groupby(["ordinal","species"],sort=True).mass.sum().reset_index()
sp["share"]=sp.mass/sp.groupby("ordinal").mass.transform("sum")
ent=(-(sp.share*np.log(sp.share))).groupby(sp.ordinal).sum().reindex(raw.ordinal)
assert np.allclose(ent,raw.logdiv,rtol=1e-9,atol=1e-8)
assert np.allclose(sp.groupby("ordinal").size().reindex(raw.ordinal),raw.richness)
# Compact plot records; exact conditional expectation decomposition, no simulations.
# Grouped equivalent of the original plot loop; no changes to conditional estimands.
dt=raw.set_index("ordinal")["dt"]
idx=raw.ordinal.to_numpy()
u=trees[trees.fate.isin([0,1])].copy()
u["dead"]=u.fate.eq(1).astype(int)
u["dead_mass"]=u.mass*u.dead
g=u.groupby("ordinal").agg(n=("mass","size"),d=("dead","sum"),B=("mass","sum"),M=("dead_mass","sum"))
z=g.reindex(idx,fill_value=0).copy()
z["d_rate"]=z.d/dt;z["obs_M"]=z.M/dt
z["M0"]=np.divide((z.d*z.B).to_numpy(float),z.n.to_numpy(float),out=np.zeros(len(z)),where=z.n.to_numpy()>0)/dt
z=z.drop(columns=["B","M"])
for k in [0,1,2]:
    a=u[u["size"]==k].groupby("ordinal").agg(n=("mass","size"),d=("dead","sum")).reindex(idx,fill_value=0)
    z["n"+str(k)]=a.n;z["d"+str(k)]=a.d;z["dr"+str(k)]=a.d/dt
z["dominance"]=sp.groupby("ordinal").share.max().reindex(idx)
z["simpson"]=(sp.share**2).groupby(sp.ordinal).sum().reindex(idx)
a=u.groupby(["ordinal","species"],sort=True).agg(n=("mass","size"),B=("mass","sum"),d=("dead","sum"),M=("dead_mass","sum")).reset_index()
c=u.groupby(["ordinal","species","size"],sort=True).agg(n=("mass","size"),B=("mass","sum"),d=("dead","sum")).reset_index()
a["dt"]=a.ordinal.map(dt);c["dt"]=c.ordinal.map(dt)
a["expected"]=a.d*a.B/a.n/a.dt;c["expected"]=c.d*c.B/c.n/c.dt
z["Ms"]=a.groupby("ordinal").expected.sum().reindex(idx,fill_value=0)
z["Msc"]=c.groupby("ordinal").expected.sum().reindex(idx,fill_value=0)
a["Msc"]=a.set_index(["ordinal","species"]).index.map(c.groupby(["ordinal","species"]).expected.sum())
dom=a.sort_values(["ordinal","B","species"],ascending=[True,False,True]).drop_duplicates("ordinal").set_index("ordinal")
z["dom_M"]=(dom.M/dom.dt).reindex(idx,fill_value=0)
z["dom_M0"]=(z.d*dom.B.reindex(idx,fill_value=0)/z.n.replace(0,np.nan)/dt).fillna(0)
z["dom_Ms"]=dom.expected.reindex(idx,fill_value=0);z["dom_Msc"]=dom.Msc.reindex(idx,fill_value=0)
z["dom_d"]=dom.d.reindex(idx,fill_value=0)
z["dom_d0"]=(z.d*dom.n.reindex(idx,fill_value=0)/z.n.replace(0,np.nan)).fillna(0)
z["dom_eligible_share"]=(dom.B/g.B).reindex(idx,fill_value=0).fillna(0)
z["dom_eligible_n"]=dom.n.reindex(idx,fill_value=0)
z["species_alloc"]=z.Ms-z.M0;z["size_alloc"]=z.Msc-z.Ms;z["within_size_alloc"]=z.obs_M-z.Msc;z["departure"]=z.obs_M-z.M0
z.index.name="ordinal";z=z.reset_index()
pairs=[]
for k,l in [(2,0),(1,0),(2,1)]:
    x=c[c["size"].eq(k)].merge(c[c["size"].eq(l)],on=["ordinal","species"],suffixes=("_a","_b"),validate="one_to_one")
    x["weight"]=x.n_a*x.n_b/(x.n_a+x.n_b)
    x["aw"]=x.weight*100*x.d_a/x.n_a/x.dt_a
    x["bw"]=x.weight*100*x.d_b/x.n_b/x.dt_b
    x=x.groupby("ordinal").agg(aw=("aw","sum"),bw=("bw","sum"),weight=("weight","sum"),n_species=("species","size")).reset_index()
    x["a"]=x.aw/x.weight;x["b"]=x.bw/x.weight;x["pair"]=str(k)+str(l)
    pairs.extend(x[["ordinal","pair","a","b","weight","n_species"]].to_dict("records"))
assert len(z)==len(raw) and z.ordinal.is_unique
assert np.isfinite(z.select_dtypes(include="number")).all().all()
z=z.rename(columns={"n0":"n0_tree"})
q=q.rename(columns={"M0":"M0_size"})
q=q.merge(z,on="ordinal",validate="one_to_one")
assert np.allclose(q.obs_M,q.M,atol=1e-8)
assert np.allclose(q.departure,q.species_alloc+q.size_alloc+q.within_size_alloc,atol=1e-10)
assert np.allclose(q.M-q.M0,q.departure,atol=1e-8)
q["mean_mass"]=q.B0/q.n0
q["large10"]=10*q.B02/q.B0;q["small10"]=10*q.B00/q.B0
q["dom10"]=10*q.dominance
q["unreplaced"]=q.M-q["within"]-q.cross
assert np.allclose(q.unreplaced,q.M-np.minimum(q.A,q.M),atol=1e-8)
# Include anonymous summaries only, no individual coordinates or identifiers.
q[["ordinal","state","state_row","cell","block","strict","near","dry","soil_any","dominance","simpson","n","d","M0","Ms","Msc","species_alloc","size_alloc","within_size_alloc","departure","dom_M","dom_M0","dom_Ms","dom_Msc"]].to_csv(O/"plot_species_mortality.csv.gz",index=False,compression="gzip")
pair=pd.DataFrame(pairs)
out["tree_audit"]={"rows":len(trees),"fates":out["tree_fates"],"species_n":int(trees.species.nunique()),"max_entropy_error":float(np.max(np.abs(ent-raw.logdiv))),"max_decomposition_error":float(np.max(np.abs(q.departure-q.species_alloc-q.size_alloc-q.within_size_alloc)))}
def support(d,k):
    n=d.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=d[d.cell.isin(n.index[(n>=k).all(axis=1)])].copy();n=d.exposed.value_counts()
    s={"plots":len(d),"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"groups":{str(k):int(v) for k,v in n.items()}}
    s["status"]="estimated" if s["cells"]>=20 and s["blocks"]>=10 and len(n)==2 and min(n)>=100 else "descriptive_low_support"
    return d,s
def boot(d,make,derive):
    cells=sorted(d.cell.unique());blocks=d.groupby("cell").block.first().reindex(cells)
    if len(cells)<2:return {"status":"no_support"}
    v=[[make(d[(d.cell==c)&(d.exposed==g)]) for g in [0,1]] for c in cells];keys=list(v[0][0])
    X=np.array([[[z[k] for k in keys] for z in a] for a in v],float)
    def calc(w):
        a=np.average(X,axis=0,weights=w)
        return [derive(dict(zip(keys,t))) for t in a]
    pt=calc(np.ones(len(X)));ret={}
    for lab in ["cell","block"]:
        code=np.arange(len(X)) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1)
        dr=[calc(rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
        ret[lab]={"groups":{str(g):{k:iv(pt[g][k],[a[g][k] for a in dr]) for k in pt[g]} for g in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[a[1][k]-a[0][k] for a in dr]) for k in pt[0]}}
    return ret
def size_counts(d):
    def make(x):
        return {k:float(x[k].mean()) for i in range(3) for k in [("n0_tree" if i==0 else "n"+str(i)),"d"+str(i),"dr"+str(i)]}
    def derive(z):
        ret=dict(z)
        for i in range(3):
            k=str(i);nk="n0_tree" if i==0 else "n"+k;ret["annual"+k]=100*ratio(z["dr"+k],z[nk]);ret["interval"+k]=100*ratio(z["d"+k],z[nk])
        for k,l in [(2,0),(1,0),(2,1)]:ret["annual_diff"+str(k)+str(l)]=ret["annual"+str(k)]-ret["annual"+str(l)]
        return ret
    return boot(d,make,derive)
def matched(d):
    x=d[(d[["n0_tree","n1","n2"]]>0).all(axis=1)].copy()
    x,s=support(x,5)
    if s["cells"]<2:return {"support":s}
    def make(t):
        w=t[["n0_tree","n1","n2"]].min(axis=1)/t.n
        a={str(i):float(np.average(100*t["dr"+str(i)]/t[["n0_tree","n1","n2"][i]],weights=w)) for i in range(3)}
        a["ess"]=float(w.sum()**2/(w*w).sum())
        return a
    def derive(z):
        return {**z,**{"diff"+str(k)+str(l):z[str(k)]-z[str(l)] for k,l in [(2,0),(1,0),(2,1)]}}
    return {"support":s,**boot(x,make,derive)}
def same_species(d):
    ret={}
    for k in ["20","10","21"]:
        x=d[["ordinal","cell","block","exposed"]].merge(pair[pair.pair==k],on="ordinal",validate="one_to_one")
        x,s=support(x,5)
        if s["cells"]<2:ret[k]={"support":s};continue
        def make(t):
            return {"a":float(t.a.mean()),"b":float(t.b.mean()),"aw":float((t.a*t.weight).mean()),"bw":float((t.b*t.weight).mean()),"w":float(t.weight.mean()),"paired_species":float(t.n_species.mean())}
        def derive(z):
            return {"a":z["a"],"b":z["b"],"diff":z["a"]-z["b"],"weighted_a":ratio(z["aw"],z["w"]),"weighted_b":ratio(z["bw"],z["w"]),"weighted_diff":ratio(z["aw"]-z["bw"],z["w"]),"paired_species":z["paired_species"]}
        ret[k]={"support":s,**boot(x,make,derive)}
    return ret
# Avoid collision with original plot n0: tree n0 assigned before merge.
def budget(d):
    keys=["M","M0","Ms","Msc","species_alloc","size_alloc","within_size_alloc","departure","dom_M","dom_M0","dom_Ms","dom_Msc","dom_d","dom_d0","d","dominance","simpson","dom_eligible_share","d_rate","H","N","unreplaced","loss"]
    def make(x):
        a={k:float(x[k].mean()) for k in keys}
        for k in ["M","M0","Ms","Msc","species_alloc","size_alloc","within_size_alloc","departure","dom_M"]:
            w=x["tail"].to_numpy();a["tail_"+k]=float(np.mean(w*x[k]))
        return a
    def derive(z):
        a=dict(z)
        for k in ["species_alloc","size_alloc","within_size_alloc","departure"]:a[k+"_pct_M0"]=100*ratio(z[k],z["M0"])
        for k,m in [("dom_M","M"),("dom_M0","M0"),("dom_Ms","Ms"),("dom_Msc","Msc")]:
            a[k+"_share"]=100*ratio(z[k],z[m])
        a["dom_abs_excess"]=z["dom_M"]-z["dom_M0"];a["dom_share_excess"]=a["dom_M_share"]-a["dom_M0_share"]
        a["dom_d_share"]=100*ratio(z["dom_d"],z["d"]);a["dom_d0_share"]=100*ratio(z["dom_d0"],z["d"])
        a["dom_count_share_excess"]=a["dom_d_share"]-a["dom_d0_share"]
        for k in ["M","M0","Ms","Msc","species_alloc","size_alloc","within_size_alloc","departure","dom_M"]:
            a["tail_mean_"+k]=z["tail_"+k]/.1;a["rest_mean_"+k]=(z[k]-z["tail_"+k])/.9
        return a
    return boot(d,make,derive)
def assoc(d,predictor):
    ys=["M","H","N","unreplaced","departure","species_alloc","size_alloc","within_size_alloc","d_rate","M0","tail","loss"]
    controls=["logB","logn","small10","large10","year","year2","dt","precip_frac","soil_frac","vpd_frac","soil_z","vpd_z","exposed"]
    x=d.copy();x["interaction"]=x[predictor]*x.exposed
    terms=controls+[predictor,"interaction"]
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
        info["status"]="estimated";info["effects"]={}
        for n,b,dr in [("unexposed",B[-2],D[:,-2]),("exposed",B[-2]+B[-1],D[:,-2]+D[:,-1]),("interaction",B[-1],D[:,-1])]:
            info["effects"][n]={k:iv(b[i],dr[:,i]) for i,k in enumerate(ys)}
        ret[lab]=info
    return ret
def median(d):
    x=d.copy();med=x.groupby(["cell","exposed"]).dominance.transform("median");x["high"]=(x.dominance>=med).astype(int)
    n=x.groupby(["cell","exposed","high"]).size().unstack(["exposed","high"]).reindex(columns=pd.MultiIndex.from_product([[0,1],[0,1]])).fillna(0)
    x=x[x.cell.isin(n.index[(n>=5).all(axis=1)])]
    if not len(x):return {"status":"no_support"}
    keys=["dominance","M","M0","Ms","departure","H","N","loss","d_rate","unreplaced"]
    a=x.groupby(["cell","exposed","high"])[keys].mean().groupby(["exposed","high"]).mean()
    return {"status":"descriptive","cells":int(x.cell.nunique()),"blocks":int(x.block.nunique()),"plots":len(x),"means":{str(k):dict(v) for k,v in a.iterrows()}}
# The original n0 is number of all initial adults, not eligible small count.
for name,sub,exp in [("strict_gpcc",q[q.strict],"dry"),("near_gpcc",q[q.near],"dry"),("strict_soil",q[q.strict],"soil_any")]:
    sub=sub.copy();sub["exposed"]=sub[exp].astype(int);d,s=support(sub,10);out[name]={"support":s}
    print("DOMINANCE_SUPPORT",name,json.dumps(s),flush=True)
    if s["cells"]<2:continue
    d["tail"]=0.
    for _,x in d.groupby(["cell","exposed"]):d.loc[x.index,"tail"]=tail_weights(x.M.to_numpy())
    assert np.allclose(d.groupby(["cell","exposed"])["tail"].mean(),.1)
    out[name].update(size_counts=size_counts(d),matched_sizes=matched(d),same_species=same_species(d),budget=budget(d),dominance=assoc(d,"dom10"),diversity=assoc(d,"logdiv"),median=median(d))
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("DOMINANCE_MORTALITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
