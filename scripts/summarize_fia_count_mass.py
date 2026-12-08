import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/count_mass_summary");O.mkdir(parents=True,exist_ok=True)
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
    print("COUNT_MASS_RESULT",json.dumps(out),flush=True);raise SystemExit(0)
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
def choose(b,z,d,seed):
    n=len(b);d=int(d)
    assert 0<=d<=n
    if d==0:return np.zeros(NPERM),np.zeros(NPERM),0.,0.,0.
    mu=d*b.mean();ml=d*z.mean()
    var=d*(1-d/n)*b.var(ddof=1) if n>1 else 0.
    if d==n:return np.full(NPERM,b.sum()),np.full(NPERM,z.sum()),mu,ml,var
    r=np.random.default_rng(seed)
    ix=np.argpartition(r.random((NPERM,n)),d-1,axis=1)[:,:d]
    return b[ix].sum(1),z[ix].sum(1),mu,ml,var
mods=["neutral","species"]
num=len(q);pos=pd.Series(np.arange(num),index=q.ordinal)
sim={k:np.zeros((num,NPERM)) for k in mods}
lg={k:np.zeros((num,NPERM)) for k in mods}
means={k:np.zeros(num) for k in mods};meanl={k:np.zeros(num) for k in mods};var={k:np.zeros(num) for k in mods}
rows=[]
for oid,t in trees[trees.ordinal.isin(pos.index)].groupby("ordinal",sort=False):
    j=int(pos.loc[oid]);row=q.iloc[j];dt=float(row["dt"])
    dead=t.fate.eq(1);eligible=t.fate.isin([0,1]);u=t[eligible].copy()
    m=u.mass.to_numpy(float);big=m*(u["size"].to_numpy()==2);d=int(dead.sum())
    assert int(u.fate.eq(1).sum())==d
    actual=t.loc[dead,"mass"].sum()/dt
    assert abs(actual-row.M)<1e-8
    rows.append({"ordinal":int(oid),"death_count":d,"eligible_n":len(u),"death_count_rate":d/dt,"eligible_mass":float(m.sum()),"eligible_large_mass":float(big.sum()),"eligible_large_n":int((u["size"]==2).sum()),"dead_large_n":int((dead&(t["size"]==2)).sum()),"eligible_mean_mass":float(m.mean()) if len(m) else 0.,"dead_mean_mass":float(t.loc[dead,"mass"].mean()) if d else 0.})
    for mode in mods:
        groups=[u] if mode=="neutral" else [x for _,x in u.groupby("species",sort=True)]
        for k,x in enumerate(groups):
            z=x.mass.to_numpy(float);l=z*(x["size"].to_numpy()==2);dn=int(x.fate.eq(1).sum())
            seed=int(hashlib.sha256(("fia-count-mass-v1|"+mode+"|"+str(row.state)+"|"+str(row.state_row)+"|"+str(k)).encode()).hexdigest()[:16],16)
            a,b,mu,ml,v=choose(z,l,dn,seed)
            sim[mode][j]+=a/dt;lg[mode][j]+=b/dt
            means[mode][j]+=mu/dt;meanl[mode][j]+=ml/dt;var[mode][j]+=v/dt**2
        assert (sim[mode][j]>=-1e-10).all() and (lg[mode][j]<=sim[mode][j]+1e-10).all()
        assert (sim[mode][j]<=m.sum()/dt+1e-8).all()
z=pd.DataFrame(rows).set_index("ordinal").reindex(q.ordinal)
assert z.notna().all().all()
for k in z:q[k]=z[k].to_numpy()
q["sim_index"]=np.arange(len(q))
q["dead_large_mass"]=q.M2
assert np.allclose(q.death_count_rate*q.dead_mean_mass,q.M,atol=1e-8)
assert np.allclose(means["neutral"],q.death_count_rate*q.eligible_mean_mass,atol=1e-8)
out["conditional_MC_audit"]={}
for mode in mods:
    err=sim[mode].mean(1)-means[mode];se=np.sqrt(var[mode]/NPERM)
    exact=se<1e-12
    assert np.max(np.abs(err[exact]))<1e-8 if exact.any() else True
    out["conditional_MC_audit"][mode]={"nondeterministic_plots":int((~exact).sum()),"mean_mc_error":float(err.mean()),"max_deterministic_error":float(np.max(np.abs(err[exact]))) if exact.any() else 0.,"standardized_RMS":float(np.sqrt(np.mean((err[~exact]/se[~exact])**2))) if (~exact).any() else None}
# Retain anonymous per-plot count and null moments for reuse; no individual IDs.
q[["ordinal","state","state_row","cell","block","dry","soil_any","strict","near","dt","M","M2","death_count","eligible_n","death_count_rate","eligible_mass","eligible_large_mass","eligible_large_n","dead_large_n","eligible_mean_mass","dead_mean_mass"]].assign(neutral_mean=means["neutral"],neutral_var=var["neutral"],species_mean=means["species"],species_var=var["species"]).to_csv(O/"plot_count_mass.csv.gz",index=False,compression="gzip")
def mat_tail(a):
    # each row simulation, each column plot. Uniform tie allocation at boundary.
    n=a.shape[1];k=.1*n
    rank=int(np.ceil(k))-1
    th=np.partition(a,n-1-rank,axis=1)[:,n-1-rank,None]
    above=a>th;equal=a==th
    w=above.astype(float)+equal*((k-above.sum(1))[:,None]/equal.sum(1)[:,None])
    assert np.allclose(w.sum(1),k)
    return w
def sufficient(a,l):
    w=mat_tail(a)
    return np.stack([a.mean(1),(w*a).mean(1),(w*l).mean(1),a.var(1,ddof=1)],axis=1)
def obs_count(d):
    m=d.M.to_numpy();c=d.death_count_rate.to_numpy();tw=tail_weights(m);cw=tail_weights(c)
    return np.array([m.mean(),(tw*m).mean(),(tw*d.M2).mean(),m.var(ddof=1),c.mean(),np.mean(tw*c),np.mean(cw*c),np.mean(c==0),np.mean(d.eligible_large_n/d.eligible_n.replace(0,np.nan).fillna(1)),np.mean(d.eligible_n),np.mean(d.death_count)])
def obs_metrics(v):
    M,T,L,V,C,TC,CC,Z,LN,E,D=v
    tr=ratio(T,TC);rr=ratio(M-T,C-TC)
    return {"mean_M":M,"tail_M_share":ratio(T,M),"tail_large_share":ratio(L,T),"within_M_var":V,"count_top10_share":ratio(CC,C),"zero_count_fraction":Z,"tail_count_rate":TC/.1,"rest_count_rate":(C-TC)/.9,"tail_mean_dead_mass":tr,"rest_mean_dead_mass":rr,"tail_vs_rest_count_rate_ratio":ratio(TC/.1,(C-TC)/.9),"tail_vs_rest_dead_mass_ratio":ratio(tr,rr),"tail_vs_rest_M_ratio":ratio(T/.1,(M-T)/.9)}
def null_metrics(v):return {"mean_M":v[0],"tail_M_share":ratio(v[1],v[0]),"tail_large_share":ratio(v[2],v[1]),"within_M_var":v[3]}
def ref_range(a):
    a=np.asarray(a);a=a[np.isfinite(a)]
    return {"mean":float(a.mean()) if len(a) else None,"lo":float(np.quantile(a,.025)) if len(a) else None,"hi":float(np.quantile(a,.975)) if len(a) else None,"draws":len(a)}
def panel(d,exp):
    d=d.copy();d["exposed"]=d[exp].astype(int)
    n=d.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    cells=sorted(n.index[(n>=10).all(axis=1)]);d=d[d.cell.isin(cells)]
    blocks=d.groupby("cell").block.first().reindex(cells)
    sup={"cells":len(cells),"blocks":int(blocks.nunique()),"plots":len(d),"groups":{str(k):int(v) for k,v in d.exposed.value_counts().items()},"status":"estimated" if len(cells)>=20 and blocks.nunique()>=10 and min(d.exposed.value_counts())>=100 else "descriptive_low_support"}
    if len(cells)<2:return {"support":sup}
    obs=[];hom=[];mean={k:[] for k in mods};sims={k:[] for k in mods};av={k:[] for k in mods}
    for c in cells:
        oo=[];hh=[];mm={k:[] for k in mods};ss={k:[] for k in mods};aa={k:[] for k in mods}
        for e in [0,1]:
            v=d[(d.cell==c)&(d.exposed==e)];ix=v.sim_index.to_numpy(int)
            oo.append(obs_count(v))
            # deterministic mean-mass loss concentration; large allocation not interpreted.
            mu=means["neutral"][ix]
            hh.append(sufficient(mu[None,:],meanl["neutral"][ix][None,:])[0])
            for mode in mods:
                x=sufficient(sim[mode][ix].T,lg[mode][ix].T)
                mm[mode].append(x.mean(0));ss[mode].append(x)
                vv=np.var(means[mode][ix],ddof=1);dv=np.mean(var[mode][ix])
                aa[mode].append([vv,dv])
        obs.append(oo);hom.append(hh)
        for mode in mods:mean[mode].append(mm[mode]);sims[mode].append(ss[mode]);av[mode].append(aa[mode])
    obs=np.array(obs);hom=np.array(hom)
    mean={k:np.array(v) for k,v in mean.items()};sims={k:np.array(v) for k,v in sims.items()};av={k:np.array(v) for k,v in av.items()}
    # Both observed and null means use the identical cell weights and denominator definitions.
    def calc(w):
        o=np.average(obs,axis=0,weights=w);h=np.average(hom,axis=0,weights=w)
        nm={k:np.average(v,axis=0,weights=w) for k,v in mean.items()}
        vv={k:np.average(v,axis=0,weights=w) for k,v in av.items()}
        rr=[]
        for e in [0,1]:
            a=obs_metrics(o[e]);b=null_metrics(h[e])
            assert np.isclose(a["tail_vs_rest_M_ratio"],a["tail_vs_rest_count_rate_ratio"]*a["tail_vs_rest_dead_mass_ratio"],atol=1e-8)
            a.update(homogeneous_tail_M_share=b["tail_M_share"],homogeneous_within_M_var=b["within_M_var"])
            for mode in mods:
                z=null_metrics(nm[mode][e]);a.update({mode+"_"+k:v for k,v in z.items()})
                for k in ["mean_M","tail_M_share","tail_large_share","within_M_var"]:a[mode+"_excess_"+k]=a[k]-z[k]
                vm,vs=vv[mode][e];a[mode+"_analytic_var"]=vm+vs;a[mode+"_draw_var_share"]=ratio(vs,vm+vs)
                a[mode+"_draw_var"]=vs
            a["neutral_minus_homogeneous_tail"]=a["neutral_tail_M_share"]-b["tail_M_share"]
            rr.append(a)
        return rr
    pt=calc(np.ones(len(cells)));ans={"support":sup,"conditional_simulation":{}}
    for mode in mods:
        m=sims[mode].mean(0)
        ans["conditional_simulation"][mode]={str(e):{k:ref_range([null_metrics(z)[k] for z in m[e]]) for k in ["tail_M_share","tail_large_share","within_M_var","mean_M"]} for e in [0,1]}
    for lab in ["cell","block"]:
        code=np.arange(len(cells)) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1)
        dr=[calc(rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
        ans[lab]={"groups":{str(e):{k:iv(pt[e][k],[x[e][k] for x in dr]) for k in pt[e]} for e in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[x[1][k]-x[0][k] for x in dr]) for k in pt[0]}}
    return ans
for name,d,e in [("strict_gpcc",q[q.strict],"dry"),("near_gpcc",q[q.near],"dry"),("strict_soil",q[q.strict],"soil_any")]:
    out[name]=panel(d,e)
    print("COUNT_MASS_PANEL",name,json.dumps(out[name]["support"]),flush=True)
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("COUNT_MASS_RESULT",json.dumps(out,allow_nan=False),flush=True)
