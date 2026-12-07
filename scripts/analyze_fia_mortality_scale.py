import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/mortality_scale");O.mkdir(parents=True,exist_ok=True)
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
def concentration(d):
    m=d.M.to_numpy();a=d.A.to_numpy();n=d.N.to_numpy();w=tail_weights(m);v=tail_weights(a)
    dev=(m-m.mean())**2;neg=np.maximum(-n,0)
    r={"M":m.mean(),"A":a.mean(),"M_top":np.mean(w*m),"A_top":np.mean(v*a),"Mvar":dev.mean(),"Mvar_top":np.mean(w*dev),"negative_N":neg.mean(),"negative_N_top":np.mean(w*neg),"loss_top":np.mean(w*(n<0)),"loss_rest":np.mean((1-w)*(n<0)),"zero_mortality":np.mean(m==0)}
    for k in ["M0","M1","M2"]:
        x=d[k].to_numpy();r[k+"_top"]=np.mean(w*x);r[k+"_rest"]=np.mean((1-w)*x)
    return r
def derived(z):
    d={"mortality_top10_share":ratio(z["M_top"],z["M"]),"addition_top10_share":ratio(z["A_top"],z["A"]),"mortality_variance_top10_share":ratio(z["Mvar_top"],z["Mvar"]),"net_loss_mass_top10_share":ratio(z["negative_N_top"],z["negative_N"]),"loss_frequency_tail":z["loss_top"]/.1,"loss_frequency_rest":z["loss_rest"]/.9,"zero_mortality":z["zero_mortality"],"mean_M":z["M"],"mean_A":z["A"],"tail_mortality_mass":z["M_top"],"rest_mortality_mass":z["M"]-z["M_top"]}
    d["concentration_difference"]=d["mortality_top10_share"]-d["addition_top10_share"]
    for k in ["M0","M1","M2"]:
        d[k+"_share_tail"]=ratio(z[k+"_top"],z["M_top"]);d[k+"_share_rest"]=ratio(z[k+"_rest"],z["M"]-z["M_top"])
    return d
def pack(d,exposure):
    d=d.copy();d["exposed"]=d[exposure].astype(int)
    counts=d.groupby(["cell","exposed"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    cells=sorted(counts.index[(counts>=10).all(axis=1)])
    d=d[d.cell.isin(cells)].copy()
    if not len(cells):return None,{"status":"no_support"}
    d["hash"]=d.ordinal.map(lambda x:hashlib.sha256(("fia-mortality-scale-v1|"+str(x)).encode()).hexdigest())
    d=d.sort_values(["cell","exposed","hash","ordinal"]);d["half"]=d.groupby(["cell","exposed"]).cumcount()%2
    assert d.groupby(["cell","exposed","half"]).size().min()>=5
    assert not set(d.loc[d.half==0,"ordinal"])&set(d.loc[d.half==1,"ordinal"])
    blocks=d.groupby("cell").block.first().reindex(cells)
    assert d.groupby("cell").block.nunique().max()==1
    meta={"cells":len(cells),"blocks":int(blocks.nunique()),"plots":len(d),"group_n":{str(k):int(v) for k,v in d.exposed.value_counts().items()},"min_half_n":int(d.groupby(["cell","exposed","half"]).size().min())}
    meta["status"]="estimated" if len(cells)>=20 and blocks.nunique()>=10 and min(d.exposed.value_counts())>=100 else "descriptive_low_support"
    within=[];between=[];tails=[]
    for k in cells:
        ww=[];bb=[];tt=[]
        for g in [0,1]:
            x=d[(d.cell==k)&(d.exposed==g)]
            a=x[["H","M","N_id"]].to_numpy()
            s=np.cov(a,rowvar=False,ddof=1)
            assert np.isclose(s[2,2],s[0,0]+s[1,1]-2*s[0,1],atol=1e-8)
            ww.append([s[0,0],s[1,1],s[0,1],s[2,2]])
            bb.append(np.stack([x.loc[x.half==j,["H","M","N_id"]].mean().to_numpy() for j in [0,1]]))
            tt.append(concentration(x))
        within.append(ww);between.append(bb);tails.append(tt)
    keys=list(tails[0][0]);tails=np.array([[[x[k] for k in keys] for x in tt] for tt in tails])
    return (d,cells,blocks,np.array(within),np.array(between),tails,keys),meta
def stats(pack,w):
    d,cells,blocks,within,between,tails,keys=pack
    v=np.average(within,axis=0,weights=w);t=np.average(tails,axis=0,weights=w)
    ans=[]
    for g in [0,1]:
        a=between[:,g,:,:];h=a[:,:,0];m=a[:,:,1];n=a[:,:,2]
        vh=cov(h[:,0],h[:,1],w);vm=cov(m[:,0],m[:,1],w);cm=(cov(h[:,0],m[:,1],w)+cov(h[:,1],m[:,0],w))/2
        vn=cov(n[:,0],n[:,1],w)
        assert np.isclose(vn,vh+vm-2*cm,atol=1e-8)
        a0,a1,a2,a3=v[g]
        f0=ratio(a1,a0+a1);f1=ratio(vm,vh+vm) if min(vh,vm)>0 else np.nan
        ret={"within_H_var":a0,"within_M_var":a1,"within_HM_cov":a2,"within_N_var":a3,"within_M_minus_H":a1-a0,"within_M_share":f0,"between_H_var":vh,"between_M_var":vm,"between_HM_cov":cm,"between_N_var":vn,"between_M_minus_H":vm-vh,"between_M_share":f1,"scale_share_difference":f0-f1,"between_H_repeatability":corr(h[:,0],h[:,1],w),"between_M_repeatability":corr(m[:,0],m[:,1],w)}
        ret.update(derived(dict(zip(keys,t[g]))));ans.append(ret)
    return ans
def bootstrap(pack,meta):
    blocks=pack[2];m=meta["cells"];pt=stats(pack,np.ones(m))
    ans={"support":meta}
    for lab in ["cell","block"]:
        code=np.arange(m) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1)
        dr=[stats(pack,rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
        ans[lab]={"groups":{str(g):{k:iv(pt[g][k],[a[g][k] for a in dr]) for k in pt[g]} for g in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[a[1][k]-a[0][k] for a in dr]) for k in pt[0]}}
    return ans
for name,d,exp in [("strict_gpcc",q[q.strict],"dry"),("near_gpcc",q[q.near],"dry"),("strict_soil",q[q.strict],"soil_any")]:
    x,meta=pack(d,exp);out[name]=bootstrap(x,meta) if x is not None else {"support":meta}
    print("ACTUAL_SUPPORT",name,json.dumps(meta),flush=True)
# Exact archived forecasts. Distinct diagnostic; no original model fit changes.
def errstats(d,model):
    n=d[model+"_N"].to_numpy()-d.N.to_numpy();h=d[model+"_H"].to_numpy()-d.H.to_numpy();m=d[model+"_M"].to_numpy()-d.M.to_numpy();u=d[model+"_U"].to_numpy()-d.U.to_numpy()
    assert np.allclose(n,h-m+u,atol=1e-8)
    w=tail_weights(d.M.to_numpy())
    z={"N_mse":np.mean(n*n),"N_mae":np.mean(np.abs(n)),"K_H":np.mean(h*n),"K_M":np.mean(-m*n),"K_U":np.mean(u*n),"oracle_H_mse":np.mean((n-h)**2),"oracle_M_mse":np.mean((n+m)**2),"N_mse_top10":np.mean(w*n*n),"M_mse":np.mean(m*m),"H_mse":np.mean(h*h)}
    nn=n-n.mean();hh=h-h.mean();mm=m-m.mean();uu=u-u.mean()
    z.update(N_centered_mse=np.mean(nn*nn),K_H_centered=np.mean(hh*nn),K_M_centered=np.mean(-mm*nn),K_U_centered=np.mean(uu*nn))
    assert np.isclose(z["N_mse"],z["K_H"]+z["K_M"]+z["K_U"],atol=1e-8)
    assert np.isclose(z["N_centered_mse"],z["K_H_centered"]+z["K_M_centered"]+z["K_U_centered"],atol=1e-8)
    return z
def errderived(z):
    ret=dict(z)
    for k in ["H","M","U"]:ret["share_"+k]=ratio(z["K_"+k],z["N_mse"]);ret["centered_share_"+k]=ratio(z["K_"+k+"_centered"],z["N_centered_mse"])
    ret["M_minus_H_share"]=ret["share_M"]-ret["share_H"];ret["oracle_H_skill"]=1-ratio(z["oracle_H_mse"],z["N_mse"]);ret["oracle_M_skill"]=1-ratio(z["oracle_M_mse"],z["N_mse"])
    ret["N_mse_top10_mortality_share"]=ratio(z["N_mse_top10"],z["N_mse"])
    return ret
out["prediction_diagnostics"]={}
for name in ["strict_gpcc","near_gpcc","strict_soil"]:
    ff=list(Path("build/forecast").rglob(name+"_predictions.csv.gz"));assert len(ff)==1
    sha=hashlib.sha256(ff[0].read_bytes()).hexdigest();assert sha==forecast[name]["prediction_sha256"]
    t=pd.read_csv(ff[0]);assert t.ordinal.is_unique
    z=t.merge(q[["ordinal","cell","block","dry","soil_any","N","H","M","U","G","R","Q"]],on="ordinal",validate="one_to_one",suffixes=("","_original"))
    assert len(z)==len(t)==forecast[name]["support"]["evaluation_plots"]
    for k in ["cell","block"]:assert z[k].astype(str).equals(z[k+"_original"].astype(str))
    for k in ["N","H","M","U","G","R","Q"]:assert np.allclose(z[k],z[k+"_original"],atol=1e-8,rtol=1e-10)
    assert z.exposed.equals(z["soil_any" if name=="strict_soil" else "dry"])
    cells=sorted(t.cell.unique());blocks=t.groupby("cell").block.first().reindex(cells);m=len(cells)
    a={"sha256":sha,"plots":len(t),"cells":m,"blocks":int(blocks.nunique()),"models":{}}
    for model in ["B","H"]:
        vals=[[errstats(t[(t.cell==c)&(t.exposed==g)],model) for g in [0,1]] for c in cells];keys=list(vals[0][0]);v=np.array([[[z[k] for k in keys] for z in zz] for zz in vals])
        def calc(w):
            zz=np.average(v,axis=0,weights=w)
            return [errderived(dict(zip(keys,zz[g]))) for g in [0,1]]
        pt=calc(np.ones(m))
        for g in [0,1]:assert np.isclose(pt[g]["N_mae"],forecast[name]["cell"]["groups"][str(g)]["models"][model]["N"]["error"]["estimate"],atol=1e-9)
        a["models"][model]={}
        for lab in ["cell","block"]:
            code=np.arange(m) if lab=="cell" else pd.Categorical(blocks).codes;n=int(code.max()+1)
            draws=[calc(rng.multinomial(n,np.repeat(1/n,n))[code]) for i in range(2000)]
            a["models"][model][lab]={"groups":{str(g):{k:iv(pt[g][k],[x[g][k] for x in draws]) for k in pt[g]} for g in [0,1]},"difference":{k:iv(pt[1][k]-pt[0][k],[x[1][k]-x[0][k] for x in draws]) for k in pt[0]}}
    out["prediction_diagnostics"][name]=a
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("MORTALITY_SCALE_RESULT",json.dumps(out,allow_nan=False),flush=True)
