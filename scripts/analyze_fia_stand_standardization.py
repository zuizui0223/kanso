import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/stand_standardization");O.mkdir(parents=True,exist_ok=True)
prev=json.loads(Path("results/fia_climate_sensitivity_v1_20261208.json").read_text())
geo=json.loads(Path("results/fia_drought_geography_v1_20261208.json").read_text())
f=list(Path("build/intervals").rglob("anonymous_intervals.csv.gz"));assert len(f)==1
sha=hashlib.sha256(f[0].read_bytes()).hexdigest();assert sha==prev["anonymous_intervals_sha256"]=="29ce1447f728bdebc3ce1e9621b6d10e8e3ce201e4c8e53961962057916e8e56"
q=pd.read_csv(f[0]);assert len(q)==92646 and q.plot_key.nunique()==52970 and q.cell.nunique()==151
assert q.ordinal.is_unique and q.groupby("plot_key").cell.nunique().max()==1
f=list(Path("build/pooling").rglob("broad_primary_cells.csv"));assert len(f)==1
sha2=hashlib.sha256(f[0].read_bytes()).hexdigest();assert sha2==geo["cell_table_sha256"]
c0=pd.read_csv(f[0]);assert len(c0)==204 and c0.cell.nunique()==102
q=q[q.cell.isin(c0.cell)].copy();q["A_H"]=q.H.clip(lower=0);q["A_T"]=q["T"].clip(lower=0);q["O_T"]=np.minimum(q.A_T,q.M)
assert np.allclose(q.O,np.minimum(q.A_H,q.M),atol=1e-8)
assert np.allclose(q.D,q.M-q.O,atol=1e-8) and np.allclose(q.D_T,q.M-q.O_T,atol=1e-8)
assert np.allclose(q.N,q.S-q.D-q.Lneg,atol=1e-8)
assert np.allclose(q.H,q.G+q.R,atol=1e-8)
Y=["H","G","R","M","O","D","N","S","Lneg","A_H","A_T","O_T","D_T"]
C=["logB","logage","logn","dt","year"]
a=q.groupby(["cell","plot_key","dry"],as_index=False)[Y+C].mean()
meta=q.drop_duplicates("cell")[["cell","soil_normal","rain_normal","block"]].merge(c0.drop_duplicates("cell")[["cell","lat","lon"]],on="cell",validate="one_to_one")
a=a.merge(meta,on="cell",validate="many_to_one")
assert np.isfinite(a[Y+C+["soil_normal","rain_normal","lat","lon"]]).all().all()
out={"status":"complete","source_sha256":sha,"cell_table_sha256":sha2,"intervals_original_common_cells":len(q),"new_sealed_284b_endpoints":0}
rng=np.random.default_rng(20261208)
def iv(p,dr):
    x=np.asarray(dr,float);x=x[np.isfinite(x)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(x,.025)) if len(x)>=1900 else None,"hi":float(np.quantile(x,.975)) if len(x)>=1900 else None,"valid_draws":len(x)}
def support(minn):
    n=a.groupby(["cell","dry"]).size().unstack().reindex(columns=[0,1]).fillna(0)
    d=a[a.cell.isin(n.index[(n>=minn).all(1)])].copy()
    d["w"]=1/d.groupby(["cell","dry"]).plot_key.transform("size")
    m=d.drop_duplicates("cell").sort_values("cell")
    sm=m.soil_normal.to_numpy();rm=np.log(m.rain_normal.to_numpy())
    d["soil_dry"]=(sm.mean()-d.soil_normal)/sm.std();d["rain_dry"]=(rm.mean()-np.log(d.rain_normal))/rm.std()
    s={"cells":int(d.cell.nunique()),"blocks":int(d.block.nunique()),"plots":int(d.plot_key.nunique()),"plot_exposures":len(d),"plot_counts":{str(k):int(v) for k,v in d.groupby("dry").plot_key.nunique().items()},"intervals":int(q[q.cell.isin(d.cell)].shape[0]),"soil_normal_center":float(sm.mean()),"soil_normal_sd":float(sm.std())}
    return d,s
def ci_pack(point,draws):
    return {k:iv(v,[d[k] for d in draws if d is not None]) for k,v in point.items()}
def geo(d):
    g=d.groupby(["cell","dry"],as_index=False)[Y+C].mean().merge(d.drop_duplicates("cell")[["cell","block","lat","lon","soil_dry","rain_dry","soil_normal","rain_normal"]],on="cell",validate="many_to_one")
    for k,a1,o in [("H","A_H","O"),("T","A_T","O_T")]:
        g["pooled_"+k]=np.minimum(g[a1],g.M)
        g["local_pct_"+k]=100*g[o]/g.M.replace(0,np.nan)
        g["pooled_pct_"+k]=100*g["pooled_"+k]/g.M.replace(0,np.nan)
        g["gap_pct_"+k]=g["pooled_pct_"+k]-g["local_pct_"+k]
    cells=sorted(g.cell.unique());n=len(cells);blocks=pd.Categorical(g.drop_duplicates("cell").set_index("cell").loc[cells,"block"]).codes
    absY=["H","G","R","M","D","D_T","N","S","Lneg"];ratY=[k+"_"+v for v in ["H","T"] for k in ["local_pct","pooled_pct","gap_pct"]]
    out={}
    for dryvar in ["soil_dry","rain_dry"]:
        pack=[]
        for e in [0,1]:
            t=g[g.dry==e].set_index("cell").loc[cells]
            xx=t[[dryvar]+C+["lat","lon"]].to_numpy(float,copy=True)
            xx[:,1:]=(xx[:,1:]-xx[:,1:].mean(0))/np.where(xx[:,1:].std(0)>1e-12,xx[:,1:].std(0),1)
            xx=np.column_stack([np.ones(n),xx]);pack.append((xx,t[absY].to_numpy(float),t[ratY].fillna(0).to_numpy(float),t.M.to_numpy(float)))
        def calc(w):
            rr={}
            for e,(x,y,z,m) in enumerate(pack):
                v={}
                for mode,k in [("raw",2),("stand",7),("stand_space",9)]:
                    X=x[:,:k];r={}
                    for yy,ww,keys in [(y,w,absY),(z,w*m,ratY)]:
                        S=(X.T*ww)@X
                        if np.linalg.matrix_rank(S)<k:return None
                        B=np.linalg.solve(S,(X.T*ww)@yy)
                        r.update(dict(zip(keys,B[1])))
                    assert np.isclose(r["N"],r["S"]-r["D"]-r["Lneg"],atol=1e-8)
                    for a in ["H","T"]:assert np.isclose(r["local_pct_"+a],r["pooled_pct_"+a]-r["gap_pct_"+a],atol=1e-8)
                    v[mode]=r
                for mode in ["stand","stand_space"]:v[mode+"_minus_raw"]={k:v[mode][k]-v["raw"][k] for k in v["raw"]}
                rr[str(e)]=v
            return rr
        pt=calc(np.ones(n));assert pt is not None
        out[dryvar]={}
        for lab,code in [("cell",np.arange(n)),("block",blocks)]:
            k=int(code.max()+1);dr=[calc(rng.multinomial(k,np.repeat(1/k,k))[code]) for _ in range(2000)];dr=[v for v in dr if v is not None]
            out[dryvar][lab]={str(e):{m:ci_pack(pt[str(e)][m],[v[str(e)][m] for v in dr]) for m in pt[str(e)]} for e in [0,1]}
    return out,g
# Fixed quantiles under pooled equal-cell/plot base weighting, no outcome input.
def wquant(x,w,ps):
    ix=np.argsort(x,kind="stable");v=x[ix];cum=np.cumsum(w[ix]);return np.unique(v[np.searchsorted(cum,np.asarray(ps)*cum[-1],side="left")])
def match(d,duration):
    cc=d.drop_duplicates("cell").sort_values(["soil_dry","cell"]);n=len(cc);k=n//3
    wet=set(cc.cell.iloc[:k]);dry=set(cc.cell.iloc[-k:])
    z=d[d.cell.isin(wet|dry)].copy();z["grp"]=z.cell.isin(dry).astype(int)
    bins={}
    for v,ps in [("logB",[.25,.5,.75]),("logage",[.25,.5,.75]),("logn",[.25,.5,.75]),("year",[.5])]+([("dt",[.5])] if duration else []):
        cut=wquant(z[v].to_numpy(float),z.w.to_numpy(float),ps);bins[v]=cut.tolist();z[v+"_bin"]=np.searchsorted(cut,z[v],side="right")
    z["stratum"]=z[[v+"_bin" for v in bins]].astype(str).agg("|".join,axis=1)
    cells=sorted(z.cell.unique());cellmeta=z.drop_duplicates("cell").set_index("cell").loc[cells];blocks=pd.Categorical(cellmeta.block).codes;gr=cellmeta.grp.to_numpy(int);n=len(cells)
    strata=sorted(z.stratum.unique());ki={k:i for i,k in enumerate(strata)};ci={k:i for i,k in enumerate(cells)}
    # base weight sum, weighted outcome/covariate sums and squared base weights for Kish ESS.
    keys=["weight","weight2"]+Y+C+[v+"_sq" for v in C]
    X=np.zeros((n,2,len(strata),len(keys)))
    for (c,e,s),t in z.groupby(["cell","dry","stratum"],sort=False):
        w=t.w.to_numpy(float);v=t[Y+C].to_numpy(float);sq=t[C].to_numpy(float)**2
        X[ci[c],int(e),ki[s]]=np.r_[w.sum(),np.sum(w*w),w@v,w@sq]
    assert np.allclose(X[:,:,:,0].sum(2),1)
    def metrics(v):
        a=dict(zip(keys[2:],v))
        m=a["M"]
        a["local_pct_H"]=100*a["O"]/m if m>0 else np.nan;a["local_pct_T"]=100*a["O_T"]/m if m>0 else np.nan
        assert np.isclose(a["N"],a["S"]-a["D"]-a["Lneg"],atol=1e-8)
        return a
    def calc(w,detail=False):
        rr={}
        for e in [0,1]:
            arr=[];raw=[];common=[];std=[];bal={}
            for g in [0,1]:
                mask=gr==g
                if w[mask].sum()==0:return None
                a=np.einsum("i,ijk->jk",w[mask],X[mask,e]);tot=a[:,0].sum();arr.append(a)
                raw.append(metrics(a[:,2:].sum(0)/tot))
            prop=[v[:,0]/v[:,0].sum() for v in arr];mass=np.minimum(*prop);over=float(mass.sum())
            if over<=1e-12:return None
            tar=mass/over;valid=mass>0
            ret={"overlap_mass":over}
            for g in [0,1]:
                a=arr[g];v=a[valid];common.append(metrics(v[:,2:].sum(0)/v[:,0].sum()))
                ratio=np.divide(tar,a[:,0],out=np.zeros(len(tar)),where=a[:,0]>0)
                std.append(metrics(ratio@a[:,2:]))
                # Bootstrap duplicated cells represent duplicated cluster copies, hence w not w^2 for squared weights.
                ess=1/np.sum(ratio**2*a[:,1])
                ret["ess_"+str(g)]=float(ess)
                keep=(X[:,e,:,0]*valid).sum(1)>0
                ret["cells_"+str(g)]=int(np.sum((gr==g)&keep&(w>0)))
            for name,vals in [("raw",raw),("common",common),("std",std)]:
                for g in [0,1]:
                    for k,v in vals[g].items():
                        if not k.endswith("_sq"):ret[name+"_"+str(g)+"_"+k]=v
                for k in vals[0]:
                    if not k.endswith("_sq"):ret[name+"_diff_"+k]=vals[1][k]-vals[0][k]
                for k in C:
                    v0=max(0,vals[0][k+"_sq"]-vals[0][k]**2);v1=max(0,vals[1][k+"_sq"]-vals[1][k]**2)
                    den=np.sqrt((v0+v1)/2);ret[name+"_smd_"+k]=(vals[1][k]-vals[0][k])/den if den>1e-12 else 0.
            for k in ["local_pct_H","local_pct_T","H","G","R","M","D","N"]:
                ret["std_minus_raw_diff_"+k]=ret["std_diff_"+k]-ret["raw_diff_"+k]
            rr[str(e)]=ret
        return rr
    pt=calc(np.ones(n));assert pt is not None
    ret={"cells":n,"wet_cells":k,"dry_cells":k,"blocks":int(len(np.unique(blocks))),"bins":bins,"strata":len(strata),"wet_soil_normal_range":[float(cc[cc.cell.isin(wet)].soil_normal.min()),float(cc[cc.cell.isin(wet)].soil_normal.max())],"dry_soil_normal_range":[float(cc[cc.cell.isin(dry)].soil_normal.min()),float(cc[cc.cell.isin(dry)].soil_normal.max())],"fits":{}}
    for e,p in pt.items():
        p["support_gate"]=float(p["overlap_mass"]>=.35 and min(p["ess_0"],p["ess_1"])>=100 and min(p["cells_0"],p["cells_1"])>=8 and n>=20 and len(np.unique(blocks))>=10)
        p["balance_gate"]=float(max(abs(p["std_smd_"+k]) for k in ["logB","logage","logn"])<=.1 and max(abs(p["std_smd_"+k]) for k in ["year","dt"])<=.2)
    for lab,code in [("cell",np.arange(n)),("block",blocks)]:
        ng=int(code.max()+1);dr=[calc(rng.multinomial(ng,np.repeat(1/ng,ng))[code]) for _ in range(2000)];dr=[v for v in dr if v is not None]
        ret["fits"][lab]={e:ci_pack({k:v for k,v in p.items() if not k.endswith("_gate")},[v[e] for v in dr]) for e,p in pt.items()}
    ret["gates"]={e:{k:bool(v) for k,v in p.items() if k.endswith("_gate")} for e,p in pt.items()}
    return ret
out["panels"]={}
for lab,n in [("primary",1),("min10",10)]:
    d,s=support(n);g,c=geo(d);c.to_csv(O/(lab+"_cells.csv"),index=False)
    out["panels"][lab]={"support":s,"geography":g,"overlap":match(d,False),"overlap_duration":match(d,True)}
    print("STANDARD_SUPPORT",lab,json.dumps(s),flush=True)
out["secondary_model_based"]="not run; inspect exact stratum overlap and continuous residual balance before considering a separate model-based estimand"
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("STAND_STANDARD_RESULT",json.dumps(out,allow_nan=False),flush=True)
