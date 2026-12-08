import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/stand_pathways");O.mkdir(parents=True,exist_ok=True)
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

import itertools
from scipy.special import expit
from scipy.optimize import minimize
previous=json.loads(Path("results/fia_stand_standardization_v1_20261208.json").read_text())
# A. Exact all-subset slope decomposition.
labels=C
masks=list(range(1<<len(labels)))
indices=[np.array([0,1]+[i+2 for i in range(len(labels)) if mask&(1<<i)],int) for mask in masks]
shap=np.zeros((5,32))
for i in range(5):
    for mask in masks:
        if mask&(1<<i):continue
        n=mask.bit_count();w=math.factorial(n)*math.factorial(4-n)/math.factorial(5)
        shap[i,mask]-=w;shap[i,mask|(1<<i)]+=w
assert np.allclose(shap.sum(0),np.r_[-1,np.zeros(30),1])
def decom(d,label):
    g=d.groupby(["cell","dry"],as_index=False)[Y+C].mean().merge(d.drop_duplicates("cell")[["cell","block","soil_dry","rain_dry","lat","lon"]],on="cell",validate="many_to_one")
    absY=["H","G","R","M","D","D_T","N","S","Lneg"]
    ratioY=[]
    for m,a1,o in [("H","A_H","O"),("T","A_T","O_T")]:
        g["pooled_"+m]=np.minimum(g[a1],g.M)
        for k,num in [("local",g[o]),("pooled",g["pooled_"+m]),("gap",g["pooled_"+m]-g[o])]:
            v=k+"_pct_"+m;ratioY.append(v);g[v]=100*num/g.M.replace(0,np.nan)
    cells=sorted(g.cell.unique());n=len(cells);blocks=pd.Categorical(g.drop_duplicates("cell").set_index("cell").loc[cells,"block"]).codes
    ret={}
    for normal in ["soil_dry","rain_dry"]:
        pack=[]
        for e in [0,1]:
            t=g[g.dry==e].set_index("cell").loc[cells]
            c=t[C].to_numpy(float,copy=True);c=(c-c.mean(0))/c.std(0)
            x=np.column_stack([np.ones(n),t[normal].to_numpy(float),c])
            y=t[absY].to_numpy(float);z=t[ratioY].fillna(0).to_numpy(float);m=t.M.to_numpy(float)
            pack.append((x,y,z,m,c))
        def calculate(w):
            rr=[]
            for x,y,z,m,c in pack:
                mat=[]
                for yy,ww in [(y,w),(z,w*m)]:
                    gram=(x.T*ww)@x;rhs=(x.T*ww)@yy
                    est=[]
                    for ix in indices:
                        S=gram[np.ix_(ix,ix)]
                        if np.linalg.matrix_rank(S)<len(ix):return None
                        est.append(np.linalg.solve(S,rhs[ix])[1])
                    mat.append(np.array(est))
                B=np.concatenate(mat,axis=1)
                sh=shap@B
                assert np.allclose(sh.sum(0),B[-1]-B[0],atol=1e-8)
                rr.append(np.concatenate([B,sh,sh[:3].sum(0,keepdims=True),sh[3:].sum(0,keepdims=True),(B[-1]-B[0])[None,:]],axis=0))
            return np.array([rr[0],rr[1],rr[1]-rr[0]])
        pt=calculate(np.ones(n));assert pt is not None
        names=absY+ratioY
        # cross-check exact prior point slopes for every previously recorded outcome.
        for e in [0,1]:
            old=previous["panels"][label]["geography"][normal]["cell"][str(e)]
            for k,v in enumerate(names):
                assert abs(pt[e,0,k]-old["raw"][v]["estimate"])<1e-8
                assert abs(pt[e,31,k]-old["stand"][v]["estimate"])<1e-8
        # Fixed climate-covariate slope diagnostics in standardized units.
        def structure(w):
            ar=[]
            for x,y,z,m,c in pack:
                X=x[:,:2];s=(X.T*w)@X
                if np.linalg.matrix_rank(s)<2:return None
                ar.append(np.linalg.solve(s,(X.T*w)@c)[1])
            return np.array([ar[0],ar[1],ar[1]-ar[0]])
        pstruct=structure(np.ones(n));ret[normal]={}
        for lab,co in [("cell",np.arange(n)),("block",blocks)]:
            ng=int(co.max()+1);dr=[];ds=[]
            for _ in range(2000):
                w=rng.multinomial(ng,np.repeat(1/ng,ng))[co];v=calculate(w)
                if v is not None:dr.append(v);ds.append(structure(w))
            ar=np.asarray(dr);st=np.asarray(ds);out1={}
            for e,key in enumerate(["0","1","exposed_minus_unexposed"]):
                r={}
                for m in masks:
                    k="subset_"+str(m)
                    r[k]={v:iv(pt[e,m,t],ar[:,e,m,t]) for t,v in enumerate(names)}
                for m,k in enumerate(labels+["stand_subtotal","design_subtotal","total_shift"],32):
                    r[k]={v:iv(pt[e,m,t],ar[:,e,m,t]) for t,v in enumerate(names)}
                r["structure_gradient"]={k:iv(pstruct[e,t],st[:,e,t]) for t,k in enumerate(C)}
                out1[key]=r
            ret[normal][lab]=out1
    return ret
# B. Recompute shared coarse-stratum weights then calibrate continuous moments.
def wquant(x,w,ps):
    ix=np.argsort(x,kind="stable");v=x[ix];cum=np.cumsum(w[ix]);return np.unique(v[np.searchsorted(cum,np.asarray(ps)*cum[-1],side="left")])
def balance_panel(d,label):
    cc=d.drop_duplicates("cell").sort_values(["soil_dry","cell"]);n=len(cc);k=n//3
    wet=set(cc.cell.iloc[:k]);dry=set(cc.cell.iloc[-k:])
    z=d[d.cell.isin(wet|dry)].copy();z["grp"]=z.cell.isin(dry).astype(int)
    bins={}
    for v,ps in [("logB",[.25,.5,.75]),("logage",[.25,.5,.75]),("logn",[.25,.5,.75]),("year",[.5]),("dt",[.5])]:
        cut=wquant(z[v].to_numpy(float),z.w.to_numpy(float),ps);bins[v]=cut.tolist();z[v+"_bin"]=np.searchsorted(cut,z[v],side="right")
    old=previous["panels"][label]["overlap_duration"]
    for v in bins:assert np.allclose(bins[v],old["bins"][v],atol=1e-10)
    z["stratum"]=pd.factorize(z[[v+"_bin" for v in bins]].astype(str).agg("|".join,axis=1),sort=True)[0]
    nc=int(z.stratum.max()+1);cells=sorted(z.cell.unique());ci={c:i for i,c in enumerate(cells)}
    z["ci"]=z.cell.map(ci)
    cellmeta=z.drop_duplicates("cell").set_index("cell").loc[cells];blocks=pd.Categorical(cellmeta.block).codes;n=len(cells)
    packs=[]
    for e in [0,1]:
        t=z[z.dry==e].copy();w=t.w.to_numpy(float);g=t.grp.to_numpy(int);x=t[C].to_numpy(float)
        mean=np.average(x,axis=0,weights=w);sd=np.sqrt(np.average((x-mean)**2,axis=0,weights=w));xx=(x-mean)/sd
        fs=[np.ones(len(t))]+[xx[:,i] for i in range(5)]+[xx[:,i]**2 for i in range(5)]
        fn=["intercept"]+C+[v+"_sq" for v in C]
        for v in ["dt","logage"]:
            for a in sorted(t[v+"_bin"].unique())[1:]:fs.append((t[v+"_bin"].to_numpy()==a).astype(float));fn.append(v+"_bin_"+str(a))
        X=np.column_stack(fs)
        # fix feature redundancy using full point support before fitting outcome data.
        base=t.w.to_numpy(float);ss=t.stratum.to_numpy(int)
        a0=np.bincount(ss[g==0],weights=base[g==0],minlength=nc);a1=np.bincount(ss[g==1],weights=base[g==1],minlength=nc)
        support=(a0>0)&(a1>0);valid=support[ss];ix=[]
        for i in range(X.shape[1]):
            if np.linalg.matrix_rank(X[valid][:,ix+[i]])>len(ix):ix.append(i)
        packs.append(dict(X=np.ascontiguousarray(X[:,ix]),names=[fn[i] for i in ix],g=g,w=w,st=ss,ci=t.ci.to_numpy(int),out=t[Y].to_numpy(float),cov=x,xx=xx,sd=sd,mean=mean))
    def fit(p,w,detail=False):
        X=p["X"];g=p["g"];st=p["st"];ci=p["ci"];base=p["w"]*w[ci]
        sums=[np.bincount(st[g==i],weights=base[g==i],minlength=nc) for i in [0,1]]
        if any(a.sum()<=0 for a in sums):return None
        prop=[a/a.sum() for a in sums];mass=np.minimum(*prop);over=mass.sum()
        if over<=1e-12:return None
        tar=mass/over
        b=np.zeros(len(g))
        for i in [0,1]:
            f=np.divide(tar,sums[i],out=np.zeros(nc),where=sums[i]>0);m=g==i;b[m]=base[m]*f[st[m]]
        assert np.allclose([b[g==i].sum() for i in [0,1]],1,atol=1e-8)
        active=b>0;X=X[active];y=g[active];b=b[active];ci=ci[active];cov=p["cov"][active];xx=p["xx"][active];out=p["out"][active]
        # Newton iterations with backtracking. Equal-prior base; no penalty or outcome data in fit.
        wfit=b/2
        if np.linalg.matrix_rank(X)<X.shape[1]:return None
        beta=np.zeros(X.shape[1])
        def objective(v):
            eta=X@v;return float(np.sum(wfit*(np.logaddexp(0,eta)-y*eta)))
        ok=False
        for it in range(60):
            eta=X@beta;pr=expit(eta);grad=X.T@(wfit*(pr-y))
            if np.max(np.abs(grad))<=1e-8:ok=True;break
            h=(X.T*(wfit*pr*(1-pr)))@X
            if np.linalg.matrix_rank(h)<len(beta):break
            step=np.linalg.solve(h,grad);old=objective(beta);scale=1.
            for _ in range(24):
                cand=beta-scale*step
                if objective(cand)<=old+1e-13:break
                scale*=.5
            beta=cand
            if not np.isfinite(beta).all():break
        if not ok:return None
        pr=expit(X@beta);omega=b*np.where(y==1,1-pr,pr)
        if min(omega[y==i].sum() for i in [0,1])<=1e-12:return None
        ans={"overlap_mass":float(over),"calibration_mass":float(omega.sum()),"max_score":float(np.max(np.abs(grad))),"iterations":it,"max_coef":float(np.max(np.abs(beta)))}
        groups=[]
        for i in [0,1]:
            a=y==i;ww=omega[a]/omega[a].sum();v=out[a];mean=ww@v
            dct=dict(zip(Y,mean));dct["local_pct_H"]=100*dct["O"]/dct["M"];dct["local_pct_T"]=100*dct["O_T"]/dct["M"]
            assert np.isclose(dct["N"],dct["S"]-dct["D"]-dct["Lneg"],atol=1e-8)
            for key,value in dct.items():ans[str(i)+"_"+key]=float(value)
            # Cell replicate count represents separate copies of a cluster; recover single-copy weights.
            copies=w[ci[a]]
            ess=1/np.sum(ww*ww/copies);cwt=np.bincount(ci[a],weights=ww,minlength=n)
            ans["ess_"+str(i)]=float(ess);ans["effective_cells_"+str(i)]=float(1/(cwt@cwt));ans["cells_"+str(i)]=float(np.sum(cwt>1e-12));ans["max_weight_"+str(i)]=float(np.max(ww/copies))
            mu=ww@cov[a];var=ww@(cov[a]**2)-mu**2
            groups.append((dct,mu,var,ww@(xx[a]**2),cov[a],ww))
        for k in groups[0][0]:ans["diff_"+k]=float(groups[1][0][k]-groups[0][0][k])
        v=(groups[0][2]+groups[1][2])/2;smd=(groups[1][1]-groups[0][1])/np.sqrt(np.maximum(v,1e-20))
        sq=groups[1][3]-groups[0][3]
        for i,k in enumerate(C):ans["smd_"+k]=float(smd[i]);ans["square_diff_"+k]=float(sq[i])
        # point gate, also evaluate bootstrap replicate gate frequency (do not discard based on gate).
        ans["gate"]=float(over>=.35 and min(ans["ess_0"],ans["ess_1"])>=100 and min(ans["cells_0"],ans["cells_1"])>=8 and min(ans["effective_cells_0"],ans["effective_cells_1"])>=5 and max(ans["max_weight_0"],ans["max_weight_1"])<=.02 and max(np.abs(smd[:3]))<=.1 and max(np.abs(smd[3:]))<=.2 and max(np.abs(sq))<=.1 and len(np.unique(blocks[w>0]))>=10)
        if detail:
            for i,k in enumerate(C):
                a0=groups[0][4][:,i];a1=groups[1][4][:,i];w0=groups[0][5];w1=groups[1][5]
                v=np.r_[a0,a1];weights=np.r_[w0,-w1];order=np.argsort(v);v=v[order];weights=weights[order];last=np.r_[v[1:]!=v[:-1],True];ans["KS_"+k]=float(np.max(np.abs(np.cumsum(weights)[last])))
        return ans
    pt=[fit(p,np.ones(n),True) for p in packs]
    ret={"cells":n,"blocks":int(len(np.unique(blocks))),"features":[p["names"] for p in packs],"bins":bins,"point":pt,"fits":{}}
    for e,v in enumerate(pt):
        if v is not None:
            assert abs(v["overlap_mass"]-old["fits"]["cell"][str(e)]["overlap_mass"]["estimate"])<1e-8
    def iv399(p,dr):
        a=np.asarray(dr);a=a[np.isfinite(a)]
        return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=380 else None,"hi":float(np.quantile(a,.975)) if len(a)>=380 else None,"valid_draws":len(a)}
    for lab,co in [("cell",np.arange(n)),("block",blocks)]:
        ng=int(co.max()+1);draw=[[],[]]
        for b in range(399):
            w=rng.multinomial(ng,np.repeat(1/ng,ng))[co]
            for e,p in enumerate(packs):
                if pt[e] is None:continue
                z=fit(p,w)
                if z is not None:draw[e].append(z)
        ret["fits"][lab]={}
        for e,p in enumerate(pt):
            if p is None:ret["fits"][lab][str(e)]={"status":"point_nonconvergence"};continue
            v=draw[e]
            ret["fits"][lab][str(e)]={"valid_draws":len(v),"gate_pass_draws":int(sum(x["gate"] for x in v)),"effects":{k:iv399(a,[x[k] for x in v]) for k,a in p.items() if not k.startswith("KS_")}}
        print("BALANCE_BOOTSTRAP",label,lab,[len(x) for x in draw],flush=True)
    return ret
out["panels"]={}
for label,n in [("primary",1),("min10",10)]:
    d,s=support(n)
    assert s["cells"]==previous["panels"][label]["support"]["cells"]
    out["panels"][label]={"support":s,"decomposition":decom(d,label)}
    print("DECOMPOSITION_COMPLETE",label,flush=True)
# persist A independently before more computationally expensive calibration.
(O/"decomposition.json").write_text(json.dumps(out,allow_nan=False))
print("STAND_PATHWAY_DECOMPOSITION",json.dumps(out,allow_nan=False),flush=True)
for label,n in [("min10",10),("primary",1)]:
    d,s=support(n);out["panels"][label]["continuous_overlap"]=balance_panel(d,label)
    print("BALANCE_COMPLETE",label,flush=True)
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
# emit compact full result, not pretty JSON
print("STAND_PATHWAY_RESULT",json.dumps(out,allow_nan=False),flush=True)
