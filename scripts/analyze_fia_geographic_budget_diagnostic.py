import hashlib,json,math
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/geographic_budget_diagnostic");O.mkdir(parents=True,exist_ok=True)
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
Y=["H","M","N_id","N_obs","A","R","shrink","Q","U","O","X","unreplaced","G"]
C=["logB","logn","logdiv","large_share","year","year2","dt","soil_z","vpd_z","precip_frac"]
for k in ["B0","n0"]:assert (q[k]>0).all()
q["H"]=q.G+q.R-q.Q;q["N_id"]=q.H-q.M;q["N_obs"]=q.N;q["U"]=q.U1-q.U0
q["O"]=q.within+q.cross;q["X"]=q.cross
assert np.allclose(q.N_obs,q.N_id+q.U,atol=1e-8)
assert np.allclose(q.O,np.minimum(q.A,q.M),atol=1e-8)
assert np.allclose(q.O+q.unreplaced,q.M,atol=1e-8)
out={"status":"complete","source_run":47760505000,"source_artifact":16034041233,"input_rows":len(q),"input_file_sha256":{p[0].name:hashlib.sha256(p[0].read_bytes()).hexdigest(),c[0].name:hashlib.sha256(c[0].read_bytes()).hexdigest()},"original_columns_verified":list(raw.columns),"new_sealed_284b_endpoints":0}
rng=np.random.default_rng(20261207)
def iv(p,b):
    a=np.asarray(b);a=a[np.isfinite(a)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(a,.025)) if len(a)>=1900 else None,"hi":float(np.quantile(a,.975)) if len(a)>=1900 else None,"valid_draws":len(a)}
def assign(d):
    d=d.copy()
    n=d.groupby("cell").size()
    d=d[d.cell.isin(n[n>=20].index)].copy()
    d["hash"]=d.ordinal.map(lambda x:hashlib.sha256(("fia-geo-budget-v1|"+str(x)).encode()).hexdigest())
    d=d.sort_values(["cell","hash","ordinal"])
    d["half"]=d.groupby("cell").cumcount()%2
    assert d.groupby(["cell","half"]).size().min()>=10
    assert not set(d.loc[d.half==0,"ordinal"])&set(d.loc[d.half==1,"ordinal"])
    return d
def pack(d,cells,adjust,unit,weight_mode):
    ys=d[Y].to_numpy(float)
    if unit=="fraction":ys=100*ys/d.B0.to_numpy(float)[:,None]
    xs=d[C].to_numpy(float)
    counts=d.groupby("cell").size()
    w=1/d.cell.map(counts).to_numpy() if weight_mode=="plot" else d.B0.to_numpy()/d.cell.map(d.groupby("cell").B0.sum()).to_numpy()
    ref=np.average(xs,axis=0,weights=w);scale=np.sqrt(np.average((xs-ref)**2,axis=0,weights=w));assert (scale>0).all()
    xs=(xs-ref)/scale
    m=len(cells);P=len(C);K=len(Y)
    muX=np.empty((2,m,P));muY=np.empty((2,m,K));xx=np.empty((2,m,P,P));xy=np.empty((2,m,P,K))
    for a in [0,1]:
        for i,k in enumerate(cells):
            sel=(d.cell==k)&(d.half==a);x=xs[sel];y=ys[sel]
            ww=np.ones(len(x)) if weight_mode=="plot" else d.loc[sel,"B0"].to_numpy(float)
            ww=ww/ww.sum()
            muX[a,i]=ww@x;muY[a,i]=ww@y;x=x-muX[a,i];y=y-muY[a,i]
            xx[a,i]=(x.T*ww)@x;xy[a,i]=(x.T*ww)@y
    return muX,muY,xx,xy,ref,scale
def profiles(pack,counts,adjust):
    muX,muY,xx,xy,_,_=pack
    P=len(C)
    if not adjust:return muY.copy()
    ans=[]
    for a in [0,1]:
        S=np.einsum("i,ijk->jk",counts,xx[a]);T=np.einsum("i,ijk->jk",counts,xy[a])
        if np.linalg.matrix_rank(S)<P:return None
        B=np.linalg.solve(S,T);ans.append(muY[a]-muX[a]@B)
    return np.array(ans)
def cov(a,b,w):
    am=np.average(a,weights=w);bm=np.average(b,weights=w)
    return np.average((a-am)*(b-bm),weights=w)
def corr(a,b,w):
    v=cov(a,a,w)*cov(b,b,w)
    return cov(a,b,w)/np.sqrt(v) if v>0 else np.nan
def stats(z,w,clim):
    h=z[:,:,0];m=z[:,:,1];n=z[:,:,2]
    vh=cov(h[0],h[1],w);vm=cov(m[0],m[1],w);cc=(cov(h[0],m[1],w)+cov(h[1],m[0],w))/2
    vn=cov(n[0],n[1],w)
    assert np.isclose(vn,vh+vm-2*cc,atol=1e-7),("variance identity",vn,vh,vm,cc)
    den=vh+vm
    d={"V_H":vh,"V_M":vm,"C_HM":cc,"V_N":vn,"H_minus_M_variance":vh-vm,"H_variance_fraction":vh/den if vh>0 and vm>0 else np.nan,"cancellation_fraction":2*cc/den if vh>0 and vm>0 else np.nan,"cross_half_normalized_covariance":cc/np.sqrt(vh*vm) if vh>0 and vm>0 else np.nan,"H_repeatability":corr(h[0],h[1],w),"M_repeatability":corr(m[0],m[1],w),"N_repeatability":corr(n[0],n[1],w)}
    # Separate nonmortality addition H=G+R-Q; cross-half contribution Cov(component,H).
    hh=z[:,:,Y.index("H")]
    for k,sign in [("G",1),("R",1),("Q",-1)]:
        x=z[:,:,Y.index(k)]*sign
        d["V_"+k]=cov(x[0],x[1],w)
        d["H_contribution_"+k]=(cov(x[0],hh[1],w)+cov(x[1],hh[0],w))/2
        d["H_share_"+k]=d["H_contribution_"+k]/vh if vh>0 else np.nan
    assert np.isclose(sum(d["H_contribution_"+k] for k in ["G","R","Q"]),vh,atol=1e-7)
    mean=z.mean(0)
    for i,k in enumerate(Y):
        d["mean_"+k]=float(np.average(mean[:,i],weights=w))
    # Climate normals describe geographic axes rather than temporal anomalies.
    Z=np.column_stack([np.ones(len(w)),clim]);S=(Z.T*w)@Z
    if np.linalg.matrix_rank(S)==Z.shape[1]:
        B=np.linalg.solve(S,(Z.T*w)@mean)
        for i,k in enumerate(["soil_normal","vpd_normal"],1):
            for j,y in enumerate(["H","M","N_id","R","A","G"]):
                d[k+"_"+y]=B[i,Y.index(y)]
    else:
        for k in ["soil_normal","vpd_normal"]:
            for y in ["H","M","N_id","R","A","G"]:d[k+"_"+y]=np.nan
    return d
def quadrants(z,cells):
    labs=[];held=[]
    for a in [0,1]:
        h=z[a,:,0];m=z[a,:,1]
        label=(h>=np.median(h)).astype(int)*2+(m>=np.median(m)).astype(int)
        labs.append(label)
        d={}
        for k in range(4):
            ix=label==k
            d[str(k)]={"cells":int(ix.sum()),"heldout":{v:float(z[1-a,ix,Y.index(v)].mean()) for v in ["H","M","N_id","R","G","O","X"]} if ix.any() else None}
        held.append(d)
    return {"agreement":float(np.mean(labs[0]==labs[1])),"half_diagnostics":held,"labels":{str(k):[int(labs[0][i]),int(labs[1][i])] for i,k in enumerate(cells)}}
def analyze(d,adjust=True,unit="fraction",weight_mode="plot"):
    cells=sorted(d.cell.unique());m=len(cells)
    if m<2:return {"status":"no_support"},[]
    blocks=d.groupby("cell").block.first().reindex(cells)
    assert d.groupby("cell").block.nunique().max()==1
    zc=norm.loc[cells].to_numpy(float);zc=(zc-zc.mean(0))/zc.std(0)
    assert np.isfinite(zc).all()
    v=pack(d,cells,adjust,unit,weight_mode);ones=np.ones(m)
    z=profiles(v,ones,adjust)
    if z is None:return {"status":"rank_deficient"},[]
    assert np.allclose(z[:,:,2],z[:,:,0]-z[:,:,1],atol=1e-8)
    assert np.allclose(z[:,:,3],z[:,:,2]+z[:,:,8],atol=1e-8)
    pt=stats(z,ones,zc)
    # draw/refit both halves with same cell/block multiplicities; reference fixed.
    ret={"status":"estimated" if m>=20 and blocks.nunique()>=10 else "descriptive_low_support","cells":m,"blocks":int(blocks.nunique()),"plots":len(d),"half_counts":{str(k):int(n) for k,n in d.half.value_counts().items()},"min_half_n":int(d.groupby(["cell","half"]).size().min()),"adjusted":adjust,"unit":unit,"weight_mode":weight_mode,"reference_covariates":dict(zip(C,v[4].tolist())),"covariate_scale":dict(zip(C,v[5].tolist())),"reference_distance_max":float(np.linalg.norm(v[0],axis=2).max()),"condition":[float(np.linalg.cond(v[2][a].sum(0))) for a in [0,1]],"quadrants":quadrants(z,cells)}
    for label in ["cell","block"]:
        codes=np.arange(m) if label=="cell" else pd.Categorical(blocks).codes
        n=int(codes.max()+1);draw={k:[] for k in pt};bad=0
        for _ in range(2000):
            w=rng.multinomial(n,np.repeat(1/n,n))[codes]
            a=profiles(v,w,adjust)
            if a is None:bad+=1;continue
            s=stats(a,w,zc)
            for k in pt:draw[k].append(s[k])
        ret[label]={"failed_draws":bad,"metrics":{k:iv(x,draw[k]) for k,x in pt.items()}}
    loo=[]
    for i in range(m):
        w=ones.copy();w[i]=0;a=profiles(v,w,adjust)
        if a is not None:loo.append(stats(a,w,zc))
    ret["loo"]={k:[float(min(s[k] for s in loo)),float(max(s[k] for s in loo))] for k in ["C_HM","H_minus_M_variance"]}
    # cell-level raw rates retained independently of standardized profiles.
    means=d.groupby("cell")[["M","O","X","H","B0"]].mean()
    rows=[]
    for i,k in enumerate(cells):
        cell=d[d.cell==k];r={"cell":k,"block":str(blocks[k]),"plots":len(cell),"dominant_state":str(cell.state.value_counts().index[0]),"states":";".join(sorted(cell.state.unique())),"soil_normal":float(norm.loc[k,"soil"]),"vpd_normal":float(norm.loc[k,"vpd_proxy"]),"raw_offset_ratio":float(means.loc[k,"O"]/means.loc[k,"M"]) if means.loc[k,"M"]>0 else None,"raw_cross_ratio":float(means.loc[k,"X"]/means.loc[k,"M"]) if means.loc[k,"M"]>0 else None,"half0_n":int((cell.half==0).sum()),"half1_n":int((cell.half==1).sum())}
        for j,y in enumerate(Y):
            r[y+"_half0"]=float(z[0,i,j]);r[y+"_half1"]=float(z[1,i,j]);r[y+"_mean"]=float(z[:,i,j].mean())
        r["quadrant_half0"],r["quadrant_half1"]=ret["quadrants"]["labels"][k]
        rows.append(r)
    # ranges are descriptive; do not rank forests by unvalidated model.
    ret["profile_ranges"]={k:[float(z[:,:,Y.index(k)].mean(0).min()),float(z[:,:,Y.index(k)].mean(0).max())] for k in ["H","M","N_id","A","R","G"]}
    return ret,rows
strict=assign(q[q.strict]);near=assign(q[q.near])
out["denominator_audit"]={}
for name,d in [("strict",strict),("near",near)]:
    # Not a filter; report low-stock leverage rather than discarding plots.
    w=1/d.groupby("cell").cell.transform("size")
    out["denominator_audit"][name]={"B0_quantiles":{str(k):float(v) for k,v in d.B0.quantile([0,.01,.05,.1,.25,.5,.75,.95,1]).items()},"low_stock":[]}
    for k in [1,5,10]:
        ix=d.B0<k
        a=100*d.R/d.B0;den=float(np.sum(w*a))
        out["denominator_audit"][name]["low_stock"].append({"B0_below_MgHa":k,"plots":int(ix.sum()),"equal_cell_plot_share":float(w[ix].sum()/w.sum()),"share_of_equal_plot_relative_entry":float(np.sum(w[ix]*a[ix])/den) if den>0 else None})
panels=[("strict_raw_stockweighted_fraction",strict,False,"fraction","stock"),("strict_adjusted_stockweighted_fraction",strict,True,"fraction","stock"),("strict_adjusted_absolute_components",strict,True,"absolute","plot"),("near_adjusted_absolute_components",near,True,"absolute","plot"),("near_adjusted_stockweighted_fraction",near,True,"fraction","stock")]
for name,d,adj,unit,wt in panels:
    res,rows=analyze(d,adj,unit,wt);out[name]=res
    if rows:pd.DataFrame(rows).to_csv(O/(name+"_cell_profiles.csv"),index=False)
    print("PANEL",name,json.dumps({k:res.get(k) for k in ["status","plots","cells","blocks"]}),flush=True)
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("GEO_DIAGNOSTIC_RESULT",json.dumps(out,allow_nan=False),flush=True)
