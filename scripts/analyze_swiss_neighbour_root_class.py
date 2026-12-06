#!/usr/bin/env python3
"""Observed harvested yield vs sowing-proportion-weighted monocultures."""
import pathlib,hashlib,json
import numpy as np
import pandas as pd
SRC=pathlib.Path("build/swiss_verified");OUT=pathlib.Path("build/swiss_neighbour");OUT.mkdir(parents=True,exist_ok=True)
receipt=json.loads(pathlib.Path("results/swiss_measured_yield_schema_20261206.json").read_text())
for x in receipt["eth"]["files"]:
    assert hashlib.sha256((SRC/x["file"]).read_bytes()).hexdigest()==x["sha256"]
S=["Lp","Ci","Tr","Tp"];M=["Mono "+s for s in S]
SY=["Taenikon 2011","Zuerich 2012","Zuerich 2013"]
B=5000;rng=np.random.default_rng(202612063)
D={}
for f in receipt["eth"]["files"]:
    if not f["file"].endswith(".csv"):continue
    d=pd.read_csv(SRC/f["file"],sep=None,engine="python")
    for sy,g in d.groupby("site_year"):
        g=g.copy();g["pair_id"]=g["pair"] if "pair" in g else g["rep"]
        assert not g.duplicated(["plot_no","harvest"]).any()
        assert g.groupby("plot_no")[["stand","pair_id","drought","block"]+S].nunique().eq(1).all().all()
        assert np.allclose(g[S].sum(1),1) and (g[S]>=0).all().all()
        assert ((g[S]>0).sum(1)==g.richness).all()
        assert set(g.drought)=={0,1}
        assert not g.duplicated(["stand","pair_id","drought","harvest"]).any()
        meta=g.groupby("stand")[S].first()
        assert g.groupby("stand")[S].nunique().eq(1).all().all()
        for s in S:assert np.array_equal(meta.loc["Mono "+s],np.array([x==s for x in S],float))
        assert g.DMY.notna().all() and (g.DMY>=0).all()
        h=sorted(g.harvest.unique());assert h==list(range(1,6 if sy=="Taenikon 2011" else 7))
        assert g.groupby("plot_no").harvest.nunique().eq(len(h)).all()
        D[sy]=g
assert set(D)==set(SY)
common=sorted(set.intersection(*(set(g.stand.unique()) for g in D.values())))
assert len(common)==11 and len([s for s in common if s.startswith("Bi ")])==6 and set(M).issubset(common) and "Equal" in common
for stand in common:assert all(np.array_equal(g[g.stand==stand][S].iloc[0],D[SY[0]][D[SY[0]].stand==stand][S].iloc[0]) for g in D.values())
def iv(p,b):
    b=np.asarray(b,float);z=b[np.isfinite(b)]
    return {"estimate":float(p) if np.isfinite(p) else None,"lo":float(np.quantile(z,.025)) if len(z) else None,"hi":float(np.quantile(z,.975)) if len(z) else None,"valid_draws":int(len(z))}
def div(a,b):
    a=np.asarray(a);b=np.asarray(b)
    return np.divide(a,b,out=np.full(np.broadcast_shapes(a.shape,b.shape),np.nan),where=b>0)
def pair_values(g,stand,hs,cols):
    q=g[(g.stand==stand)&g.harvest.isin(hs)]
    w=q.pivot(index="pair_id",columns=["harvest","drought"],values=cols).reindex(columns=pd.MultiIndex.from_product([cols,hs,[0,1]]))
    f=w.dropna()
    # Summed nonoverlapping harvest amounts; shape pair x treatment x endpoint.
    a=f.to_numpy(float).reshape(len(f),len(cols),len(hs),2).sum(2).transpose(0,2,1)
    return list(f.index),a,list(w.index.difference(f.index))
def weights(stand,ids,source,store):
    # exact same Zurich pair IDs use same resampled indices across years;
    # otherwise a separate support-specific draw, never imply independent site replication.
    key=(source,stand,tuple(ids))
    if key not in store:store[key]=rng.integers(len(ids),size=(B,len(ids)))
    return store[key]
def mean_draw(a,ix):
    return np.concatenate([a.mean(0)[None],a[ix].mean(1)],axis=0)


prior=json.loads(pathlib.Path("results/swiss_mixture_mass_at_risk_v1_20261206.json").read_text())
F=[s for s in common if s.startswith("Bi ")]
root={"Lp":"shallow","Tr":"shallow","Ci":"deep","Tp":"deep"}
nitrogen={"Lp":"nonlegume","Ci":"nonlegume","Tr":"legume","Tp":"legume"}
store={};draws={};halves={};points={};checks=[];records=[];support={}
def calc(vals,prop,sy):
    rr=[];vv=[]
    for stand in F:
        ss=[s for s in S if prop.loc[stand,s]>0];assert len(ss)==2
        a=vals[stand]
        for s,t in [ss,ss[::-1]]:
            i=S.index(s);j=S.index(t)
            c=a[:,0,i];d=a[:,1,i];mc=vals["Mono "+s][:,0,i];md=vals["Mono "+s][:,1,i]
            pc=vals["Mono "+t][:,0,j];pd=vals["Mono "+t][:,1,j]
            r=div(md-mc,mc);net=d-c;ctx=net-c*r
            v=np.stack([net,ctx,div(net,mc),div(ctx,mc),div(a[:,1,j]-a[:,0,j],pc),div(pd-pc,pc),r],axis=-1)
            rr.append(dict(site_year=sy,stand=stand,focal=s,partner=t,cross_root=root[s]!=root[t],cross_N=nitrogen[s]!=nitrogen[t]))
            vv.append(v)
    return rr,np.stack(vv,axis=1)
MET=["actual_net","context","scaled_net","scaled_context","partner_net_scaled","partner_mono_change","focal_mono_change"]
def contrast(rows,v,trait):
    # Each focal has two cross and one same partner on each of the two axes.
    z=[]
    for s in S:
        c=[i for i,r in enumerate(rows) if r["focal"]==s and r[trait]];a=[i for i,r in enumerate(rows) if r["focal"]==s and not r[trait]]
        assert len(c)==2 and len(a)==1
        z.append(v[:,c,:4].mean(axis=1)-v[:,a,:4].mean(axis=1))
    return np.mean(z,axis=0)
def pack(x):
    ok=np.isfinite(x).all(axis=1)
    if not ok[0] or ok[1:].sum()<.95*B:return {"status":"unresolved","valid":int(ok[1:].sum())}
    return {"status":"estimated","effects":{m:iv(x[0,j],x[1:,j][ok[1:]]) for j,m in enumerate(MET[:4])}}
for sy in SY:
    g=D[sy];old=prior["site_years"][sy];hs=old["harvests"];prop=g.groupby("stand")[S].first()
    vals={};half=[{},{}];support[sy]={}
    for st in common:
        ids,a,ex=pair_values(g,st,hs,["DMY_"+s for s in S])
        assert list(map(int,ids))==old["support"][st] and len(ids)>=2
        support[sy][st]=list(map(int,ids))
        vals[st]=mean_draw(a,weights(st,ids,"Zuerich" if sy.startswith("Zuerich") else sy,store))
        for h in range(2):half[h][st]=a[h::2].mean(0)[None]
    rows,v=calc(vals,prop,sy);points[sy]=(rows,v)
    halves[sy]=[calc(h,prop,sy)[1][0] for h in half]
    z={r["stand"]+"_"+r["species"]:r["effects"] for r in old["species"] if r["stand"] in F}
    for i,r in enumerate(rows):
        a=z[r["stand"]+"_"+r["focal"]]
        for j,k in enumerate(MET[:2]):
            err=abs(v[0,i,j]-a[k]["estimate"]);assert err<1e-8;checks.append(float(err))
        records.append({**r,**dict(zip(MET,map(float,v[0,i])))})
    draws[sy]={t:contrast(rows,v,t) for t in ["cross_root","cross_N"]}
assert support[SY[1]]==support[SY[2]]
weights_sy={SY[0]:.5,SY[1]:.25,SY[2]:.25}
pool={t:pack(sum(weights_sy[sy]*draws[sy][t] for sy in SY)) for t in ["cross_root","cross_N"]}
site={sy:{t:pack(v) for t,v in z.items()} for sy,z in draws.items()}
# Separate plot halves, centre within focal x site-year; all directional cases retained.
def association(pred,out,keep_sy=SY,keep_focal=S):
    X=[];Y=[];W=[]
    for sy in keep_sy:
        rows,_=points[sy];p=pred[sy];q=out[sy]
        for s in keep_focal:
            ix=[i for i,r in enumerate(rows) if r["focal"]==s]
            a=p[ix];b=q[ix]
            if not (np.isfinite(a).all() and np.isfinite(b).all()):return {"status":"unresolved_half_denominator"}
            X.extend(a-a.mean());Y.extend(b-b.mean());W.extend([weights_sy[sy]/(len(keep_focal)*len(ix))]*len(ix))
    x=np.array(X);y=np.array(Y);w=np.array(W);xx=np.sum(w*x*x);yy=np.sum(w*y*y)
    if min(xx,yy)<=1e-15:return {"status":"unresolved_variance"}
    xy=np.sum(w*x*y);return {"status":"estimated","r":float(xy/np.sqrt(xx*yy)),"slope":float(xy/xx),"directions":len(x)}
assoc={}
for h in [0,1,"same"]:
    for predictor,j in [("realized_partner",4),("mono_partner",5)]:
        p={sy:(points[sy][1][0,:,j] if h=="same" else halves[sy][h][:,j]) for sy in SY}
        q={sy:(points[sy][1][0,:,3] if h=="same" else halves[sy][1-h][:,3]) for sy in SY}
        assoc[str(h)+"_"+predictor]={"all":association(p,q),"site_year":{sy:association(p,q,[sy]) for sy in SY},"omit_year":{sy:association(p,q,[z for z in SY if z!=sy]) for sy in SY},"omit_species":{s:association(p,q,SY,[z for z in S if z!=s]) for s in S}}
out={"schema":"kanso.swiss_neighbour_root_class.v1","source_item":receipt["eth"]["item_uuid"],"root_classes":root,"N_classes":nitrogen,"support":support,"point_reproduction_max_error":max(checks),"point_checks":len(checks),"pool":pool,"site_year":site,"association":assoc,"species_neighbour_rows":records,"scope":"four nominal root/N classes, 6 binary compositions, two sites; exploratory; not measured roots or causal competition","new_confirmatory_endpoints":0}
pd.DataFrame(records).to_csv(OUT/"directed_species_neighbour.csv",index=False)
(OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print("NEIGHBOUR_JSON",json.dumps(out,allow_nan=False),flush=True)
