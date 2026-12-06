#!/usr/bin/env python3
"""Observed harvested yield vs sowing-proportion-weighted monocultures."""
import pathlib,hashlib,json
import numpy as np
import pandas as pd
SRC=pathlib.Path("build/swiss_verified");OUT=pathlib.Path("build/swiss_mass_at_risk");OUT.mkdir(parents=True,exist_ok=True)
receipt=json.loads(pathlib.Path("results/swiss_measured_yield_schema_20261206.json").read_text())
for x in receipt["eth"]["files"]:
    assert hashlib.sha256((SRC/x["file"]).read_bytes()).hexdigest()==x["sha256"]
S=["Lp","Ci","Tr","Tp"];M=["Mono "+s for s in S]
SY=["Taenikon 2011","Zuerich 2012","Zuerich 2013"]
B=5000;rng=np.random.default_rng(202612062)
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

prior=json.loads(pathlib.Path("results/swiss_mixture_yield_v1_20261206.json").read_text())
assert prior["total_rows"]==1170 and prior["zurich_same_physical_pairs_across_years"]
assert prior["common_stands"]==common
F=["Bi Ci-Tp","Bi Ci-Tr","Bi Lp-Ci","Bi Lp-Tp","Bi Lp-Tr","Bi Tr-Tp","Equal"]
CATS={"binary":F[:6],"equal_four":["Equal"]}
store={};raw={};result={};halves={};checks=[];allrows=[]
def stats(c,d,mc,md,p):
    # draw x species, mc/md: matching same-species mono yields; retain explicit zeros in mixture.
    e=mc*p
    ok=(mc>0).all(-1)&(e.sum(-1)>0)
    r=np.divide(md-mc,mc,out=np.full_like(mc,np.nan),where=mc>0)
    k=np.divide(c.sum(-1),e.sum(-1),out=np.full(len(c),np.nan),where=e.sum(-1)>0)
    a=d-c;ex=e*r;z=c*r
    scale=(k[:,None]-1)*ex
    alloc=(c-k[:,None]*e)*r
    ctx=a-z
    err=np.abs((a-ex)-(scale+alloc+ctx))
    assert np.nanmax(err)<1e-8
    out={"actual_control":c.sum(-1),"expected_control":e.sum(-1),"actual_drought":d.sum(-1),"actual_net":a.sum(-1),"expected_net":ex.sum(-1),"reweighted_net":z.sum(-1),"total_difference":(a-ex).sum(-1),"scale":scale.sum(-1),"allocation":alloc.sum(-1),"context":ctx.sum(-1)}
    for name,v in [("actual",a),("expected",ex),("reweighted",z)]:
        out[name+"_gain"]=np.maximum(v,0).sum(-1);out[name+"_loss"]=np.maximum(-v,0).sum(-1)
    for v in out.values():v[~ok]=np.nan
    details={name:v for name,v in [("c",c),("d",d),("e",e),("mono_c",mc),("mono_d",md),("mono_fractional_change",r),("actual_net",a),("expected_net",ex),("reweighted_net",z),("scale",scale),("allocation",alloc),("context",ctx)]}
    for v in details.values():
        v[~ok,:]=np.nan
    return out,details,ok,float(np.nanmax(err))
def pack_dict(z):
    assert z["actual_net"].ndim==1
    ok=np.isfinite(np.column_stack(list(z.values()))).all(-1)
    if not ok[0] or ok[1:].sum()<.95*B:
        return {"status":"unresolved_mono_denominator","valid_draws":int(ok[1:].sum())}
    q={k:iv(v[0],v[1:][ok[1:]]) for k,v in z.items()}
    for k in ["actual","expected","reweighted"]:
        v=div(z[k+"_gain"],z[k+"_loss"])
        q[k+"_offset"]=iv(v[0],v[1:][ok[1:]])
    assert np.nanmax(abs(z["actual_net"]-z["expected_net"]-z["scale"]-z["allocation"]-z["context"]))<1e-8
    return {"status":"estimated","valid_draws":int(ok[1:].sum()),"effects":q}
for sy in SY:
    g=D[sy];source="Zuerich" if sy.startswith("Zuerich") else sy
    old=prior["species_yield"][sy];assert old["status"]=="estimated"
    hs=old["eligible_harvests"];prop=g.groupby("stand")[S].first()
    vals={};points={};support={};sp_details=[];stand_res={};raw[sy]={}
    for stand in common:
        ids,a,excluded=pair_values(g,stand,hs,["DMY_"+s for s in S])
        assert list(map(int,ids))==old["stand_support"][stand]["pair_ids"]
        assert list(map(int,excluded))==old["stand_support"][stand]["excluded"]
        assert len(ids)>=2 and np.isfinite(a).all() and (a>=0).all()
        vals[stand]=mean_draw(a,weights(stand,ids,source,store));points[stand]=a
        support[stand]=list(map(int,ids))
    for stand in F:
        p=prop.loc[stand,S].to_numpy(float);use=p>0
        c=vals[stand][:,0,use].copy();d=vals[stand][:,1,use].copy()
        ss=[s for s in S if p[S.index(s)]>0]
        mc=np.column_stack([vals["Mono "+s][:,0,S.index(s)] for s in ss]);md=np.column_stack([vals["Mono "+s][:,1,S.index(s)] for s in ss])
        z,detail,ok,err=stats(c,d,mc,md,p[use])
        oldrows={x["species"]:x["estimates"] for x in old["individual_species"] if x["stand"]==stand}
        assert set(oldrows)==set(ss)
        for j,s in enumerate(ss):
            for new,oldkey in [("c","control"),("d","drought"),("actual_net","actual_contrast"),("expected_net","expected_contrast")]:
                diff=abs(float(detail[new][0,j])-oldrows[s][oldkey]["estimate"])
                assert diff<1e-8,(sy,stand,s,new,diff);checks.append(diff)
            r={"site_year":sy,"stand":stand,"species":s,"sowing_proportion":float(p[S.index(s)]),"effects":{k:iv(v[0,j],v[1:,j][ok[1:]]) for k,v in detail.items()} if ok[0] and ok[1:].sum()>=.95*B else {}}
            sp_details.append(r)
            if r["effects"]:allrows.append({"site_year":sy,"stand":stand,"species":s,**{k:v["estimate"] for k,v in r["effects"].items()}})
        raw[sy][stand]=z;stand_res[stand]=pack_dict(z)
    cats={}
    for k,stands in CATS.items():
        z={m:np.stack([raw[sy][s][m] for s in stands]).mean(0) for m in raw[sy][stands[0]]}
        cats[k]=pack_dict(z)
    signs=[]
    for h in range(2):
        h1={s:points[s][h::2].mean(0) for s in common}
        h2={s:points[s][1-h::2].mean(0) for s in common}
        rows=[]
        for stand in F:
            for i,s in enumerate(S):
                if prop.loc[stand,s]<=0:continue
                a=float(h1[stand][1,i]-h1[stand][0,i]);m=float(h1["Mono "+s][1,i]-h1["Mono "+s][0,i])
                b=float(h2[stand][1,i]-h2[stand][0,i]);n=float(h2["Mono "+s][1,i]-h2["Mono "+s][0,i])
                rows.append({"stand":stand,"species":s,"train_mix":a,"train_mono":m,"test_mix":b,"test_mono":n,"selected_gain":a>0,"selected_reversal":a>0 and m<0,"test_gain":b>0,"test_reversal":b>0 and n<0})
        cs={}
        for k,stands in CATS.items():
            rr=[r for r in rows if r["stand"] in stands];pos=[r for r in rr if r["selected_gain"]];rev=[r for r in rr if r["selected_reversal"]]
            cs[k]={"species_stand_cases":len(rr),"selected_gains":len(pos),"heldout_positive":sum(r["test_gain"] for r in pos),"selected_reversals":len(rev),"heldout_reversals":sum(r["test_reversal"] for r in rev),"heldout_signed_gain_yield":sum(r["test_mix"] for r in pos)/len(stands),"heldout_signed_reversal_yield":sum(r["test_mix"] for r in rev)/len(stands)}
        signs.append({"training_half":h,"categories":cs,"rows":rows})
    result[sy]={"harvests":hs,"support":support,"categories":cats,"stands":stand_res,"species":sp_details,"independent_pair_halves":signs}
z1=D["Zuerich 2012"][["pair_id","stand","drought","plot_no"]].drop_duplicates().sort_values(["pair_id","drought"]).reset_index(drop=True)
z2=D["Zuerich 2013"][["pair_id","stand","drought","plot_no"]].drop_duplicates().sort_values(["pair_id","drought"]).reset_index(drop=True)
assert z1.equals(z2)
assert result[SY[1]]["support"]==result[SY[2]]["support"]
pool={}
for k,stands in CATS.items():
    q={sy:{m:np.stack([raw[sy][s][m] for s in stands]).mean(0) for m in raw[sy][stands[0]]} for sy in SY}
    pool[k]=pack_dict({m:.5*q[SY[0]][m]+.25*(q[SY[1]][m]+q[SY[2]][m]) for m in q[SY[0]]})
out={"schema":"kanso.swiss_mixture_mass_at_risk.v1","source_item":receipt["eth"]["item_uuid"],"total_rows":1170,"site_years":result,"equal_site_pool":pool,"point_reproduction_max_error":max(checks),"n_point_checks":len(checks),"scope":"algebraic reference accounting on measured sown species yields, different harvest windows, no causal mediation or recovery-specific inference","new_confirmatory_endpoints":0}
pd.DataFrame(allrows).to_csv(OUT/"species_components.csv",index=False)
(OUT/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__)))+"\n")
print("MASS_AT_RISK_JSON",json.dumps(out,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))),flush=True)
