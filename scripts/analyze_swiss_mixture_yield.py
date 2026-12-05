#!/usr/bin/env python3
"""Observed harvested yield vs sowing-proportion-weighted monocultures."""
import pathlib,hashlib,json
import numpy as np
import pandas as pd
SRC=pathlib.Path("build/swiss_verified");OUT=pathlib.Path("build/swiss_mixture");OUT.mkdir(parents=True,exist_ok=True)
receipt=json.loads(pathlib.Path("results/swiss_measured_yield_schema_20261206.json").read_text())
for x in receipt["eth"]["files"]:
    assert hashlib.sha256((SRC/x["file"]).read_bytes()).hexdigest()==x["sha256"]
S=["Lp","Ci","Tr","Tp"];M=["Mono "+s for s in S]
SY=["Taenikon 2011","Zuerich 2012","Zuerich 2013"]
B=5000;rng=np.random.default_rng(202612061)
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
def total_metrics(actual,expected):
    c,d=actual[:,0,0],actual[:,1,0];ec,ed=expected[:,0,0],expected[:,1,0]
    oc=c-ec;od=d-ed;delta=(d-c)-(ed-ec)
    assert np.max(abs(delta-(od-oc)))<1e-8
    return {"control":c,"drought":d,"expected_control":ec,"expected_drought":ed,"over_control":oc,"over_drought":od,"over_change":delta,"actual_deficit":c-d,"expected_deficit":ec-ed,"deficit_difference":(c-d)-(ec-ed),"actual_fractional_loss":div(c-d,c),"expected_fractional_loss":div(ec-ed,ec),"fractional_loss_difference":div(c-d,c)-div(ec-ed,ec)}
def pack(z):return {k:iv(v[0],v[1:]) for k,v in z.items()}
def site_summary(mm,expected,stands,comps,mode):
    result={};raw={}
    for name,ss in comps.items():
        # equal composition weight for category; loss fraction from mean masses, not average plot ratio.
        a=np.stack([mm[s] for s in ss]).mean(0);e=np.stack([expected[s] for s in ss]).mean(0)
        z=total_metrics(a,e);result[name]=pack(z);raw[name]=(a,e)
    return result,raw
totals={};totalraw={};spp={};sppraw={};stored={};identity={};support=[]
for sy in SY:
    g=D[sy];hs=sorted(map(int,g.harvest.unique()));src="Zuerich" if sy.startswith("Zuerich") else sy
    stands=sorted(g.stand.unique());prop=g.groupby("stand")[S].first()
    mm={};meta={}
    for stand in stands:
        ids,a,excluded=pair_values(g,stand,hs,["DMY"])
        assert len(ids)>=2 and not excluded
        ix=weights(stand,ids,src,stored);mm[stand]=mean_draw(a,ix)
        meta[stand]={"pairs":len(ids),"pair_ids":[int(x) for x in ids]}
    identity[sy]={"stand_support":meta,"plot_count":int(g.plot_no.nunique()),"harvests":hs}
    ex={s:sum(prop.loc[s,i]*mm["Mono "+i] for i in S) for s in stands}
    cats={"monocultures":M,"binary":sorted(s for s in common if s.startswith("Bi ")),"equal_four":["Equal"]}
    if len(stands)>len(common):cats["dominant_four"]=[s for s in stands if s.startswith("Domi ")]
    su,raw=site_summary(mm,ex,stands,cats,"total")
    totals[sy]={"categories":su,"stands":{s:pack(total_metrics(mm[s],ex[s])) for s in stands}};totalraw[sy]=raw
    cols=["DMY_"+s for s in S]+["DMY_Us"]+(["DMY_Dd"] if "DMY_Dd" in g else [])
    # Select harvests solely by availability of complete measured component rows.
    elig=[];hmeta=[]
    for h in hs:
        counts={}
        for stand in common:
            z=g[(g.stand==stand)&(g.harvest==h)]
            counts[stand]=[int(z[z.drought==a][cols].notna().all(axis=1).sum()) for a in [0,1]]
        ok=min(v for z in counts.values() for v in z)>=2
        hmeta.append({"harvest":int(h),"min_complete_per_arm":min(v for z in counts.values() for v in z),"eligible":ok,"counts":counts})
        if ok:elig.append(h)
    info={"eligible_harvests":elig,"all_harvests":hs,"harvest_support":hmeta,"status":"unresolved_support","stand_support":{}}
    if not elig:
        spp[sy]=info;continue
    vals={}
    for stand in common:
        ids,a,excluded=pair_values(g,stand,elig,["DMY"]+cols)
        info["stand_support"][stand]={"pairs":len(ids),"pair_ids":[int(x) for x in ids],"excluded":[int(x) for x in excluded]}
        if len(ids)<2:continue
        assert np.isfinite(a).all() and (a>=0).all()
        vals[stand]=mean_draw(a,weights(stand,ids,src,stored))
    if len(vals)!=len(common):
        spp[sy]=info;continue
    info["status"]="estimated";info["full_season"]=elig==hs
    rawrows=[];stand_sums={};raws={}
    for stand in common:
        p=prop.loc[stand,S].to_numpy(float);a=vals[stand];mask=p>0
        # species component expectation uses same-species monoculture yield,
        # while total whole-plot expectation uses whole monoculture yield.
        e=np.zeros_like(a)
        e[:,:,0]=sum(p[i]*vals["Mono "+s][:,:,0] for i,s in enumerate(S))
        for i,s in enumerate(S):e[:,:,i+1]=p[i]*vals["Mono "+s][:,:,i+1]
        for j in range(5,a.shape[-1]):e[:,:,j]=sum(p[i]*vals["Mono "+s][:,:,j] for i,s in enumerate(S))
        ar=a[:,1,1:5]-a[:,0,1:5];er=e[:,1,1:5]-e[:,0,1:5]
        ar=ar[:,mask];er=er[:,mask]
        ag=np.maximum(ar,0).sum(1);al=np.maximum(-ar,0).sum(1);eg=np.maximum(er,0).sum(1);el=np.maximum(-er,0).sum(1)
        z={"actual_gain":ag,"actual_loss":al,"expected_gain":eg,"expected_loss":el,"actual_net":ag-al,"expected_net":eg-el,"interaction_drought_contrast":(ag-al)-(eg-el),"actual_offset_ratio":div(ag,al),"expected_offset_ratio":div(eg,el),"offset_ratio_difference":div(ag,al)-div(eg,el),"whole_plot_contrast":a[:,1,0]-a[:,0,0],"sown_species_contrast":ar.sum(1),"unsown_contrast":a[:,1,5]-a[:,0,5],"subplot_component_sum_minus_whole_control":a[:,0,1:].sum(1)-a[:,0,0],"subplot_component_sum_minus_whole_drought":a[:,1,1:].sum(1)-a[:,1,0]}
        if len(cols)==6:z["dead_contrast"]=a[:,1,6]-a[:,0,6]
        stand_sums[stand]=pack(z);raws[stand]=z
        for i,s in enumerate(S):
            if not mask[i]:continue
            ac,ad=a[:,0,i+1],a[:,1,i+1];ec,ed=e[:,0,i+1],e[:,1,i+1]
            rawrows.append({"stand":stand,"species":s,"sown_proportion":float(p[i]),"estimates":pack({"control":ac,"drought":ad,"expected_control":ec,"expected_drought":ed,"actual_contrast":ad-ac,"expected_contrast":ed-ec,"interaction_drought_contrast":ad-ac-ed+ec,"actual_fractional_loss":div(ac-ad,ac),"expected_fractional_loss":div(ec-ed,ec),"fractional_loss_difference":div(ac-ad,ac)-div(ec-ed,ec)})})
    cs={}
    for name,ss in cats.items():
        if not set(ss).issubset(common):continue
        ks=list(raws[ss[0]])
        z={k:np.stack([raws[s][k] for s in ss]).mean(0) for k in ks if k not in ["actual_offset_ratio","expected_offset_ratio","offset_ratio_difference"]}
        z["actual_offset_ratio"]=div(z["actual_gain"],z["actual_loss"]);z["expected_offset_ratio"]=div(z["expected_gain"],z["expected_loss"]);z["offset_ratio_difference"]=z["actual_offset_ratio"]-z["expected_offset_ratio"]
        cs[name]=pack(z)
    info.update(categories=cs,stands=stand_sums,individual_species=rawrows);spp[sy]=info
# Verify Zurich physical-pair IDs and composition before sharing bootstrap indices.
z1=D["Zuerich 2012"][["pair_id","stand","drought","plot_no"]].drop_duplicates().sort_values(["pair_id","drought"]).reset_index(drop=True)
z2=D["Zuerich 2013"][["pair_id","stand","drought","plot_no"]].drop_duplicates().sort_values(["pair_id","drought"]).reset_index(drop=True)
same=z1.equals(z2)
# Do not report pooled bootstrap unless physical pair IDs genuinely recur.
pool={}
if same:
    for k in ["monocultures","binary","equal_four"]:
        a,e=[.5*totalraw[SY[0]][k][i]+.25*(totalraw[SY[1]][k][i]+totalraw[SY[2]][k][i]) for i in [0,1]]
        pool[k]=pack(total_metrics(a,e))
result={"schema":"kanso.swiss_mixture_yield.v1","source_head":receipt["eth"]["item_uuid"],"site_years":SY,"total_rows":sum(len(g) for g in D.values()),"common_stands":common,"identity":identity,"zurich_same_physical_pairs_across_years":bool(same),"seasonal_total_yield":totals,"equal_site_pool":pool,"species_yield":spp,"scope":"whole seasonal harvested yield kg/ha; subplot species values on common observed cuts, not estimated recovery phase; two sites; no individual mechanism","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__)))+"\n")
print("MIXTURE_JSON",json.dumps(result,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))),flush=True)
