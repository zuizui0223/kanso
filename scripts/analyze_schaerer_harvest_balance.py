#!/usr/bin/env python3
"""Paired field harvest accounting and complete-box transplant history contrasts."""
import pathlib,hashlib,json
import numpy as np,pandas as pd
SRC=pathlib.Path("build/swiss_sources/figshare");ETH=pathlib.Path("build/swiss_verified");OUT=pathlib.Path("build/schaerer");OUT.mkdir(parents=True,exist_ok=True)
lock=json.loads(pathlib.Path("results/swiss_measured_yield_schema_20261206.json").read_text())
rec=json.loads(pathlib.Path("results/swiss_yield_source_preflight_20261206.json").read_text())
for f in rec["figshare"]["files"]:assert hashlib.sha256((SRC/f["file"]).read_bytes()).hexdigest()==f["sha256"]
for f in lock["eth"]["files"]:assert hashlib.sha256((ETH/f["file"]).read_bytes()).hexdigest()==f["sha256"]
B=5000;rng=np.random.default_rng(20261206)
def iv(p,d):
    q=np.asarray(d,float);q=q[np.isfinite(q)]
    return dict(estimate=float(p) if np.isfinite(p) else None,lo=float(np.quantile(q,.025)) if len(q) else None,hi=float(np.quantile(q,.975)) if len(q) else None,valid_draws=int(len(q)))
def ratio(a,b):
    return np.divide(a,b,out=np.full(np.broadcast_shapes(np.shape(a),np.shape(b)),np.nan),where=np.asarray(b)>0)
def draw(arr):
    i=rng.integers(len(arr),size=(B,len(arr)))
    return arr.mean(0),arr[i].mean(1)
def pair(a,b):
    return (a[0]+b[0])/2,(a[1]+b[1])/2
f=pd.read_excel(SRC/"02.supporting_data_field.xlsx",sheet_name="Data").rename(columns={"N-fertilization":"N","drought_treatment":"water","aboveground_productivity":"y"})
assert len(f)==96 and f["plot"].nunique()==32 and f.block.nunique()==16
assert set(f.regrowth)=={3,4,5,6} and set(f.N)=={"no","yes"} and set(f.water)=={"control","drought"}
assert not f.duplicated(["plot","regrowth"]).any() and f.y.notna().all() and (f.y>=0).all()
assert f.groupby("plot")[["N","block","water"]].nunique().eq(1).all().all()
assert f.groupby("block").N.nunique().eq(1).all()
assert f[["block","plot","water"]].drop_duplicates().groupby(["block","water"]).size().eq(1).all()
fi=f.pivot(index=["N","block"],columns=["regrowth","water"],values="y").reindex(columns=pd.MultiIndex.from_product([[3,4,5,6],["control","drought"]]))
complete=fi.dropna()
support={n:{"all_blocks":len(fi.loc[n]),"complete_blocks":len(complete.loc[n]) if n in complete.index.get_level_values(0) else 0,"complete_block_ids":[int(x) for x in complete.loc[n].index] if n in complete.index.get_level_values(0) else []} for n in ["no","yes"]}
def fieldstats(a):
    c=a[...,0];d=a[...,1];z=d-c
    L=-z[...,:2].sum(-1);R=z[...,2:].sum(-1)
    return {"control_harvests":c,"drought_harvests":d,"harvest_differences":z,"loss_during":L,"excess_after":R,"net":R-L,"offset_ratio":ratio(R,L),"first_recovery_excess":z[...,2],"second_recovery_excess":z[...,3],"second_minus_first_recovery_excess":z[...,3]-z[...,2]}
def pack(p,b,fun):
    a=fun(p);d=fun(b);return {k:([iv(v,d[k][:,j]) for j,v in enumerate(a[k])] if np.ndim(a[k]) else iv(a[k],d[k])) for k in a}
field={"support":support,"status":"unresolved_support"}
if min(z["complete_blocks"] for z in support.values())>=3:
    a={n:draw(complete.loc[n].to_numpy().reshape(-1,4,2)) for n in ["no","yes"]}
    field.update(status="estimated",panels={n:pack(*z,fieldstats) for n,z in {**a,"all":pair(a["no"],a["yes"])}.items()})
    st0=fieldstats(a["no"][0]);st1=fieldstats(a["yes"][0]);bt0=fieldstats(a["no"][1]);bt1=fieldstats(a["yes"][1]);field["N_yes_minus_no"]={k:iv(st1[k]-st0[k],bt1[k]-bt0[k]) for k in ["loss_during","excess_after","net","offset_ratio"]}
    x=fieldstats(pair(a["no"],a["yes"])[0]);assert abs(x["loss_during"]-x["excess_after"]+x["net"])<1e-9
    field["complete_block_rows"]=[{"N":n,"block":int(k),**{a:float(v) for a,v in fieldstats(row.to_numpy().reshape(4,2)).items() if np.ndim(v)==0 and np.isfinite(v)}} for (n,k),row in complete.iterrows()]
acute=fi.loc[:,pd.IndexSlice[[3,4],:]].dropna()
assert len(acute)==16
field["acute_full16"]={}
for n in ["no","yes"]:
    p,b=draw(acute.loc[n].to_numpy().reshape(-1,2,2))
    field["acute_full16"][n]={"blocks":len(acute.loc[n]),"loss":iv(-(p[:,1]-p[:,0]).sum(),-(b[:,:,1]-b[:,:,0]).sum(-1))}
t=pd.read_excel(SRC/"01.supporting_data_transplantation.xlsx",sheet_name="Data").rename(columns={"N-fertilization":"N","soil_treatment":"soil","plant_treatment":"plant","aboveground_productivity":"y"})
assert len(t)==128 and t.pot.nunique()==64 and t.box.nunique()==16 and t.y.notna().sum()==124 and set(t.box)==set(f.block)
assert set(t.regrowth)=={1,2} and set(t.N)=={"no","yes"} and set(t.soil)==set(t.plant)=={"Ctr","DRW"}
assert not t.duplicated(["pot","regrowth"]).any()
assert t.groupby("pot")[["box","N","soil","plant"]].nunique().eq(1).all().all()
assert t.groupby("box").N.nunique().eq(1).all()
assert (t[["box","soil","plant","pot"]].drop_duplicates().groupby(["box","soil","plant"]).size()==1).all()
assert t.groupby("box").pot.nunique().eq(4).all()
assert (t.y.dropna()>=0).all()
a=t.pivot(index=["N","box"],columns=["regrowth","soil","plant"],values="y").reindex(columns=pd.MultiIndex.from_product([[1,2],["Ctr","DRW"],["Ctr","DRW"]]))
full=a.dropna()
def transstats(x):
    cc=x[...,0,0];cd=x[...,0,1];dc=x[...,1,0];dd=x[...,1,1]
    sc=dc-cc;sd=dd-cd;pc=cd-cc;pdiff=dd-dc
    soil=(sc+sd)/2;plant=(pc+pdiff)/2;inter=dd-dc-cd+cc;net=dd-cc
    assert np.max(abs(net-soil-plant))<1e-9
    vals={"CC":cc,"CD":cd,"DC":dc,"DD":dd,"soil_when_control_plant":sc,"soil_when_drought_plant":sd,"plant_when_control_soil":pc,"plant_when_drought_soil":pdiff,"soil":soil,"plant":plant,"interaction":inter,"net":net}
    # Each array last dimension is regrowth; report both periods and total + change.
    return {k:np.concatenate([v,v.sum(axis=-1)[...,None],(v[...,1]-v[...,0])[...,None]],axis=-1) for k,v in vals.items()}
trans={"status":"unresolved_support","support":{n:{"all_boxes":len(a.loc[n]),"complete_boxes":len(full.loc[n]) if n in full.index.get_level_values(0) else 0,"excluded_boxes":[int(k) for k in a.loc[n].index.difference(full.loc[n].index)] if n in full.index.get_level_values(0) else [int(k) for k in a.loc[n].index]} for n in ["no","yes"]},"effect_order":["regrowth1","regrowth2","sum","regrowth2_minus_1"]}
if min(z["complete_boxes"] for z in trans["support"].values())>=3:
    arr={n:draw(full.loc[n].to_numpy().reshape(-1,2,2,2)) for n in ["no","yes"]}
    trans.update(status="estimated",panels={n:pack(*z,transstats) for n,z in {**arr,"all":pair(arr["no"],arr["yes"])}.items()})
trans["first_full16"]={}
for n in ["no","yes"]:
    q=a.loc[n,pd.IndexSlice[1,:,:]].dropna();assert len(q)==8
    p,b=draw(q.to_numpy().reshape(-1,2,2))
    pp=np.stack([p,p],axis=-3);bb=np.stack([b,b],axis=-3)
    ps=transstats(pp);bs=transstats(bb)
    trans["first_full16"][n]={k:iv(ps[k][0],bs[k][:,0]) for k in ps}
trans["available_cell_means"]=t.groupby(["N","regrowth","soil","plant"],observed=True).y.agg(["size","count","mean"]).reset_index().to_dict("records")
# Source-only ETH structure, no yield values printed. Read README and literal design IDs.
readme=(ETH/"README_for_Alou_et_al_2026_Grassland_diversity_drought_exp.txt").read_text(encoding="utf-8-sig",errors="replace")
es={}
for f in lock["eth"]["files"]:
    if not f["file"].endswith(".csv"):continue
    d=pd.read_csv(ETH/f["file"],sep=None,engine="python")
    fields=[c for c in d if not c.startswith("DMY")]
    es[f["file"]]={"rows":len(d),"design_levels":{c:sorted(map(str,d[c].dropna().unique())) for c in fields if d[c].nunique()<=40},"harvest_support":d.groupby(["site_year","harvest","drought"],observed=True).size().reset_index(name="n").to_dict("records"),"missing_counts":d.isna().sum().to_dict(),"n_unique_plots":int(d[["site_year","plot_no"]].drop_duplicates().shape[0]),"duplicate_site_year_plot_harvest":int(d.duplicated(["site_year","plot_no","harvest"]).sum())}
res={"schema":"kanso.schaerer_field_transplant_balance.v1","field":field,"transplant":trans,"eth_structural_receipt":{"readme":readme,"files":es},"scope":"nonoverlapping field harvested yield and separate pot biomass, one experimental context, not species replacement","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(res,indent=2,allow_nan=False,ensure_ascii=False)+"\n")
print("SCHAERER_JSON",json.dumps(res,allow_nan=False,ensure_ascii=False),flush=True)
