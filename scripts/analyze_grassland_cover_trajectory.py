import hashlib,json,pathlib,numpy as np,pandas as pd,pyreadr
src=pathlib.Path("build/grassland_schema/all_data.RData");out=pathlib.Path("build/grassland_cover");out.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(src.read_bytes()).hexdigest()=="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
objs=pyreadr.read_r(str(src));a=objs["com_biomass"].copy();c=objs["com_cover"].copy()
assert len(a)==764 and len(c)==758
a["year"]=a.year.map({"1st":1,"2nd":2,"3rd":3,"4th":4});c["year"]=pd.to_numeric(c.year)
keys=["country","site","block","year","trt"]
for d,v in [(a,"biomass"),(c,"comcover")]:
    assert not d[keys].isna().any().any() and not d.duplicated(keys).any()
    assert set(d.year)=={1,2,3,4} and set(d.trt)=={"Control","Drought"}
    assert np.isfinite(d[v]).all() and (d[v]>=0).all()
m=a[keys+["biomass"]].merge(c[keys+["comcover"]],on=keys,how="outer",validate="one_to_one",indicator=True)
assert m.groupby("site").country.nunique().eq(1).all()
sites={"CN":["ERG","MUR","TAR","URA","XLL","XLS"],"US":["CHY","HYS","KNZ","SBK","SBL","SGS"]}
assert set(m.site)==set(sum(sites.values(),[]))
rng=np.random.default_rng(20261206);B=5000
names=["ANPP","cover","ANPP_per_cover"]
def calc(a):
    # complete block x year x arm x endpoint; mean over blocks
    z=a.mean(axis=-4)
    assert (z>0).all()
    rr=np.log(z[...,1,:]/z[...,0,:])
    rr=np.concatenate([rr,(rr[...,0]-rr[...,1])[...,None]],axis=-1)
    e=rr[...,:2,:].mean(axis=-2);l=rr[...,2:,:].mean(axis=-2)
    return np.stack([e,l,l-e],axis=-2)
def pack(x,b):
    assert np.max(np.abs(b[...,0]-b[...,1]-b[...,2]))<1e-10
    return {n:{p:{"estimate":float(x[i,j]),"lo":float(np.quantile(b[:,i,j],.025)),"hi":float(np.quantile(b[:,i,j],.975))} for i,p in enumerate(["early","late","late_minus_early"])} for j,n in enumerate(names)}
rows=[];annual=[];draws={};points={}
for g,ss in sites.items():
    for s in ss:
        d=m[m.site==s];assert set(d.country)=={g}
        w=d.pivot(index="block",columns=["year","trt"],values=["biomass","comcover"])
        w=w.reindex(columns=pd.MultiIndex.from_product([["biomass","comcover"],range(1,5),["Control","Drought"]]))
        f=w.dropna();assert len(f)>=4
        x=f.to_numpy(float).reshape(-1,2,4,2).transpose(0,2,3,1)
        p=calc(x);b=calc(x[rng.integers(len(x),size=(B,len(x)))])
        points[s]=p;draws[s]=b
        row={"site":s,"country":g,"n_blocks":len(f),"excluded_blocks":w.index.difference(f.index).tolist(),"effects":pack(p,b)}
        rows.append(row)
        for i,y in enumerate(x.mean(axis=0)):
            annual.append({"site":s,"country":g,"year":i+1,"control_ANPP":float(y[0,0]),"drought_ANPP":float(y[1,0]),"control_cover":float(y[0,1]),"drought_cover":float(y[1,1])})
def pool(ss):
    p=np.stack([points[s] for s in ss]).mean(0);b=np.stack([draws[s] for s in ss],axis=1);idx=rng.integers(len(ss),size=(B,len(ss)));b=b[np.arange(B)[:,None],idx].mean(1)
    return {"n_sites":len(ss),"effects":pack(p,b),"negative_shift_sites":{n:int(sum(points[s][2,j]<0 for s in ss)) for j,n in enumerate(names)},"leave_one_site_out_shift":{s:{n:float(np.stack([points[t] for t in ss if t!=s]).mean(0)[2,j]) for j,n in enumerate(names)} for s in ss}}
summary={"schema":"kanso.grassland_cover_trajectory.v1","complete_blocks":sum(r["n_blocks"] for r in rows),"matched_arm_year_rows":int((m._merge=="both").sum()),"merge_counts":{k:int(v) for k,v in m._merge.value_counts().items()},"sites":rows,"pools":{g:pool(ss) for g,ss in {**sites,"all":sum(sites.values(),[])}.items()},"scope":"sustained drought, matched community cover and ANPP; no causal mechanism; no rewetting data","new_confirmatory_endpoints":0}
(out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False));pd.DataFrame(annual).to_csv(out/"annual.csv",index=False)
print("COVER_TRAJECTORY_JSON",json.dumps(summary,allow_nan=False))
