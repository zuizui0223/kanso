import hashlib,json
from pathlib import Path
import numpy as np,pandas as pd
O=Path("build/pooling_region");O.mkdir(parents=True,exist_ok=True)
src=list(Path("build/pooling").rglob("broad_primary_cells.csv"));assert len(src)==1
x=pd.read_csv(src[0]);j=json.loads(Path("results/fia_spatial_pooling_v1_20261208.json").read_text())
assert len(x)==204 and x.cell.nunique()==102 and not x.duplicated(["cell","dry"]).any()
assert (x.groupby("cell").lon.nunique()==1).all()
keys=["M","N","A_H","O_H","A_T","O_T"]
a=x.sort_values(["cell","dry"]);cells=sorted(a.cell.unique());v=np.stack([a[a.dry==g].set_index("cell").loc[cells,keys].to_numpy(float) for g in [0,1]],axis=1)
meta=a.drop_duplicates("cell").set_index("cell").loc[cells];east=meta.lon.to_numpy()>=-100;block=pd.Categorical(meta.block).codes
assert east.sum()==73 and (~east).sum()==29 and len(np.unique(block))==41
def metrics(w):
    if w[east].sum()<=0 or w[~east].sum()<=0:return None
    ret={}
    for g in [0,1]:
        ans=[]
        for ix in [east,~east]:
            z=np.average(v[ix,g],weights=w[ix],axis=0);m,n,ah,oh,at,ot=z
            assert m>0
            z={}
            for mode,aa,oo,k in [("H",ah,oh,2),("T",at,ot,4)]:
                cell=np.average(np.minimum(v[ix,g,k],v[ix,g,0]),weights=w[ix])
                allcap=min(aa,m);local=100*oo/m
                z.update({mode+"_local_pct":local,mode+"_cell_pct":100*cell/m,mode+"_all_pct":100*allcap/m,mode+"_cell_gap_pp":100*(cell-oo)/m,mode+"_all_gap_pp":100*(allcap-oo)/m})
            z["N"]=n;ans.append(z)
        ret[str(g)]={"east":ans[0],"west":ans[1],"east_minus_west":{k:ans[0][k]-ans[1][k] for k in ans[0]}}
    ret["dry_interaction"]={k:ret["1"]["east_minus_west"][k]-ret["0"]["east_minus_west"][k] for k in ret["1"]["east_minus_west"]}
    return ret
pt=metrics(np.ones(len(cells)))
for g in [0,1]:
    for reg in ["east","west"]:
        for k,p in pt[str(g)][reg].items():
            assert abs(p-j["broad_"+reg]["cell"]["groups"][str(g)][k.replace("_local_pct","_interval_pct")]["estimate"])<1e-8,(g,reg,k,p)
rng=np.random.default_rng(20261208)
def iv(p,d):
    d=np.asarray(d);return {"estimate":float(p),"lo":float(np.quantile(d,.025)) if len(d)>=1900 else None,"hi":float(np.quantile(d,.975)) if len(d)>=1900 else None,"valid_draws":len(d)}
out={"status":"complete","cell_table_sha256":hashlib.sha256(src[0].read_bytes()).hexdigest(),"source_run":48034444401,"east_cells":73,"west_cells":29,"new_sealed_284b_endpoints":0}
for lab,code in [("cell",np.arange(len(cells))),("block",block)]:
    n=int(code.max()+1);draw=[]
    for i in range(2000):
        z=metrics(rng.multinomial(n,np.repeat(1/n,n))[code])
        if z is not None:draw.append(z)
    out[lab]={"groups":{g:{reg:{k:iv(p,[z[g][reg][k] for z in draw]) for k,p in pt[g][reg].items()} for reg in pt[g]} for g in ["0","1"]},"dry_interaction":{k:iv(p,[z["dry_interaction"][k] for z in draw]) for k,p in pt["dry_interaction"].items()}}
(O/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("POOLING_REGION_RESULT",json.dumps(out,allow_nan=False),flush=True)
