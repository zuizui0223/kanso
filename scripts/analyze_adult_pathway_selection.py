"""Availability-fixed 11-state selection and adult budget diagnostic; no raw rerun."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from analyze_macro_adult_tree_pathways import fit,COMP
from analyze_macro_demographic_compensation import fit_province
ST={"AL":"01","KY":"21","ME":"23","MI":"26","MO":"29","NC":"37","NY":"36","OH":"39","PA":"42","SC":"45","WI":"55"}
R=Path("build/adult_selection"); R.mkdir(parents=True,exist_ok=True)
def hashpair(a,b):return hashlib.sha256((a+"|"+b).encode()).hexdigest()
def weight(d):return 1/d.groupby("pltID").pltID.transform("size").to_numpy(float)
def avg(d,keys):
    w=weight(d)
    return {k:float(np.average(d[k],weights=w)) for k in keys} if len(d) else {}
def count(d):return {"pairs":len(d),"plots":int(d.pltID.nunique()),"cells":int(d.cell.nunique())}
def budgets(d):
    ret={}
    for t in ["early","late"]:
        q=avg(d,[k+"_"+t for k in COMP])
        q={k:q[k+"_"+t] for k in COMP}
        g=q["S"]+q["R"]
        q["R_share_gross"]=q["R"]/g if g>0 else None
        q["large_mortality_share"]=q["M_large"]/q["M"] if q["M"]>0 else None
        q["linked_share_ingrowth"]=q["R_link"]/q["R"] if q["R"]>0 else None
        q["ordinary_gain_to_mortality"]=g/q["M"] if q["M"]>0 else None
        assert abs(q["N"]-q["S"]-q["R"]+q["M"])<1e-8
        ret[t]=q
    return ret
def main():
    dt={k:str for k in ["pltID","early_cn","late_cn","t0","province","cell"]}
    a=pd.read_csv(next(Path("build/fixed_input").rglob("fixed_pairs.csv")),dtype=dt)
    assert len(a)==43810
    a["pair"]=[hashpair(x,y) for x,y in zip(a.early_cn,a.late_cn)]
    assert not a.pair.duplicated().any()
    # Original Hogan metadata specifies UNITCD_STATECD_COUNTYCD_PLOT.
    spl=a.pltID.str.split("_")
    assert spl.map(len).eq(4).all()
    a["state_code"]=spl.str[1].str.zfill(2)
    a=a[a.state_code.isin(ST.values())].copy()
    a["state"]=a.state_code.map({v:k for k,v in ST.items()})
    audits=[];tables=[]
    for st in ST:
        root=Path("build/state_outputs")/("adult-pathways-state-"+st)
        aud=json.loads(next(root.rglob("audit.json")).read_text())
        assert aud["state"]==st and aud["status"]=="completed"
        d=pd.read_csv(next(root.rglob("pairs.csv")),dtype={k:str for k in ["pltID","pair","province","cell","state"]})
        assert len(d)==aud["complete_pairs"] and d.state.eq(st).all()
        assert int(a.state.eq(st).sum())==aud["prior_pairs_in_state"],(st,int(a.state.eq(st).sum()),aud["prior_pairs_in_state"])
        assert set(d.pair)<=set(a.loc[a.state.eq(st),"pair"])
        audits.append(aud);tables.append(d)
    d=pd.concat(tables,ignore_index=True)
    assert len(d)==5549 and len(a)==22084 and not d.pair.duplicated().any()
    j=d.merge(a,on="pair",suffixes=("_adult","_ref"),validate="one_to_one")
    for k in ["N","G","M","T"]:
        col=k+"_ref" if k in COMP else k
        # N and M overlap with adult columns, G and T do not.
        assert np.allclose(j["prior_"+k],j[col],rtol=1e-12,atol=1e-10),k
    for k in ["province","cell","state"]:
        assert j[k+"_adult"].equals(j[k+"_ref"]),k
    for k in ["x","duration","midgap"]:
        assert np.allclose(j[k+"_adult"],j[k+"_ref"],rtol=1e-12,atol=1e-10),k
    a["retained"]=a.pair.isin(d.pair)
    # Hash the reference plot keys in exactly the same way as the adult panel.
    a["pltID"]=a.pltID.map(lambda s:hashlib.sha256(("adult-pathways|"+s).encode()).hexdigest())
    def select(q):
        z=q[q.retained]
        return count(q)|{"retained":len(z),"retained_plots":int(z.pltID.nunique()),"retention":len(z)/len(q) if len(q) else None,
            "original_early":avg(q,[k+"_early" for k in ["N","G","M","T"]]),
            "retained_early":avg(z,[k+"_early" for k in ["N","G","M","T"]])}
    out={"schema":"kanso.adult_pathway_selection_11states.v1","status":"incomplete_11state_diagnostic","source_run":48142663635,"fixed_input_artifact":16206436697,"states":sorted(ST),"missing":"GA","new_confirmatory_endpoints":0,"state_audits":audits,"original":count(a),"adult":count(d),"selection":select(a),"selection_exposure_sign":{},"selection_by_state":{},"provinces":{},"adult_realized_budget":budgets(d)}
    for k,mask in [("increase",a.x>0),("decrease",a.x<0),("unchanged",a.x==0)]:out["selection_exposure_sign"][k]=select(a[mask])
    out["selection_by_state"]={str(k):select(q) for k,q in a.groupby("state")}
    rng=np.random.default_rng(28420261209)
    for k,q in a.groupby("province"):
        v=d[d.province.eq(k)]
        item={"selection":select(q),"original_same_states":fit_province(q,rng),"adult":fit(v,rng) if len(v) else {"status":"no_retained_pairs"}}
        if len(v):item["adult_realized_budget"]=budgets(v)
        out["provinces"][str(k)]=item
    (R/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("RESULT_JSON",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
