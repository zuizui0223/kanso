"""Updated TREE snapshot sensitivity: require full old adult flux reproduction within state."""
import argparse,json,traceback
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import analyze_macro_size_structure as m
from analyze_macro_adult_tree_pathways import COMP,interval,adult as isadult,mass,fetch,read,write
m.ROOT=Path("build/size_structure_current")
ROOT=m.ROOT
def state(st):
    out=ROOT/st;out.mkdir(parents=True,exist_ok=True)
    audit={"state":st,"status":"unresolved","mode":"updated_source_full_flux_reproduction"}
    try:
        a=m.fixed();d=m.adult();d=d[d.state.eq(st)].copy()
        prior=json.loads(Path("results/adult_pathway_selection_11states_20261209.json").read_text())
        rec=next(x for x in prior["state_audits"] if x["state"]==st)
        assert len(d)==rec["complete_pairs"]
        k=d.merge(a[["pair","t0","early_cn","late_cn","date0","dt01","dt12","early_fraction"]],on="pair",validate="one_to_one")
        assert len(k)==len(d)
        receipt=fetch(st,"TREE",out);audit["source"]=receipt;audit["old_tree_sha256"]=rec["sources"]["TREE"]["sha256"];audit["exact_source"]=receipt["sha256"]==audit["old_tree_sha256"]
        write(out/"audit.json",audit)
        t=read(st,"TREE",out,set(k.t0)|set(k.early_cn)|set(k.late_cn))
        assert t.CN.notna().all() and not t.CN.duplicated().any()
        groups={str(z):list(v.itertuples(index=False)) for z,v in t.groupby("PLT_CN",sort=False)}
        cache={};fail=Counter();maxerr=0.;rows=[]
        def calc(i,j,dt):
            key=(i,j)
            if key not in cache:cache[key]=interval(groups.get(i,[]),groups.get(j,[]),float(dt))
            return cache[key]
        for r in k.itertuples(index=False):
            e,why0=calc(r.t0,r.early_cn,r.dt01);l,why1=calc(r.early_cn,r.late_cn,r.dt12)
            if e is None or l is None:fail["link_"+why0+"|"+why1]+=1;continue
            dif=[abs(e["B0"]-r.B0),abs(e["B1"]-r.B1),abs(l["B0"]-r.B1),abs(l["B1"]-r.B2)]
            for c in COMP:dif.extend([abs(e[c]-getattr(r,c+"_early")),abs(l[c]-getattr(r,c+"_late"))])
            err=max(dif);maxerr=max(maxerr,err)
            if err>1e-7:fail["archived_flux_or_stock_mismatch"]+=1;continue
            L0=sum(mass(v) for v in groups[r.t0] if isadult(v) and v.DIA>=10)
            L1=sum(mass(v) for v in groups[r.early_cn] if isadult(v) and v.DIA>=10)
            if not (0<=L0<=r.B0+1e-7 and 0<=L1<=r.B1+1e-7):fail["size_stock_mismatch"]+=1;continue
            rows.append({"pair":r.pair,"L0":min(L0,r.B0),"L1":min(L1,r.B1),"small0":max(0,r.B0-L0),"small1":max(0,r.B1-L1),"B":r.B0,"f":min(1,L0/r.B0)})
        audit.update(expected_pairs=len(k),reproduced_pairs=len(rows),tree_rows=len(t),max_flux_stock_error=maxerr,failures=dict(fail))
        if len(rows)!=len(k):
            audit["status"]="unresolved_state_not_fully_reproduced"
        else:
            k=k.merge(pd.DataFrame(rows),on="pair",validate="one_to_one").drop(columns=["t0","early_cn","late_cn"])
            k.to_csv(out/"structure.csv",index=False);audit.update(status="completed",pairs=len(k),stock_check="all_old_fluxes_and_stocks_reproduced")
    except Exception as e:audit["error"]=repr(e);traceback.print_exc()
    write(out/"audit.json",audit);print("CURRENT_STRUCTURE_STATE",json.dumps(audit,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["state","direct"]);p.add_argument("--state",choices=m.STATES);a=p.parse_args()
    if a.mode=="state":state(a.state)
    else:m.direct()
