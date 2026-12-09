"""Source audit and composition extraction on the previously verified adult panel."""
import argparse,hashlib,io,json,math,traceback,zipfile
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
import pandas as pd
import requests
import analyze_macro_size_structure as m
from analyze_macro_adult_tree_pathways import COMP,interval,adult as isadult,mass,fetch,read,write
ROOT=Path("build/size_species_tolerance")
ARTICLE="https://figshare.com/ndownloader/articles/23716989?private_link=16882b3e610e873638b7"
REF="https://apps.fs.usda.gov/fia/datamart/CSV/REF_SPECIES.zip"
META="https://api.figshare.com/v2/articles/3565671/versions/1"
def get(url):
    r=requests.get(url,timeout=(30,90));r.raise_for_status()
    b=r.content
    return b,{"url":url,"final_url":r.url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def source():
    out=ROOT/"source";out.mkdir(parents=True,exist_ok=True)
    audit={"schema":"kanso.size_species_source_audit.v1","status":"unresolved"}
    try:
        b,rec=get(ARTICLE);audit["compiled_source"]=rec
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            audit["members"]=z.namelist()
            cand=[n for n in z.namelist() if Path(n).name.lower()=="stress.tolerance.data.csv"]
            assert len(cand)==1
            raw=z.read(cand[0])
            (out/"Stress.tolerance.data.csv").write_bytes(raw)
            t=pd.read_csv(io.BytesIO(raw));audit["trait_schema"]={"rows":len(t),"columns":t.columns.tolist(),"preview":json.loads(t.head(8).to_json(orient="records")),"sha256":hashlib.sha256(raw).hexdigest()}
    except Exception as e:audit["compiled_error"]=repr(e)
    try:
        b,rec=get(META);audit["original_metadata_receipt"]=rec
        v=json.loads(b);audit["original_files"]=v.get("files",[]);audit["original_title"]=v.get("title")
    except Exception as e:audit["original_metadata_error"]=repr(e)
    try:
        b,rec=get(REF);audit["species_reference"]=rec
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            cand=[n for n in z.namelist() if Path(n).name.upper()=="REF_SPECIES.CSV"]
            assert len(cand)==1
            raw=z.read(cand[0]);s=pd.read_csv(io.BytesIO(raw),low_memory=False)
            audit["reference_schema"]={"rows":len(s),"columns":s.columns.tolist(),"sha256":hashlib.sha256(raw).hexdigest()}
            assert {"SPCD","GENUS","SPECIES"}<=set(s.columns)
            s[["SPCD","GENUS","SPECIES"]].to_csv(out/"ref_species.csv",index=False)
            audit["reference_preview"]=json.loads(s[["SPCD","GENUS","SPECIES"]].head(8).to_json(orient="records"))
    except Exception as e:audit["reference_error"]=repr(e)
    if "trait_schema" in audit and "reference_preview" in audit:audit["status"]="schema_captured"
    write(out/"audit.json",audit);print("TRAIT_SOURCE",json.dumps(audit,allow_nan=False),flush=True)
def state(st):
    out=ROOT/st;out.mkdir(parents=True,exist_ok=True)
    audit={"state":st,"status":"unresolved","mode":"current_source_fixed_panel"}
    try:
        a=m.fixed();d=m.adult();d=d[d.state.eq(st)].copy()
        prior=json.loads(Path("results/adult_pathway_selection_11states_20261209.json").read_text())
        rec=next(x for x in prior["state_audits"] if x["state"]==st)
        assert len(d)==rec["complete_pairs"]
        k=d.merge(a[["pair","t0","early_cn","late_cn","date0","dt01","dt12","early_fraction"]],on="pair",validate="one_to_one")
        assert len(k)==len(d)
        receipt=fetch(st,"TREE",out);audit["source"]=receipt;audit["historical_sha256"]=rec["sources"]["TREE"]["sha256"]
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
            e,w0=calc(r.t0,r.early_cn,r.dt01);l,w1=calc(r.early_cn,r.late_cn,r.dt12)
            if e is None or l is None:fail["link_"+w0+"|"+w1]+=1;continue
            dif=[abs(e["B0"]-r.B0),abs(e["B1"]-r.B1),abs(l["B0"]-r.B1),abs(l["B1"]-r.B2)]
            for c in COMP:dif.extend([abs(e[c]-getattr(r,c+"_early")),abs(l[c]-getattr(r,c+"_late"))])
            err=max(dif);maxerr=max(maxerr,err)
            if err>1e-7:fail["archived_flux_or_stock_mismatch"]+=1;continue
            rr=[]
            for label,first,last,dt,B in [("early",r.t0,r.early_cn,r.dt01,r.B0),("late",r.early_cn,r.late_cn,r.dt12,r.B1)]:
                links=defaultdict(list)
                for v in groups[last]:
                    if not pd.isna(v.PREV_TRE_CN):links[v.PREV_TRE_CN].append(v)
                agg=defaultdict(lambda:[0.,0.,0])
                for v in groups[first]:
                    if not isadult(v):continue
                    size="large" if v.DIA>=10 else "small"
                    key=(str(v.SPCD),size);mm=mass(v)
                    assert len(links[v.CN])==1
                    dead=links[v.CN][0].STATUSCD==2
                    agg[key][0]+=mm;agg[key][1]+=mm*dead;agg[key][2]+=1
                assert abs(sum(v[0] for v in agg.values())-B)<=1e-7
                for size in ["small","large"]:
                    dead=sum(v[1] for key,v in agg.items() if key[1]==size)
                    assert abs(dead/dt-getattr(r,"M_"+size+"_"+label))<=1e-7
                for (sp,size),(b,death,n) in agg.items():
                    rr.append({"pair":r.pair,"interval":label,"spcd":sp,"size":size,"starting_biomass":b,"dead_starting_biomass":death,"starting_stems":n,"duration":dt})
            rows.extend(rr)
        n=len(k)-sum(fail.values())
        audit.update(expected_pairs=len(k),reproduced_pairs=n,tree_rows=len(t),max_flux_stock_error=maxerr,failures=dict(fail))
        if n!=len(k):audit["status"]="unresolved_state_not_fully_reproduced"
        else:
            q=pd.DataFrame(rows);assert q.pair.nunique()==len(k)
            q.to_csv(out/"composition.csv",index=False)
            audit.update(status="completed",pairs=n,species_codes=int(q.spcd.nunique()),composition_rows=len(q))
    except Exception as e:audit["error"]=repr(e);traceback.print_exc()
    write(out/"audit.json",audit);print("SPECIES_STATE",json.dumps(audit,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["source","state"]);p.add_argument("--state",choices=m.STATES);a=p.parse_args()
    if a.mode=="source":source()
    else:state(a.state)
