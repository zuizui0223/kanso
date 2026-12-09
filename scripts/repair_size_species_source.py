import io,zipfile,json,hashlib,traceback
from pathlib import Path
import pandas as pd
from capture_size_species_tolerance import get,ARTICLE
from analyze_macro_adult_tree_pathways import write
O=Path("build/trait_source_repair");O.mkdir(parents=True,exist_ok=True)
a={"schema":"kanso.trait_source_repair.v1","status":"unresolved"}
def member(z,name):
    k=[x for x in z.namelist() if Path(x).name.lower()==name.lower()]
    assert len(k)==1,(name,k)
    return z.read(k[0])
try:
    b,r=get(ARTICLE);a["compiled_receipt"]=r
    assert r["sha256"]=="133251854a530aa6abb165f85e2c1b24e5acf40b1775858512f4d29cae85ce6e"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        with zipfile.ZipFile(io.BytesIO(member(z,"data.zip"))) as nested:
            a["inner_members"]=nested.namelist()
            raw=member(nested,"Stress.tolerance.data.csv")
    (O/"Stress.tolerance.data.csv").write_bytes(raw)
    d=pd.read_csv(io.BytesIO(raw))
    a["compiled_schema"]={"rows":len(d),"columns":d.columns.tolist(),"preview":json.loads(d.head(6).to_json(orient="records")),"sha256":hashlib.sha256(raw).hexdigest()}
except Exception as e:a["compiled_error"]=repr(e);traceback.print_exc()
try:
    b,r=get("https://ndownloader.figshare.com/files/5640945");a["original_receipt"]=r
    assert hashlib.md5(b).hexdigest()=="eb69d0ae4d60e743e56ba4e828d422cc"
    (O/"appendix-A.htm").write_bytes(b)
    ts=pd.read_html(io.BytesIO(b),flavor="lxml")
    a["original_schema"]=[{"index":i,"shape":list(t.shape),"preview":json.loads(t.head(6).to_json(orient="split"))} for i,t in enumerate(ts)]
except Exception as e:a["original_error"]=repr(e);traceback.print_exc()
try:
    b,r=get("https://apps.fs.usda.gov/fia/datamart/CSV/FIADB_REFERENCE.zip");a["reference_receipt"]=r
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        a["reference_members"]=z.namelist()
        raw=member(z,"REF_SPECIES.CSV")
    s=pd.read_csv(io.BytesIO(raw),low_memory=False)
    assert {"SPCD","GENUS","SPECIES"}<=set(s)
    s[["SPCD","GENUS","SPECIES"]].to_csv(O/"ref_species.csv",index=False)
    a["reference_schema"]={"rows":len(s),"columns":s.columns.tolist(),"sha256":hashlib.sha256(raw).hexdigest(),"preview":json.loads(s[["SPCD","GENUS","SPECIES"]].head(8).to_json(orient="records"))}
except Exception as e:a["reference_error"]=repr(e);traceback.print_exc()
if "reference_schema" in a and ("compiled_schema" in a or "original_schema" in a):a["status"]="schema_captured"
write(O/"audit.json",a);print("SOURCE_REPAIR",json.dumps(a,allow_nan=False),flush=True)
