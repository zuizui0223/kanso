#!/usr/bin/env python3
"""Capture structural information on exact public German grassland source."""
import hashlib,json,pathlib,subprocess,re
import pandas as pd
import pyreadr
SRC=pathlib.Path("_german_source");OUT=pathlib.Path("build/german_source");OUT.mkdir(parents=True,exist_ok=True)
HEAD="fd93a6ea08313e664207637d079832620ac8ccbc"
assert subprocess.check_output(["git","-C",str(SRC),"rev-parse","HEAD"]).decode().strip()==HEAD
paths=["Data/biomass.csv","Data/plots.csv","Data/rich+lui.RData","Data/fundata.RData","README.md","Data_prep.R","SPEI_data.R"]
files={}
for p in paths:
    raw=(SRC/p).read_bytes();oid=subprocess.check_output(["git","-C",str(SRC),"rev-parse",f"HEAD:{p}"]).decode().strip()
    assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==oid
    f=OUT/pathlib.Path(p).name;f.write_bytes(raw)
    files[p]={"bytes":len(raw),"git_blob":oid,"sha256":hashlib.sha256(raw).hexdigest(),"file":f.name}
def schema(d):
    cols={}
    for c in d:
        v=d[c];a={"dtype":str(v.dtype),"nonmissing":int(v.notna().sum()),"distinct":int(v.nunique(dropna=True))}
        if re.search(r"year|month|date|day|region|explo|site|plot|depth",str(c),re.I) and a["distinct"]<=30:a["levels"]=sorted(map(str,v.dropna().unique()))
        cols[str(c)]=a
    return {"rows":len(d),"columns":cols}
frames={n:schema(pd.read_csv(OUT/n,low_memory=False)) for n in ["biomass.csv","plots.csv"]}
for n in ["rich+lui.RData","fundata.RData"]:
    frames[n]={str(k):schema(v) for k,v in pyreadr.read_r(str(OUT/n)).items() if isinstance(v,pd.DataFrame)}
rec={"source_repo":"ManueleBazzichetto/ResistRecoverDrought","source_head":HEAD,"files":files,"schema":frames,"status":"captured_pinned_source"}
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
print("GERMAN_SCHEMA_JSON",json.dumps(rec),flush=True)
