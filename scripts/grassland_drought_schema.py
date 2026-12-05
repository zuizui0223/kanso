#!/usr/bin/env python3
"""Capture fixed public data bytes and structural receipt, without opening outcome summaries."""
import hashlib, json, pathlib, re, requests, pyreadr, pandas as pd
out=pathlib.Path("build/grassland_schema");out.mkdir(parents=True,exist_ok=True)
record="https://zenodo.org/records/14004857/files/"
expected={"all.R":"eb486a0ae5ce94dd59d9a0a9f350079a","all_data.RData":"3c2e35b20ab34c8e069538f566768d89"}
files={}
for name,md5 in expected.items():
    url=record+name+"?download=1"
    r=requests.get(url,timeout=90);r.raise_for_status()
    if hashlib.md5(r.content).hexdigest()!=md5:raise ValueError("source MD5 mismatch "+name)
    (out/name).write_bytes(r.content)
    files[name]={"url":url,"bytes":len(r.content),"md5":md5,"sha256":hashlib.sha256(r.content).hexdigest()}
src=(out/"all.R").read_text(encoding="utf-8",errors="replace")
objects=pyreadr.read_r(str(out/"all_data.RData"))
rec={"files":files,"objects":{}}
for key,df in objects.items():
    if not isinstance(df,pd.DataFrame):continue
    cols={}
    for c in df.columns:
        v=df[c];name=str(c)
        # Only identities and design variables, not biomass or response values.
        d={"dtype":str(v.dtype),"nonmissing":int(v.notna().sum()),"distinct":int(v.nunique(dropna=True))}
        if re.search(r"(^|[_. ])(site|year|plot|block|treat|treatment|trt|continent|region|species|sp|group|time|rep|replicate)([_. ]|$)",name,re.I) and d["distinct"]<=30:
            d["design_levels"]=sorted(str(x) for x in v.dropna().unique())
        cols[name]=d
    rec["objects"][str(key)]={"rows":len(df),"columns":cols}
(out/"schema.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False))
# Source excerpt records only code lines that identify the data objects and experimental design.
lines=src.splitlines()
selection=[]
for i,line in enumerate(lines,1):
    if re.search(r'load\s*\(|ANPP|anpp|biomass|Biomass|Treatment|treatment|Year|year|Plot|plot|Block|block|Continent|continent',line):
        selection.append(f"{i}: {line}")
(out/"source_excerpt.txt").write_text("\n".join(selection))
print("SCHEMA_JSON",json.dumps(rec,ensure_ascii=False))
print("CODE_EXCERPT_START")
print("\n".join(selection[:160]))
print("CODE_EXCERPT_END")
