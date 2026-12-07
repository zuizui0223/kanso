import hashlib,json,pathlib,re,pandas as pd,pyreadr
src=pathlib.Path("build/europe_source");out=pathlib.Path("build/europe_reserve_schema");out.mkdir(parents=True,exist_ok=True)
p=json.loads(pathlib.Path("results/forc_biomass_flux_macro_v1_20261207.json").read_text())
rec={}
for f in p["europe_preflight"]["resources"]:
    q=src/f["file"];assert hashlib.sha256(q.read_bytes()).hexdigest()==f["sha256"]
    if q.suffix.lower()==".rds":
        objects=pyreadr.read_r(str(q))
        tables={}
        for n,d in objects.items():
            if not isinstance(d,pd.DataFrame):continue
            cols={str(c):{"dtype":str(d[c].dtype),"nonmissing":int(d[c].notna().sum()),"unique":int(d[c].nunique(dropna=True))} for c in d}
            for c in d:
                if re.search("date|year|country|reserve|site|plot|region|clim|drought|type|stand|period|interval",str(c),re.I) and d[c].nunique()<=50 and not re.search("biomass|BA|mortality|rate|temperature|precip|water",str(c),re.I):
                    cols[c]["levels"]=sorted(map(str,d[c].dropna().unique()))
            tables[str(n)]={"rows":len(d),"columns":cols}
        rec[q.name]={"sha256":f["sha256"],"tables":tables}
    else:
        code=q.read_text(encoding="utf-8",errors="replace")
        rec[q.name]={"sha256":f["sha256"],"source_lines":[{"line":i,"text":s} for i,s in enumerate(code.splitlines(),1) if re.search("dat_biomass|clim|SPEI|drought|biomass_change|tmax|precip|country|year|reserve",s,re.I)][:150]}
(out/"schema.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
print("EUROPE_RESERVE_SCHEMA",json.dumps(rec,ensure_ascii=False),flush=True)
