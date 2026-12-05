import hashlib,json,pathlib,urllib.parse,requests,pandas as pd,re
out=pathlib.Path("build/bern_source");out.mkdir(parents=True,exist_ok=True)
files={"READ ME.md":"d0f2d4d7838d6b8c1cca7e5cbe13b24f","Baseline.csv":"78a860552a5f2220231339de25de8bbd","Final_data_Home_23_24_JGCBC.csv":"a56691d33009858ad0cd6304ea7826a8","plant paper section 1 - Annotated.R":"83096a49df4c98ffc9afaaa8ba69de44"}
receipt={}
for n,md in files.items():
    url="https://zenodo.org/records/20508062/files/"+urllib.parse.quote(n)+"?download=1"
    r=requests.get(url,timeout=90);r.raise_for_status()
    if hashlib.md5(r.content).hexdigest()!=md:raise ValueError("hash mismatch "+n)
    (out/n).write_bytes(r.content);receipt[n]={"bytes":len(r.content),"md5":md,"sha256":hashlib.sha256(r.content).hexdigest(),"url":url}
schema={}
for n in ["Baseline.csv","Final_data_Home_23_24_JGCBC.csv"]:
    d=pd.read_csv(out/n,sep=None,engine="python")
    cols={}
    for c in d.columns:
        v=d[c];info={"dtype":str(v.dtype),"nonmissing":int(v.notna().sum()),"n_unique":int(v.nunique(dropna=True))}
        if re.search(r"plot|mesocosm|species|specie|plant|rep|year|season|time|date|drought|warm|treat|strategy|block|temp|water|group|quarter|subplot",str(c),re.I) and info["n_unique"]<=60 and not re.search(r"biomass|height|SLA|LDMC|conduct|chlorophyll|soil|moisture",str(c),re.I):
            info["levels"]=sorted(str(x) for x in v.dropna().unique())
        cols[str(c)]=info
    schema[n]={"rows":len(d),"cols":cols}
readme=(out/"READ ME.md").read_text(encoding="utf-8",errors="replace")
code=(out/"plant paper section 1 - Annotated.R").read_text(encoding="utf-8",errors="replace")
lines=[{"line":i,"text":l} for i,l in enumerate(code.splitlines(),1) if re.search(r"biomass|plot|mesocosm|season|strategy|drought|species|read.csv",l,re.I)]
rec={"source":"20508062","files":receipt,"schema":schema,"readme":readme,"source_lines":lines[:180]}
(out/"schema.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False))
print("BERN_SCHEMA_JSON",json.dumps(rec,ensure_ascii=False),flush=True)
