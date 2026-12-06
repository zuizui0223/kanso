#!/usr/bin/env python3
"""Exact Künzi rooting-depth/drought-duration dataset: source access only."""
import hashlib,io,json,pathlib,urllib.parse,zipfile,requests,pandas as pd
OUT=pathlib.Path("build/kunzi_source");OUT.mkdir(parents=True,exist_ok=True)
DOI="10.5061/dryad.5mkkwh7g4";BASE="https://datadryad.org"
NAMES={"Biomass_data.csv","Abundance_data.csv","Species_traits_data.csv","README.md"}
attempts=[]
def get(url,tag):
    try:
        r=requests.get(url,timeout=25);attempts.append({"tag":tag,"url":url.split("?")[0],"status":r.status_code,"bytes":len(r.content),"final_url":r.url.split("?")[0]});return r
    except requests.RequestException as e:attempts.append({"tag":tag,"url":url,"error":type(e).__name__});return None
def js(r):
    try:return r.json() if r is not None and r.ok else {}
    except ValueError:return {}
def href(x,k):return x.get("_links",{}).get(k,{}).get("href")
def link(x):return urllib.parse.urljoin(BASE,x)
d=js(get(BASE+"/api/v2/datasets/"+urllib.parse.quote("doi:"+DOI,safe=""),"dataset"))
versions=js(get(link(href(d,"stash:versions")),"versions")) if href(d,"stash:versions") else {}
fs=[];version=None
for v in versions.get("_embedded",{}).get("stash:versions",[]):
    path=href(v,"stash:files")
    if not path:continue
    entries=js(get(link(path),"files")).get("_embedded",{}).get("stash:files",[])
    found=[x for x in entries if pathlib.PurePosixPath(x.get("path","")).name in NAMES]
    if {pathlib.PurePosixPath(x["path"]).name for x in found}==NAMES:
        fs=found;version=v;break
result={};metadata={}
for f in fs:
    name=pathlib.PurePosixPath(f["path"]).name;metadata[name]={k:f.get(k) for k in ["path","size","digest","digestType"]};url=href(f,"stash:download")
    fid=href(f,"self").rsplit("/",1)[-1]
    routes=[link(url)] if url else []
    routes+=[BASE+"/downloads/file_stream/"+fid]
    for route in routes:
        r=get(route,"file:"+name)
        if r is None or not r.ok:continue
        raw=r.content
        if len(raw)!=int(f["size"]):continue
        dt=str(f.get("digestType","")).lower().replace("-","");dg=f.get("digest")
        if dg and dt in ("md5","sha1","sha256") and hashlib.new(dt,raw).hexdigest().lower()!=dg.lower():continue
        (OUT/name).write_bytes(raw);q={"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"md5":hashlib.md5(raw).hexdigest()}
        if name.endswith(".csv"):
            z=pd.read_csv(io.BytesIO(raw),sep=None,engine="python")
            q["schema"]={"rows":len(z),"columns":{str(k):{"dtype":str(z[k].dtype),"nonmissing":int(z[k].notna().sum()),"unique":int(z[k].nunique())} for k in z}}
        result[name]=q;break
rec={"doi":DOI,"title":d.get("title"),"version":version.get("version") if version else None,"metadata":metadata,"files":result,"status":"captured" if set(result)==NAMES else "blocked_or_incomplete","attempts":attempts}
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
print("KUNZI_SOURCE_JSON",json.dumps(rec),flush=True)
