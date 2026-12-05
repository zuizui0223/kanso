#!/usr/bin/env python3
"""Acquire exact public Dryad source and structural receipt only."""
import hashlib,io,json,pathlib,urllib.parse,zipfile,requests,pandas as pd,re
out=pathlib.Path("build/kreyling_source");out.mkdir(parents=True,exist_ok=True)
base="https://datadryad.org";doi="10.5061/dryad.hb8r0";name="biomass_1.2.txt"
s=requests.Session();s.headers["User-Agent"]="kanso-research-reproducibility/1.0"
attempts=[];metadata={}
def get(url,tag):
    try:
        r=s.get(url,timeout=35);attempts.append(dict(tag=tag,url=url,status=r.status_code,content_type=r.headers.get("Content-Type"),bytes=len(r.content),final_url=r.url))
        return r
    except requests.RequestException as e:
        attempts.append(dict(tag=tag,url=url,error=str(e)));return None
def js(r):
    try:return r.json() if r is not None and r.ok else None
    except ValueError:return None
def link(path):
    return urllib.parse.urljoin(base,path)
v=js(get(base+"/api/v2/datasets/"+urllib.parse.quote("doi:"+doi,safe=""),"dataset"))
fmeta=None;download_paths=[]
if v:
    metadata["dataset"]=v
    versions=v.get("_links",{}).get("stash:versions",{}).get("href")
    if versions:
        vs=js(get(link(versions),"versions"))
        metadata["versions"]=vs
        if vs:
            vv=vs.get("_embedded",{}).get("stash:versions",[])
            for z in vv:
                p=z.get("_links",{}).get("stash:files",{}).get("href")
                if not p:continue
                fs=js(get(link(p),"files"));metadata["files"]=fs
                if not fs:continue
                for f in fs.get("_embedded",{}).get("stash:files",[]):
                    if pathlib.PurePosixPath(f.get("path","")).name==name:
                        fmeta=f
                        dp=f.get("_links",{}).get("stash:download",{}).get("href")
                        if dp:download_paths.append(link(dp))
                if fmeta:break
    dp=v.get("_links",{}).get("stash:download",{}).get("href")
    if dp:download_paths.append(link(dp))
download_paths.extend([base+"/downloads/file_stream/74979",base+"/stash/downloads/file_stream/74979",base+"/api/v2/files/74979/download"])
raw=None
for url in dict.fromkeys(download_paths):
    r=get(url,"biomass_download")
    if r is None or not r.ok:continue
    q=r.content
    if zipfile.is_zipfile(io.BytesIO(q)):
        with zipfile.ZipFile(io.BytesIO(q)) as z:
            hit=[p for p in z.namelist() if pathlib.PurePosixPath(p).name==name]
            if len(hit)!=1:continue
            if z.testzip() is not None:continue
            q=z.read(hit[0])
    if len(q)<100000 or b"<html" in q[:1000].lower() or b"<!doctype" in q[:1000].lower():continue
    try:
        t=pd.read_csv(io.BytesIO(q),sep=None,engine="python",encoding="latin1")
        if len(t)<100 or len(t.columns)<4:continue
    except Exception:continue
    # Verify published digest/size whenever the API exposes them.
    if fmeta:
        if fmeta.get("size") is not None and len(q)!=int(fmeta["size"]):continue
        dg=fmeta.get("digest");dt=str(fmeta.get("digestType","")).lower().replace("-","")
        if isinstance(dg,str) and dt in ("md5","sha1","sha256") and hashlib.new(dt,q).hexdigest().lower()!=dg.lower():continue
    raw=q;break
rec={"doi":doi,"file":name,"public_file_id":74979,"metadata":metadata,"file_metadata":fmeta,"attempts":attempts,"status":"blocked_no_verified_bytes"}
if raw is not None:
    (out/name).write_bytes(raw)
    d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python",encoding="latin1")
    cols={}
    for c in d:
        v=d[c];a={"dtype":str(v.dtype),"nonmissing":int(v.notna().sum()),"distinct":int(v.nunique(dropna=True))}
        if re.search(r"site|loc|plot|meso|block|treat|rich|spec|year|harv|time|date|rep|drought|country|group",str(c),re.I) and a["distinct"]<=80 and not re.search("biomass|mass|weight|production",str(c),re.I):
            a["levels"]=sorted(map(str,v.dropna().unique()))
        cols[str(c)]=a
    rec.update(status="captured_public_biomass",bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),md5=hashlib.md5(raw).hexdigest(),schema={"rows":len(d),"columns":cols})
(out/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
print("KREYLING_SOURCE_JSON",json.dumps(rec,ensure_ascii=False),flush=True)
