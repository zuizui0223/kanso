#!/usr/bin/env python3
"""Public data capture. No credentials or access-control bypass."""
import json, hashlib, pathlib, io, zipfile, tarfile, re, urllib.parse
import requests
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/seedling-experiment")
OUT.mkdir(parents=True,exist_ok=True)
DOI="10.5061/dryad.k3j9kd5ph"
BASE="https://datadryad.org"
ENC=urllib.parse.quote("doi:"+DOI,safe="")
API=f"{BASE}/api/v2/datasets/{ENC}"
FILES={"final_survival.csv","final_height.csv","final_biomass_RS.csv","README.md","gmin_lma.csv","mean_sm.csv","min_sm.csv","tlp.csv","water_potential.csv"}
REQ={"final_survival.csv","final_height.csv","README.md"}
attempts=[]; found={}
def fetch(url,kind):
    try:
        r=requests.get(url,timeout=(12,30),headers={"User-Agent":"284b ecological research reproducibility/1.0","Accept":"*/*"})
        info={"kind":kind,"url":url,"status":r.status_code,"content_type":r.headers.get("Content-Type"),"bytes":len(r.content)}
        attempts.append(info)
        if r.ok and len(r.content)<20_000_000:return r
    except Exception as e:attempts.append({"kind":kind,"url":url,"error":type(e).__name__+": "+str(e)[:180]})
    return None
def add(name,raw,url):
    name=pathlib.PurePosixPath(name).name
    if name not in FILES:return
    if b"<html" in raw[:1000].lower() or b"<!doctype html" in raw[:1000].lower():return
    if not raw:return
    if name in found and found[name]["sha256"]!=hashlib.sha256(raw).hexdigest():
        raise ValueError("conflicting source version for "+name)
    (OUT/name).write_bytes(raw)
    found[name]={"url":url,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw)}
def unpack(r):
    if r is None:return
    try:
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            if z.testzip() is not None:return
            for n in z.namelist():
                if pathlib.PurePosixPath(n).name in FILES:add(n,z.read(n),r.url)
            return
    except zipfile.BadZipFile:pass
    try:
        with tarfile.open(fileobj=io.BytesIO(r.content),mode="r:*") as z:
            for i in z:
                if i.isfile() and pathlib.PurePosixPath(i.name).name in FILES:add(i.name,z.extractfile(i).read(),r.url)
    except tarfile.TarError:pass
def get_json(url,kind):
    r=fetch(url,kind)
    if r is None:return {}
    try:
        obj=r.json()
        (OUT/(kind+".json")).write_text(json.dumps(obj,indent=2)+"\n")
        return obj
    except ValueError:return {}
def href(obj,key):
    z=obj.get("_links",{}).get(key,{})
    return z.get("href") if isinstance(z,dict) else None
def dryad_url(x):
    u=urllib.parse.urljoin(BASE,x)
    return u if urllib.parse.urlparse(u).hostname=="datadryad.org" else None
meta=get_json(API,"dryad_metadata")
if str(meta.get("identifier","")).lower().replace("doi:","")==DOI.lower():
    latest=href(meta,"stash:version") or href(meta,"version")
    # First try the public download endpoints as documented by Dryad.
    unpack(fetch(API+"/download","dataset_download"))
    if latest:
        u=dryad_url(latest)
        if u:
            ver=get_json(u,"dryad_version")
            files=href(ver,"stash:files") or href(ver,"files") or u+"/files"
            if files and dryad_url(files):
                j=get_json(dryad_url(files),"dryad_files")
                for entry in j.get("_embedded",{}).get("stash:files",[]):
                    name=pathlib.PurePosixPath(entry.get("path",entry.get("filename",""))).name
                    link=href(entry,"stash:download") or href(entry,"download")
                    if name in FILES and link and dryad_url(link):
                        rr=fetch(dryad_url(link),"file_"+name.replace(".","_"))
                        if rr is not None:add(name,rr.content,rr.url)
# Public landing-page links, never circumvent authentication.
if not REQ.issubset(found):
    page=fetch(BASE+"/dataset/doi:"+DOI,"public_landing")
    if page is not None:
        from bs4 import BeautifulSoup
        soup=BeautifulSoup(page.content,"html.parser")
        for a in soup.select("a[href]"):
            path=a.get("href","");name=a.get_text(strip=True)
            if name in FILES and dryad_url(path):
                rr=fetch(dryad_url(path),"public_file_"+name.replace(".","_"))
                if rr is not None:add(name,rr.content,rr.url)
            elif "download" in path.lower() and ("download all" in name.lower() or "download full dataset" in name.lower()):
                u=dryad_url(path)
                if u:unpack(fetch(u,"public_bundle"))
# A mirror must explicitly reference this exact DOI.
if not REQ.issubset(found):
    z=get_json("https://zenodo.org/api/records?q="+urllib.parse.quote('"'+DOI+'"')+"&size=10","zenodo_doi_search")
    for h in z.get("hits",{}).get("hits",[]):
        m=h.get("metadata",{})
        ids=m.get("related_identifiers",[])
        if not any(str(x.get("identifier","")).lower().replace("https://doi.org/","")==DOI.lower() for x in ids):continue
        for f in h.get("files",[]):
            name=f.get("key","")
            url=f.get("links",{}).get("content") or f.get("links",{}).get("self")
            if name in FILES and url:
                r=fetch(url,"mirror_"+name.replace(".","_"))
                if r is not None:add(name,r.content,r.url)
r={"schema":"284b.seedling_source_capture.v1","doi":DOI,"status":"acquired" if REQ.issubset(found) else "blocked_required_files",
   "files":found,"required_missing":sorted(REQ-set(found)),"attempts":attempts,"new_confirmatory_endpoints":0}
(OUT/"source_receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("RESULT_JSON",json.dumps(r),flush=True)
