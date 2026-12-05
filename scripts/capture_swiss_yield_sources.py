#!/usr/bin/env python3
"""Official metadata/files only; schema receipt, no outcome summaries."""
import hashlib, json, pathlib, re, urllib.parse, io, zipfile
import requests, pandas as pd
root=pathlib.Path("build/swiss_sources");root.mkdir(parents=True,exist_ok=True)
attempts=[]
def get(url,tag,**kw):
    try:
        r=requests.get(url,timeout=25,**kw);attempts.append(dict(tag=tag,url=url,status=r.status_code,bytes=len(r.content),final_url=r.url));return r
    except requests.RequestException as e:attempts.append(dict(tag=tag,url=url,error=str(e)));return None
def obj(r):
    try:return r.json() if r is not None and r.ok else {}
    except ValueError:return {}
def ok(r):return r is not None and r.ok
def schema(raw,n):
    frames={}
    try:
        if n.lower().endswith((".xlsx",".xls")):frames=pd.read_excel(io.BytesIO(raw),sheet_name=None)
        elif n.lower().endswith((".csv",".txt",".tsv")):
            frames={"table":pd.read_csv(io.BytesIO(raw),sep=None,engine="python",encoding="utf-8-sig")}
        else:return {}
    except Exception as e:return {"error":str(e)}
    return {str(k):{"rows":len(d),"columns":{str(c):{"dtype":str(d[c].dtype),"nonmissing":int(d[c].notna().sum()),"distinct":int(d[c].nunique(dropna=True))} for c in d}} for k,d in frames.items()}
def save(path,n,raw,sha=None,md5=None,size=None):
    if size is not None and len(raw)!=int(size):raise ValueError("size mismatch "+n)
    if md5 and hashlib.md5(raw).hexdigest().lower()!=md5.lower():raise ValueError("MD5 mismatch "+n)
    if sha and hashlib.sha256(raw).hexdigest().lower()!=sha.lower():raise ValueError("SHA mismatch "+n)
    path.mkdir(parents=True,exist_ok=True)
    n=pathlib.PurePosixPath(n).name
    (path/n).write_bytes(raw)
    z={"file":n,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"md5":hashlib.md5(raw).hexdigest(),"schema":schema(raw,n)}
    if zipfile.is_zipfile(io.BytesIO(raw)) and n.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(raw)) as f:
            assert f.testzip() is None
            z["members"]=[{"name":p,"bytes":f.getinfo(p).file_size,"schema":schema(f.read(p),p)} for p in f.namelist() if not p.endswith("/") and f.getinfo(p).file_size<50000000]
    return z
# Figshare pinned published article (public version as resolved by DOI).
fig=obj(get("https://api.figshare.com/v2/articles/23584764","figshare_metadata"))
figfiles=[]
for f in fig.get("files",[]):
    r=get(f.get("downloadUrl") or f.get("download_url") or ("https://api.figshare.com/v2/file/download/"+str(f["id"])),"figshare_file")
    if ok(r):
        figfiles.append(save(root/"figshare",f["name"],r.content,md5=f.get("computed_md5") or f.get("supplied_md5"),size=f.get("size")))
# ETH institutional data DOI and official DSpace API.
doi="10.3929/ethz-c-000786416"
dc=obj(get("https://api.datacite.org/dois/"+doi,"eth_datacite")).get("data",{}).get("attributes",{})
landing=get("https://doi.org/"+doi,"eth_doi")
ethfiles=[];ethmeta={}
if ok(landing):
    (root/"eth_landing.html").write_bytes(landing.content)
    ethmeta["landing"]=landing.url
    # A DSpace item can be resolved via handle or the exact item UUID from the DOI landing.
    u=urllib.parse.urlparse(landing.url)
    origin=u.scheme+"://"+u.netloc
    handles=re.findall(r"(?:/handle/|/handle%2F)([0-9.]+/[0-9]+)",landing.url+" "+landing.text)
    uuids=re.findall(r"/(?:items|entities/publication)/([a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12})",landing.url)
    candidates=[]
    for h in dict.fromkeys(handles[:3]):
        for prefix in [origin+"/server/api",origin+"/api"]:
            r=obj(get(prefix+"/pid/find?id="+urllib.parse.quote(h,safe=""),"eth_find_handle"))
            if r.get("uuid"):candidates.append((prefix,r["uuid"]))
    for uid in uuids:
        candidates.append((origin+"/server/api",uid))
    # if metadata has a direct official content URL, inspect it as a fallback.
    for prefix,uid in dict.fromkeys(candidates):
        item=obj(get(prefix+"/core/items/"+uid,"eth_item"))
        if not item:continue
        ethmeta["item"]=item
        bundles=obj(get(prefix+"/core/items/"+uid+"/bundles?size=100","eth_bundles"))
        for b in bundles.get("_embedded",{}).get("bundles",[]):
            if b.get("name")!="ORIGINAL":continue
            bits=obj(get(prefix+"/core/bundles/"+b["uuid"]+"/bitstreams?size=100","eth_bits"))
            for f in bits.get("_embedded",{}).get("bitstreams",[]):
                name=f.get("name","unnamed")
                if f.get("sizeBytes",0)>100000000:continue
                r=get(prefix+"/core/bitstreams/"+f["uuid"]+"/content","eth_file")
                if ok(r):
                    ck=f.get("checkSum",{})
                    md5=ck.get("value") if str(ck.get("checkSumAlgorithm","")).lower()=="md5" else None
                    ethfiles.append(save(root/"eth",name,r.content,md5=md5,size=f.get("sizeBytes")))
        if ethfiles:break
    ethmeta["candidate_items"]=candidates
rec={"schema":"kanso.swiss_sources.v1","eth":{"doi":doi,"datacite_title":dc.get("titles"),"datacite_url":dc.get("url"),"metadata":ethmeta,"files":ethfiles},"figshare":{"doi":"10.6084/m9.figshare.23584764","title":fig.get("title"),"version":fig.get("version"),"description":fig.get("description"),"files":figfiles},"attempts":attempts}
(root/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
short={**rec,"eth":{**rec["eth"],"metadata":{k:v for k,v in ethmeta.items() if k!="item"}}}
print("SWISS_SOURCE_JSON",json.dumps(short,ensure_ascii=False),flush=True)
