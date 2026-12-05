#!/usr/bin/env python3
import pathlib, requests, hashlib, json, zipfile
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/macro-trait-source");OUT.mkdir(parents=True,exist_ok=True)
SOURCES={
"itrdb_params.json":("https://www.ncei.noaa.gov/access/paleo-search/study/params.json",None),
"itrdb_metadata.txt":("https://www.ncei.noaa.gov/pub/data/paleo/treering/ITRDBmetadata12January2022.txt",None),
"gwdd_binomial.csv":("https://zenodo.org/records/20815517/files/gwddagg_v2.2_binomial.csv?download=1","2ce721e791fca2b5eb17c31f81a59228"),
"worldclim_bio.zip":("https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip",None)}
def capture(item):
    name,(url,md5)=item
    try:
        r=requests.get(url,timeout=(15,70),headers={"User-Agent":"284b ecological reproducibility/1.0"})
        r.raise_for_status();b=r.content
        if len(b)>80_000_000 or b"<html" in b[:500].lower():raise ValueError("not source")
        if md5 and hashlib.md5(b).hexdigest()!=md5:raise ValueError("published MD5 mismatch")
        (OUT/name).write_bytes(b)
        rec={"status":"acquired","url":url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest()}
        if name.endswith(".zip"):
            with zipfile.ZipFile(OUT/name) as z:
                assert z.testzip() is None
                members=[n for n in z.namelist() if n.endswith("_bio_10.tif")]
                assert len(members)==1
                raw=z.read(members[0]);(OUT/"bio10.tif").write_bytes(raw)
                rec["bio10_sha256"]=hashlib.sha256(raw).hexdigest()
                rec["bio10_member"]=members[0]
            (OUT/name).unlink()
        else:print("HEADER",name,b[:1200].decode("utf-8",errors="replace"),flush=True)
        return name,rec
    except Exception as e:return name,{"status":"blocked","url":url,"error":type(e).__name__+": "+str(e)[:300]}
with ThreadPoolExecutor(max_workers=3) as ex: sources=dict(ex.map(capture,SOURCES.items()))
r={"schema":"284b.macro_trait_sources.v1","sources":sources,"new_confirmatory_endpoints":0}
(OUT/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("RESULT_JSON",json.dumps(r),flush=True)
