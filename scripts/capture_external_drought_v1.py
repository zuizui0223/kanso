#!/usr/bin/env python3
"""Capture public independent drought data before matching endpoint contexts."""
import hashlib, io, json, pathlib, zipfile
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/drought-external")
OUT.mkdir(parents=True,exist_ok=True)
SOURCES=[
 ("bennett","https://zenodo.org/records/4970041/files/Bennett_drought_data.csv?download=1","Bennett_drought_data.csv"),
 ("bennett_metadata","https://zenodo.org/records/4970041/files/Bennett_metadata.pdf?download=1","Bennett_metadata.pdf"),
 ("black_forest","https://zenodo.org/records/10048945/files/Spiecker-Kahle-2023-GCB-Figure_2-7.zip?download=1","Spiecker-Kahle-2023-GCB-Figure_2-7.zip"),
 ("black_forest_readme","https://zenodo.org/records/10048945/files/README.md?download=1","black_forest_README.md"),
]
def get(s):
    name,url,filename=s
    try:
        r=requests.get(url,timeout=(15,60),headers={"User-Agent":"284b reproducibility data retrieval/1.0"})
        r.raise_for_status()
        raw=r.content
        if len(raw)>30_000_000:raise ValueError("unexpected file size")
        if b"<html" in raw[:1000].lower() or b"<!doctype html" in raw[:1000].lower():raise ValueError("HTML not source data")
        if filename.endswith(".pdf") and not raw.startswith(b"%PDF"):raise ValueError("invalid PDF")
        if filename.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                if z.testzip() is not None:raise ValueError("ZIP CRC error")
        (OUT/filename).write_bytes(raw)
        info={"status":"acquired","url":url,"filename":filename,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"content_type":r.headers.get("content-type")}
        if filename.endswith(".csv"):
            d=pd.read_csv(io.BytesIO(raw))
            info.update({"rows":len(d),"columns":list(d.columns),"types":{k:str(v) for k,v in d.dtypes.items()},"missing":{k:int(v) for k,v in d.isna().sum().items()}})
        if filename.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(raw)) as z:info["members"]=[{"name":v.filename,"bytes":v.file_size,"crc":f"{v.CRC:08x}"} for v in z.infolist()]
        return name,info
    except Exception as e:
        return name,{"status":"blocked","url":url,"error":type(e).__name__+": "+str(e)[:220]}
with ThreadPoolExecutor(max_workers=4) as ex:
    sources=dict(ex.map(get,SOURCES))
r={"schema":"284b.external_drought_acquisition.v1","status":"source_capture_only","sources":sources,"joint_contexts_evaluated":False,"empirical_endpoint_increment":0}
(OUT/"source_receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("RESULT_JSON",json.dumps(r),flush=True)
