#!/usr/bin/env python3
"""Retrieve two fixed official NOAA archives; no outcome fitting here."""
import pathlib, requests, hashlib, json, zipfile
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/noaa-macro-source");OUT.mkdir(parents=True,exist_ok=True)
SOURCES={
"chronologies.zip":"https://www.ncei.noaa.gov/pub/data/paleo/treering/chronologies/breitenmoser2014/breitenmoser2014.zip",
"gpcc.nc":"https://psl.noaa.gov/thredds/fileServer/Datasets/gpcc/full_v2020/precip.mon.total.2.5x2.5.v2020.nc"}
def grab(x):
    name,url=x;f=OUT/name;h=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(20,90),headers={"User-Agent":"284b reproducible ecological analysis/1.0"}) as r:
        r.raise_for_status()
        with f.open("wb") as w:
            for b in r.iter_content(2**20):
                n+=len(b)
                if n>100_000_000:raise ValueError("unexpected size")
                h.update(b);w.write(b)
    info={"url":url,"bytes":n,"sha256":h.hexdigest()}
    if name.endswith(".zip"):
        with zipfile.ZipFile(f) as z:
            assert z.testzip() is None
            names=[i.filename for i in z.infolist() if not i.is_dir() and i.filename.lower().endswith(".txt") and not pathlib.PurePosixPath(i.filename).name.startswith("._")]
            info["text_members"]=len(names);info["sample_member"]=names[0]
            raw=z.read(names[0]).decode("utf-8",errors="replace")
            (OUT/"chronology_example.txt").write_text(raw)
            print("EXAMPLE_HEADER",raw[:7000],flush=True)
    return name,info
with ThreadPoolExecutor(max_workers=2) as ex: result=dict(ex.map(grab,SOURCES.items()))
r={"schema":"284b.noaa_macro_drought_capture.v1","status":"source_acquired_only","sources":result,"new_confirmatory_endpoints":0}
(OUT/"source_receipt.json").write_text(json.dumps(r,indent=2)+"\n");print("RESULT_JSON",json.dumps(r),flush=True)
