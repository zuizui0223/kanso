#!/usr/bin/env python3
"""Verify original Zenodo archive, capture only the time series required for macro analysis."""
import requests, pathlib, hashlib, json, zipfile, re
OUT=pathlib.Path("build/macro-drought-source");OUT.mkdir(parents=True,exist_ok=True)
record=14659226
r=requests.get(f"https://zenodo.org/api/records/{record}",timeout=(20,60));r.raise_for_status()
meta=r.json();assert meta["id"]==record
(OUT/"metadata.json").write_text(json.dumps(meta,indent=2))
files=meta["files"]
print("AVAILABLE",json.dumps([{"key":x["key"],"size":x["size"],"checksum":x["checksum"]} for x in files]),flush=True)
f=[x for x in files if x["key"]=="Data.zip"]
assert len(f)==1;f=f[0]
assert f["size"]<300_000_000 and f["checksum"].startswith("md5:")
url=f"https://zenodo.org/records/{record}/files/Data.zip?download=1"
path=OUT/"source_download.zip"
h=hashlib.sha256();m=hashlib.md5();n=0
with requests.get(url,stream=True,timeout=(20,150)) as a:
    a.raise_for_status()
    with path.open("wb") as w:
        for b in a.iter_content(2**20):
            h.update(b);m.update(b);w.write(b);n+=len(b)
assert n==f["size"] and "md5:"+m.hexdigest()==f["checksum"]
selected={}
with zipfile.ZipFile(path) as z:
    members=z.infolist()
    (OUT/"source_inventory.json").write_text(json.dumps([{"name":i.filename,"size":i.file_size,"crc32":f"{i.CRC:08x}"} for i in members],indent=2))
    for x in members:
        base=pathlib.PurePosixPath(x.filename).name
        if x.is_dir() or base.startswith("._"):continue
        choose=(base.lower()=="metadata_final.csv" or ("1_Climate/" in x.filename and base.lower().endswith(".txt")) or base.lower().startswith("readme"))
        if not choose:continue
        assert base not in selected,("duplicate base",base)
        raw=z.read(x);(OUT/base).write_bytes(raw)
        selected[base]={"member":x.filename,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"crc32":f"{x.CRC:08x}"}
path.unlink()
for x in files:
    if x["key"].lower().startswith("readme") and x["size"]<100000:
        u=f"https://zenodo.org/records/{record}/files/{x['key']}?download=1";a=requests.get(u,timeout=(15,40));a.raise_for_status()
        assert "md5:"+hashlib.md5(a.content).hexdigest()==x["checksum"]
        name="record_"+x["key"];(OUT/name).write_bytes(a.content)
        selected[name]={"sha256":hashlib.sha256(a.content).hexdigest(),"bytes":len(a.content),"url":u}
receipt={"schema":"284b.pantropical_macro_drought_source.v1","status":"source_capture_only","record":record,"archive_url":url,"archive_bytes":n,"archive_sha256":h.hexdigest(),"archive_md5":m.hexdigest(),"selected":selected,"new_confirmatory_endpoints":0}
(OUT/"source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("RESULT_JSON",json.dumps(receipt),flush=True)
