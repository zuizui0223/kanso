#!/usr/bin/env python3
"""Capture MOD44B 0.5 degree forest-context source; no NDVI outcomes."""
import hashlib,json,pathlib,zipfile,requests
OUT=pathlib.Path("build/forest-context");OUT.mkdir(parents=True,exist_ok=True)
name="MODIS-TERRA_C6.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0.5degree__UHAM-ICDC__2000-2021__fv0.01.nc.zip"
url="https://www.fdr.uni-hamburg.de/api/files/fb3ebf2b-8f39-4d3c-ac54-92eafa5b1ec5/"+name
r=requests.get(url,timeout=(20,120));r.raise_for_status();b=r.content
assert hashlib.md5(b).hexdigest()=="6559d55e424d3486d967143bc6e2e52c"
f=OUT/"forest_cover.zip";f.write_bytes(b)
with zipfile.ZipFile(f) as z:
    assert z.testzip() is None
    names=z.namelist()
d={"url":url,"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"members":names,"new_confirmatory_endpoints":0}
(OUT/"receipt.json").write_text(json.dumps(d,indent=2)+"\n");print("RESULT_JSON",json.dumps(d),flush=True)
