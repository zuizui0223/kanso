import hashlib, json, pathlib, zipfile
from concurrent.futures import ThreadPoolExecutor
import requests
OUT=pathlib.Path("build/itrdb-external");OUT.mkdir(parents=True,exist_ok=True)
BASE="https://www.ncei.noaa.gov/pub/data/paleo/treering/chronologies/"
REGIONS=["asia","europe","canada","usa","mexico","africa"]
def grab(region):
    name=f"itrdb-v713-{region}-crn.zip";url=BASE+name
    try:
        r=requests.get(url,timeout=(20,90));r.raise_for_status();b=r.content
        assert len(b)<40_000_000
        (OUT/name).write_bytes(b)
        with zipfile.ZipFile(OUT/name) as z:
            assert z.testzip() is None
            entries=[i.filename for i in z.infolist() if not i.is_dir()]
        return region,{"status":"acquired","url":url,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),"members":len(entries),"sample_names":entries[:8]}
    except Exception as e:return region,{"status":"blocked","url":url,"error":type(e).__name__+": "+str(e)[:250]}
with ThreadPoolExecutor(max_workers=4) as ex:res=dict(ex.map(grab,REGIONS))
r={"schema":"284b.itrdb_v713_external_capture.v1","sources":res,"new_confirmatory_endpoints":0}
(OUT/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("RESULT_JSON",json.dumps(r),flush=True)
if any(v["status"]!="acquired" for v in res.values()):raise RuntimeError("source acquisition incomplete")
