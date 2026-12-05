import requests, pathlib, json, hashlib
from concurrent.futures import ThreadPoolExecutor
OUT=pathlib.Path("build/soil-legacy-source");OUT.mkdir(parents=True,exist_ok=True)
IDS=[29958161,29958134]
KEEP={57334760,57334691}
def one(i):
    root=OUT/str(i);root.mkdir(exist_ok=True)
    m=requests.get(f"https://api.figshare.com/v2/articles/{i}",timeout=(15,45));m.raise_for_status()
    j=m.json();assert j["id"]==i and j["doi"].startswith(f"10.6084/m9.figshare.{i}")
    (root/"metadata.json").write_text(json.dumps(j,indent=2))
    info=[]
    for f in j["files"]:
        name=pathlib.Path(f["name"]).name;size=f["size"]
        row={k:f.get(k) for k in ("id","name","size","download_url","computed_md5","supplied_md5")}
        if f["id"] not in KEEP:
            row["status"]="not_required_for_biomass_question"
        elif size>25_000_000:
            row["status"]="skipped_large_file"
        else:
            r=requests.get(f["download_url"],timeout=(20,90));r.raise_for_status();b=r.content
            assert len(b)==size and hashlib.md5(b).hexdigest()==f["computed_md5"],name
            (root/name).write_bytes(b);row.update({"status":"acquired","sha256":hashlib.sha256(b).hexdigest()})
        info.append(row)
    return {"id":i,"doi":j["doi"],"title":j["title"],"version":j["version"],"files":info}
res=[]
with ThreadPoolExecutor(max_workers=3) as e:
    futs={i:e.submit(one,i) for i in IDS}
    for i,f in futs.items():
        try:res.append(f.result())
        except Exception as x:res.append({"id":i,"error":type(x).__name__+": "+str(x)[:500]})
receipt={"schema":"284b.soil_legacy_source.v1","status":"source_capture_only","sources":res,"new_confirmatory_endpoints":0}
(OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("RESULT_JSON",json.dumps(receipt),flush=True)
