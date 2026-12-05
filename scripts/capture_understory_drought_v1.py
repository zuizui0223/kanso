import requests, pathlib, hashlib, json, io
from concurrent.futures import ThreadPoolExecutor
from openpyxl import load_workbook
OUT=pathlib.Path("build/understory-source");OUT.mkdir(parents=True,exist_ok=True)
BASE="https://zenodo.org/records/12748496/files/"
FILES={
"All_species_growth_sc.xlsx":"d1bc0a9fa1563c4a75b947245a6f93c9",
"All_species_vit_sc.xlsx":"eacda901e48389fb4e15a8ba47c27175",
"README.md":"d5c9f859ae1051d2932a913c9dca1f83",
"Reproduction.xlsx":"94fead12596e1d1d3bcee4e8bdb5f892",
"Species_responses_raw.xlsx":"f1d77be7c6eade1dc72af7b4a811fb3e",
"sitelevel_data.xlsx":"7f4a655554552584d52d754fd6f8b82c"
}
def capture(item):
    name,md5=item;url=BASE+name+"?download=1"
    r=requests.get(url,timeout=(15,60),headers={"User-Agent":"284b public data research/1.0"})
    r.raise_for_status()
    raw=r.content
    if hashlib.md5(raw).hexdigest()!=md5:raise ValueError("published MD5 differs: "+name)
    (OUT/name).write_bytes(raw)
    rec={"url":url,"md5":md5,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw)}
    if name.endswith(".xlsx"):
        wb=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
        rec["sheets"]=[{"name":s.title,"dimensions":[s.max_row,s.max_column],"first_row":[str(v) for v in next(s.values)]} for s in wb]
    return name,rec
with ThreadPoolExecutor(max_workers=4) as ex:
    data=dict(ex.map(capture,FILES.items()))
r={"schema":"284b.understory_drought_capture.v1","status":"acquired_source_only","doi":"10.5061/dryad.pnvx0k6x4","files":data,"new_confirmatory_endpoints":0}
(OUT/"source_receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("RESULT_JSON",json.dumps(r),flush=True)
print("SOURCE_README", (OUT/"README.md").read_text(),flush=True)
