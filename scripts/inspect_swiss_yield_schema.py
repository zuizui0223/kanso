import pathlib,json,hashlib,re,requests,pandas as pd
p=pathlib.Path("build/swiss_sources");o=pathlib.Path("build/swiss_verified");o.mkdir(parents=True,exist_ok=True)
receipt=json.loads(pathlib.Path("results/swiss_yield_source_preflight_20261206.json").read_text())
z={}
for f in receipt["figshare"]["files"]:
    q=p/"figshare"/f["file"];assert hashlib.sha256(q.read_bytes()).hexdigest()==f["sha256"]
    d=pd.read_excel(q,sheet_name="Data")
    m=pd.read_excel(q,sheet_name="Metadata",header=None).fillna("").astype(str)
    k=[k for k in d if k not in ["aboveground_productivity","N_availability","SLA","leaf_N_content","leaf_bulk_d15N","leaf_bulk_d13C","leaf_bulk_d18O","mn_daily_SWP","date"]]
    z[f["file"]]={"metadata":m.values.tolist(),"design_levels":{c:sorted(map(str,d[c].dropna().unique())) for c in k if d[c].nunique()<=64},"regrowth_support":d.groupby(["regrowth"]+(["N-fertilization","soil_treatment","plant_treatment"] if "pot" in d else ["N-fertilization","drought_treatment"])).aboveground_productivity.agg(["size","count"]).reset_index().to_dict("records") if "regrowth" in d else []}
# Resolve exact published researchdata UUID; public DSpace endpoints only.
base="https://www.research-collection.ethz.ch/server/api";uid="e5016f6d-4da8-418a-9107-e9ef3c31d78e";attempt=[]
def get(url):
    try:
        r=requests.get(url,timeout=25);attempt.append({"url":url,"status":r.status_code,"bytes":len(r.content)});return r
    except requests.RequestException as e:attempt.append({"url":url,"error":str(e)});return None
def js(r):
    try:return r.json() if r is not None and r.ok else {}
    except ValueError:return {}
item=js(get(base+"/core/items/"+uid));eth={"item_uuid":uid,"item_name":item.get("name"),"files":[]}
if item.get("uuid")==uid and ("000786416" in json.dumps(item) or "786416" in json.dumps(item)):
    bundles=js(get(base+"/core/items/"+uid+"/bundles?size=100"))
    for b in bundles.get("_embedded",{}).get("bundles",[]):
        if b.get("name")!="ORIGINAL":continue
        bits=js(get(base+"/core/bundles/"+b["uuid"]+"/bitstreams?size=100"))
        for f in bits.get("_embedded",{}).get("bitstreams",[]):
            if f.get("sizeBytes",0)>100000000:continue
            a=get(base+"/core/bitstreams/"+f["uuid"]+"/content")
            if a is None or not a.ok:continue
            name=pathlib.PurePosixPath(f["name"]).name;raw=a.content
            assert len(raw)==f["sizeBytes"]
            ck=f.get("checkSum",{});alg=str(ck.get("checkSumAlgorithm","")).lower().replace("-","")
            if alg in ("md5","sha1","sha256"):assert hashlib.new(alg,raw).hexdigest().lower()==ck["value"].lower()
            (o/name).write_bytes(raw)
            info={"file":name,"size":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"checksum":ck}
            if name.lower().endswith(".csv"):
                d=pd.read_csv(o/name,sep=None,engine="python");info.update(rows=len(d),columns=list(d.columns))
            elif name.lower().endswith(".xlsx"):
                info["sheets"]={k:{"rows":len(d),"columns":list(map(str,d.columns))} for k,d in pd.read_excel(o/name,sheet_name=None).items()}
            elif name.lower().endswith(".zip"):
                import zipfile
                with zipfile.ZipFile(o/name) as a:
                    assert a.testzip() is None;info["members"]=[{"path":x.filename,"bytes":x.file_size} for x in a.infolist()]
            eth["files"].append(info)
res={"figshare":z,"eth":eth,"attempts":attempt}
(o/"schema.json").write_text(json.dumps(res,indent=2,ensure_ascii=False)+"\n");print("SWISS_LOCK_JSON",json.dumps(res,ensure_ascii=False),flush=True)
