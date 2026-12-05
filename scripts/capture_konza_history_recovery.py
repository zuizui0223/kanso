#!/usr/bin/env python3
"""Capture exact DOI-linked EDI package metadata and biomass table; no outcome summaries."""
import hashlib,json,pathlib,re,urllib.parse,xml.etree.ElementTree as ET,requests,pandas as pd,io
OUT=pathlib.Path("build/konza_source");OUT.mkdir(parents=True,exist_ok=True)
DOI="10.6073/pasta/97b5d9a9babaeb989bd08deb52239108";BASE="https://pasta.lternet.edu"
scope="knb-lter-knz";identifier="128";attempts=[]
def get(url,tag):
    try:
        r=requests.get(url,timeout=45);attempts.append(dict(tag=tag,url=url,status=r.status_code,bytes=len(r.content),final_url=r.url));return r
    except requests.RequestException as e:
        attempts.append(dict(tag=tag,url=url,error=str(e)));return None
def ok(r):return r is not None and r.ok
def digest(b):return hashlib.sha256(b).hexdigest()
r=get("https://api.datacite.org/dois/"+DOI,"datacite")
dc=r.json()["data"]["attributes"] if ok(r) else {}
resolve=get("https://doi.org/"+DOI,"doi")
revs=get(BASE+"/package/eml/"+scope+"/"+identifier,"revisions")
rr=sorted(set(re.findall(r"(?m)^\s*(\d+)\s*$",revs.text)),key=int) if ok(revs) else []
# Only accept revision whose public PASTA DOI exactly matches the nominated article data DOI.
candidate=[]
for rev in rr:
    uri=f"{BASE}/package/doi/eml/{scope}/{identifier}/{rev}"
    a=get(uri,"revision_doi")
    if ok(a) and DOI.lower() in a.text.lower():candidate.append(rev)
rec={"doi":DOI,"datacite":dc,"attempts":attempts,"candidate_revisions":candidate,"status":"blocked_or_identity_unresolved"}
if len(candidate)==1:
    rev=candidate[0];pkg=f"{scope}/{identifier}/{rev}";rec["package_id"]=pkg.replace("/",".")
    eml=get(BASE+"/package/metadata/eml/"+pkg,"eml")
    ent=get(BASE+"/package/data/eml/"+pkg,"entities")
    if ok(eml) and ok(ent):
        (OUT/"metadata.xml").write_bytes(eml.content)
        root=ET.fromstring(eml.content)
        for elem in root.iter():elem.tag=elem.tag.split("}")[-1]
        tables=[]
        for x in root.findall(".//dataTable"):
            tables.append({"entityName":x.findtext("entityName"),"description":x.findtext("entityDescription"),"objectName":x.findtext(".//objectName"),"urls":[u.text for u in x.findall(".//online/url")],"attributes":[ET.tostring(y,encoding="unicode") for y in x.findall(".//attribute")],"physical":[ET.tostring(y,encoding="unicode") for y in x.findall("./physical")]})
        rec["tables"]=tables
        rec["methods"]= [ET.tostring(x,encoding="unicode") for x in root.findall(".//methods")]
        rec["abstract"]=[ET.tostring(x,encoding="unicode") for x in root.findall(".//abstract")]
        urls=[u.strip() for u in ent.text.splitlines() if u.strip()]
        data=[]
        # Download package data entities through public PASTA listing. Verify exact package path.
        for i,url in enumerate(urls):
            url=urllib.parse.urljoin(BASE,url)
            if not url.startswith(BASE+"/package/data/eml/"+pkg+"/"):continue
            a=get(url,"data_entity")
            if not ok(a):continue
            b=a.content;fn=f"entity_{i:02d}.dat";(OUT/fn).write_bytes(b)
            entry={"url":url,"file":fn,"sha256":digest(b),"bytes":len(b)}
            try:
                # First use EML-style CSV; if it is a TSV, choose a literal tab.
                first=b.splitlines()[0]
                sep="\t" if first.count(b"\t")>first.count(b",") else ","
                d=pd.read_csv(io.BytesIO(b),sep=sep,encoding="latin1")
                cols={}
                for c in d:
                    v=d[c];z={"dtype":str(v.dtype),"nonmissing":int(v.notna().sum()),"distinct":int(v.nunique(dropna=True))}
                    if re.search(r"year|date|treat|history|shelter|plot|rep|species|spcode|group|sample|quadr|block|site|burn",str(c),re.I) and z["distinct"]<=60 and not re.search(r"mass|anpp|weight|cover|prod",str(c),re.I):
                        z["levels"]=sorted(map(str,v.dropna().unique()))
                    cols[str(c)]=z
                entry["schema"]={"rows":len(d),"columns":cols,"separator":sep}
            except Exception as e:entry["schema_error"]=str(e)
            data.append(entry)
        rec.update(entities=data,eml_sha256=digest(eml.content),status="captured_exact_package" if data else "blocked_data_entities")
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False)+"\n")
# Keep terminal log compact; full metadata stays in artifact.
short={k:v for k,v in rec.items() if k not in ["datacite","methods","abstract"]}
short["datacite_title"]=dc.get("titles");short["datacite_url"]=dc.get("url")
print("KONZA_SOURCE_JSON",json.dumps(short,ensure_ascii=False),flush=True)
