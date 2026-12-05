#!/usr/bin/env python3
"""Capture fixed PKU GIMMS AVHRR-only archives; aggregate deterministic pixel samples."""
import argparse,hashlib,io,json,pathlib,re,zipfile
import numpy as np
import requests
import rasterio
from rasterio.io import MemoryFile
from rasterio.windows import Window
RECORD=8253971
SPAN={"1982_1990":"05e0e7744c644de87c8209f3e9029d09","1991_2000":"ad30d1d6baae9edcaa97e5829b5b57fe","2001_2010":"680866e7d0c191fc4c711249e9610d72","2011_2015":"f5a55180ba9d7298585715931d61470d"}
def grab(url,path,md5,limit):
    h=hashlib.md5();s=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(20,180),headers={"User-Agent":"284b-reproducible-satellite-climate/1.0"}) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b)
                if n>limit:raise ValueError("size limit exceeded")
                h.update(b);s.update(b);f.write(b)
    if h.hexdigest()!=md5:raise ValueError("published MD5 mismatch")
    return {"url":url,"bytes":n,"md5":h.hexdigest(),"sha256":s.hexdigest()}
def main():
    p=argparse.ArgumentParser();p.add_argument("--span",choices=SPAN,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    name=f"PKU_GIMMS_NDVI_AVHRR_solely_{a.span}.zip";first,last=map(int,a.span.split("_"))
    archive=a.out/"source.zip";meta=grab(f"https://zenodo.org/records/{RECORD}/files/{name}?download=1",archive,SPAN[a.span],900_000_000)
    print("SOURCE_VERIFIED",json.dumps(meta),flush=True)
    # Native row 720 is latitude 30N; row 1080 is the equator.
    # Cell rows run 28.75,...,1.25; columns -178.75,...,+178.75.
    rows=(np.arange(12)[:,None]*30+np.arange(2,30,5)[None,:]).reshape(-1)
    cols=(np.arange(144)[:,None]*30+np.arange(2,30,5)[None,:]).reshape(-1)
    out=[];out_le1=[];out_q0=[];records=[];ref=None
    with zipfile.ZipFile(archive) as z:
        allnames=z.namelist()
        (a.out/"archive_inventory.json").write_text(json.dumps([{"name":i.filename,"size":i.file_size,"crc32":f"{i.CRC:08x}"} for i in z.infolist()],indent=2))
        selected={}
        for n in allnames:
            b=pathlib.PurePosixPath(n).name
            if not b.lower().endswith((".tif",".tiff")) or b.startswith("._"):continue
            matches=re.findall(r"(?<!\d)(\d{8})(?!\d)",b)
            dates=[v for v in matches if first<=int(v[:4])<=last and 1<=int(v[4:6])<=12 and 1<=int(v[6:])<=31]
            if len(dates)!=1:raise ValueError("ambiguous date "+n)
            date=dates[0]
            if int(date[4:6]) not in range(5,9):continue
            if date in selected:raise ValueError("duplicate date "+date)
            selected[date]=n
        for y in range(first,last+1):
            dates=sorted(d for d in selected if int(d[:4])==y)
            assert len(dates)==8 and all(sum(int(d[4:6])==m for d in dates)==2 for m in range(5,9)),(y,dates)
            total=np.zeros((12,144,36),np.uint16);valid=np.ones(total.shape,bool);valid_le1=valid.copy();valid_q0=valid.copy()
            for date in dates:
                raw=z.read(selected[date]);sha=hashlib.sha256(raw).hexdigest()
                with MemoryFile(raw) as mem,mem.open() as ds:
                    assert ds.width==4320 and 1080<=ds.height<=2160 and ds.count==2,(ds.width,ds.height,ds.count)
                    assert ds.crs is not None and ds.crs.is_geographic
                    assert np.allclose(tuple(ds.transform)[:6],[1/12,0,-180,0,-1/12,90],atol=1e-6),ds.transform
                    assert tuple(ds.dtypes)==("uint16","uint16"),ds.dtypes
                    ar=ds.read(1,window=Window(0,720,4320,360),masked=False)
                    def subsample(a):return a[np.ix_(rows,cols)].reshape(12,6,144,6).transpose(0,2,1,3).reshape(12,144,36)
                    q=subsample(ar);qc=subsample(ds.read(2,window=Window(0,720,4320,360),masked=False))
                    if not np.all((q<=1000)|(q==65535)):raise ValueError("unexpected NDVI codes")
                    if not np.all(np.isin(qc,[0,1,2,3,65535])):raise ValueError(("unexpected QC codes",np.unique(qc).tolist()))
                    # QC=3 is present in published archives but not documented for AVHRR-only.
                    # Retain it as unqualified; do not assign a biological value or impute.
                    ok=(q<=1000)&(qc<=2)
                    total+=np.where(ok,q,0).astype(np.uint16);valid&=ok;valid_le1&=ok&(qc<=1);valid_q0&=ok&(qc==0)
                    rec={"date":date,"member":selected[date],"sha256":sha,"valid_sample_pixels":int(ok.sum()),"qc_counts_among_valid":{str(k):int((ok&(qc==k)).sum()) for k in [0,1,2]},"qc_counts_all_samples":{str(k):int((qc==k).sum()) for k in [0,1,2,3,65535]},"undocumented_qc3_numeric_ndvi_count":int(((qc==3)&(q<=1000)).sum()),"nodata":str(ds.nodata),"crs":str(ds.crs),"transform":list(ds.transform),"shape":[ds.height,ds.width,ds.count]}
                    records.append(rec)
            out_le1.append(np.where(valid_le1,total,65535).astype(np.uint16));out_q0.append(np.where(valid_q0,total,65535).astype(np.uint16))
            total[~valid]=65535
            out.append(total);print("YEAR",y,"complete_samples",int(valid.sum()),"qc_le1",int(valid_le1.sum()),"qc0",int(valid_q0.sum()),flush=True)
    result=a.out/"annual_samples.npz"
    np.savez_compressed(result,years=np.arange(first,last+1),sums=np.stack(out),sums_qc_le1=np.stack(out_le1),sums_qc0=np.stack(out_q0),lat=28.75-2.5*np.arange(12),lon=-178.75+2.5*np.arange(144))
    rec={"schema":"284b.pku_ndvi_lowlat_sample.v1","span":a.span,"source":meta,"sample_sha256":hashlib.sha256(result.read_bytes()).hexdigest(),"shape":list(np.stack(out).shape),"composites":records,"scale":"sum of 8 native values /8000; 65535 missing","new_confirmatory_endpoints":0}
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    archive.unlink();print("RESULT_JSON",json.dumps({k:v for k,v in rec.items() if k!="composites"}),flush=True)
if __name__=="__main__":main()
