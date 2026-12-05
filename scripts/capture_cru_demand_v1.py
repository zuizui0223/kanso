#!/usr/bin/env python3
"""Climate-only acquisition; exact NOAA archive, fixed CRU 4.09 decades and variables."""
import argparse,calendar,gzip,hashlib,io,json,pathlib,re,zipfile
import numpy as np
import pandas as pd
import requests
import netCDF4 as nc
ROOT="https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.09/cruts.2503051245.v4.09"
NOAA="https://www.ncei.noaa.gov/pub/data/paleo/treering/chronologies/breitenmoser2014/breitenmoser2014.zip"
SHA="32af243db8980c9267cfa1197c8f18143d266ecb82414f18fd2a5a3c957bd048"
VARS={"tmp":("degrees Celsius","degC","C","degree_Celsius"),"vap":("hPa",),"pre":("mm/month","mm"),"pet":("mm/day",)}
def digest(b):return hashlib.sha256(b).hexdigest()
def retrieve(url,limit):
    with requests.get(url,stream=True,timeout=(20,120),headers={"User-Agent":"284b-reproducible-climate-subset/1.0"}) as r:
        r.raise_for_status();b=bytearray()
        for ch in r.iter_content(1024*1024):
            b.extend(ch)
            if len(b)>limit:raise ValueError("unexpected bytes "+url)
    return bytes(b)
def sites():
    b=retrieve(NOAA,20_000_000);assert digest(b)==SHA
    rows=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=[n for n in z.namelist() if n.endswith(".txt")];assert len(names)==2285
        for n in sorted(names):
            h={m[1].strip():m[2].strip() for l in z.read(n).decode("utf-8",errors="replace").splitlines() if (m:=re.match(r"^#\s*([^#:]+):\s*(.*)$",l))}
            try:
                la=float(h["Northernmost_Latitude"]);lo=float(h["Easternmost_Longitude"])
                if not(30<=la<90 and -180<=lo<=180 and la==float(h["Southernmost_Latitude"]) and lo==float(h["Westernmost_Longitude"])):continue
            except (KeyError,ValueError):continue
            lo=((lo+180)%360)-180
            i=int(np.floor((la+90)*2));j=int(np.floor((lo+180)*2))
            rows.append((pathlib.PurePosixPath(n).stem,la,lo,i,j))
    d=pd.DataFrame(rows,columns=["chronology","lat","lon","i","j"])
    assert d.chronology.is_unique
    return d
def capture(var,start,end,d,out):
    name=f"cru_ts4.09.{start}.{end}.{var}.dat.nc.gz";url=f"{ROOT}/{var}/{name}"
    raw=retrieve(url,100_000_000);sha=digest(raw);f=out/(name[:-3])
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as g, f.open("wb") as w:
        while chunk:=g.read(1024*1024):w.write(chunk)
    with nc.Dataset(f) as h:
        v=h[var];assert v.dimensions==("time","lat","lon"),v.dimensions
        unit=v.units;assert unit in VARS[var],(var,unit)
        lat=np.asarray(h["lat"][:]);lon=np.asarray(h["lon"][:])
        assert np.allclose(lat,np.arange(-89.75,90,.5)) and np.allclose(lon,np.arange(-179.75,180,.5))
        time=h["time"];dt=nc.num2date(time[:],time.units,calendar=getattr(time,"calendar","standard"))
        assert [(x.year,x.month) for x in dt]==[(y,m) for y in range(start,end+1) for m in range(1,13)]
        cells=d[["i","j"]].drop_duplicates().sort_values(["i","j"]).reset_index(drop=True);ii=cells.i.to_numpy();jj=cells.j.to_numpy()
        rows=[]
        for k,t in enumerate(dt):
            if t.year<1939 or t.year>2000:continue
            # One full monthly slice avoids netCDF orthogonal indexing mistakes.
            a=np.ma.filled(v[k,:,:].astype(float),np.nan)
            values=a[ii,jj]
            if "stn" in h.variables and h["stn"].dimensions==v.dimensions:
                stn=np.ma.filled(h["stn"][k,:,:].astype(float),np.nan)[ii,jj]
            else:stn=np.full(len(cells),np.nan)
            rows.append(pd.DataFrame({"i":ii,"j":jj,"year":t.year,"month":t.month,var:values,var+"_stn":stn}))
        meta={"url":url,"compressed_bytes":len(raw),"compressed_sha256":sha,"units":unit,"variable":var,"dimensions":list(v.dimensions),"grid_shape":[len(lat),len(lon)],"start":start,"end":end,"station_counts_available":"stn" in h.variables,"global_title":getattr(h,"title",""),"source":getattr(h,"source","")}
    f.unlink()
    return pd.concat(rows,ignore_index=True),meta
def main():
    p=argparse.ArgumentParser();p.add_argument("--start",type=int,required=True);p.add_argument("--out",type=pathlib.Path,required=True);p.add_argument("--var",choices=VARS,required=True);a=p.parse_args()
    assert a.start in range(1931,1992,10)
    a.out.mkdir(parents=True,exist_ok=True)
    d=sites();d.to_csv(a.out/"sites.csv",index=False)
    q,m=capture(a.var,a.start,a.start+9,d,a.out)
    f=a.out/"climate.csv.gz";q.to_csv(f,index=False,compression={"method":"gzip","mtime":0})
    m.update({"schema":"284b.cru_climate_subset.v1","rows":len(q),"cells":int(q[["i","j"]].drop_duplicates().shape[0]),"sites":len(d),"finite":int(q[a.var].notna().sum()),"subset_sha256":digest(f.read_bytes()),"sites_sha256":digest((a.out/"sites.csv").read_bytes()),"noaa_sha256":SHA})
    (a.out/"receipt.json").write_text(json.dumps(m,indent=2)+"\n")
    print("RESULT_JSON",json.dumps(m),flush=True)
if __name__=="__main__":main()
