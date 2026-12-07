"""Transport-only repair: fixed NOAA datasets, 1950-2019 subsets."""
import argparse,hashlib,json,time,struct
from pathlib import Path
from urllib.parse import urlencode,quote
import numpy as np,requests,xarray as xr
SOURCES={
 "soil":("Datasets/cpcsoil/soilw.mon.mean.v2.nc","soilw","noaa_psl_fd1c_3970_e940",.5),
 "air":("Datasets/ncep.reanalysis/Monthlies/surface/air.sig995.mon.mean.nc","air","noaa_psl_d240_06da_85b8",2.5),
 "rh":("Datasets/ncep.reanalysis/Monthlies/surface/rhum.sig995.mon.mean.nc","rhum","noaa_psl_5044_a685_b2d5",2.5)
}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def validate(z,y0,y1,label):
    z=z.rename({k:v for k,v in [("latitude","lat"),("longitude","lon")] if k in z.dims}).transpose("time","lat","lon")
    z=z.assign_coords(lon=z.lon%360).sortby("lat").sortby("lon").sel(time=slice(f"{y0}-01-01",f"{y1}-12-31"))
    z=z.where((z.lat>=23)&(z.lat<=53)&(z.lon>=254)&(z.lon<=301),drop=True).load()
    dates=list(zip(z.time.dt.year.to_numpy().tolist(),z.time.dt.month.to_numpy().tolist()))
    assert dates==[(y,m) for y in range(y0,y1+1) for m in range(1,13)],("dates",len(dates))
    assert len(z.lat)>=8 and len(z.lon)>=12 and float(z.lat.min())<=26 and float(z.lat.max())>=50 and float(z.lon.min())<=257 and float(z.lon.max())>=298,("coverage",z.shape)
    unit=str(z.attrs.get("units","")).lower()
    assert unit in {"soil":["mm","millimeters","millimeter"],"air":["degc","degree_celsius","degrees_celsius","celsius","deg_c","degree_c"],"rh":["%","percent","percentage"]}[label],("units",unit)
    return z
def fetch(url):
    with requests.get(url,stream=True,timeout=(12,35),headers={"User-Agent":"FIA climate analysis/1.0","Accept-Encoding":"identity"}) as r:
        r.raise_for_status()
        return b"".join(r.iter_content(1<<20))
def dap_parse(data,var,label,y0,y1):
    # DAP2 Grid: numeric arrays preceded by duplicate 32-bit element counts.
    header,sep,buf=data.partition(b"Data:\n")
    if not sep:header,sep,buf=data.partition(b"Data:\r\n")
    assert sep and b"Grid" in header and b"Float32 "+var.encode() in header,header[:350]
    import re
    m=re.search(rb"Float32 "+var.encode()+rb"\[time = (\d+)\]\[lat = (\d+)\]\[lon = (\d+)\]",header)
    assert m,header[:500]
    nt,ny,nx=map(int,m.groups());off=0
    def arr(n,dtype):
        nonlocal off
        a,b=struct.unpack_from(">II",buf,off);off+=8
        assert a==b==n,(a,b,n,off)
        dt=np.dtype(dtype);v=np.frombuffer(buf,dtype=dt,count=n,offset=off).astype(dt.newbyteorder("="));off+=n*dt.itemsize
        return v
    vals=arr(nt*ny*nx,">f4").reshape(nt,ny,nx)
    tt=arr(nt,">f8");la=arr(ny,">f4");lo=arr(nx,">f4")
    assert off==len(buf),(off,len(buf))
    units="days since 1800-01-01 00:00:00" if label=="soil" else "hours since 1800-01-01 00:00:00"
    d=xr.Dataset({var:(("time","lat","lon"),vals,{"units":{"soil":"mm","air":"degC","rh":"%"}[label],"missing_value":-9.96921e36})},coords={"time":("time",tt,{"units":units}),"lat":la,"lon":lo})
    return xr.decode_cf(d)[var]
def main():
    a=argparse.ArgumentParser();a.add_argument("--label",choices=SOURCES,required=True);args=a.parse_args()
    label=args.label;path,var,erd,step=SOURCES[label]
    o=Path("build/climate")/label;o.mkdir(parents=True,exist_ok=True)
    slices=[(y,min(y+9,2019)) for y in range(1950,2020,10)] if label=="soil" else [(1950,2019)]
    chunks=[];recs=[]
    for y0,y1 in slices:
        # DAP grid coordinates are fixed by published dataset axes: time starts Jan 1948.
        i0=(y0-1948)*12;i1=(y1-1948+1)*12-1
        # Fixed bounding box includes at most the original 24..52 N, 255..300 E grid centers.
        yy=np.arange(89.75,-90,-.5) if label=="soil" else np.arange(90,-90.1,-2.5)
        xx=np.arange(.25,360,.5) if label=="soil" else np.arange(0,360,2.5)
        il=np.flatnonzero((yy>=24)&(yy<=52));jl=np.flatnonzero((xx>=255)&(xx<=300))
        query=f"{var}[{i0}:1:{i1}][{il[0]}:1:{il[-1]}][{jl[0]}:1:{jl[-1]}]"
        ncss={"var":var,"north":52,"south":24,"west":-105,"east":-60,"horizStride":1,"time_start":f"{y0}-01-01T00:00:00Z","time_end":f"{y1}-12-31T23:59:59Z","timeStride":1,"accept":"netcdf3"}
        eq=f"{var}[({y0}-01-01T00:00:00Z):1:({y1}-12-01T00:00:00Z)][({yy[il[0]]}):1:({yy[il[-1]]})][({xx[jl[0]]}):1:({xx[jl[-1]]})]"
        # Keep NCEP's same product via original server; CPC ERDDAP same dataset verified.
        urls=[("dap","https://psl.noaa.gov/thredds/dodsC/"+path+".dods?"+quote(query,safe=":[]")),
              ("ncss","https://www.psl.noaa.gov/thredds/ncss/grid/"+path+"?"+urlencode(ncss))]
        if label=="soil":urls.append(("erddap","https://upwell.pfeg.noaa.gov/erddap/griddap/"+erd+".nc?"+quote(eq,safe=":")))
        urls.append(("dap","https://www.psl.noaa.gov/thredds/dodsC/"+path+".dods?"+quote(query,safe=":[]")))
        failures=[]
        for typ,url in urls:
            raw=o/f"{y0}-{y1}.raw"
            try:
                data=fetch(url);raw.write_bytes(data)
                if typ=="dap":z=dap_parse(data,var,label,y0,y1)
                else:
                    with xr.open_dataset(raw) as ds:z=ds[var].load()
                z=validate(z,y0,y1,label)
                # Require exact published subset centers; no remapping at acquisition.
                assert np.array_equal(z.lat.to_numpy(),yy[il][::-1]) and np.array_equal(z.lon.to_numpy(),xx[jl])
                chunk=o/f"{y0}-{y1}.nc"
                z.to_dataset(name=var).to_netcdf(chunk)
                rec={"label":label,"method":typ,"url":url,"raw_sha256":digest(raw),"raw_bytes":len(data),"netcdf_sha256":digest(chunk),"shape":list(z.shape),"failed_attempts":failures}
                recs.append(rec);chunks.append(z);print("CHUNK",json.dumps(rec),flush=True)
                break
            except Exception as e:
                failures.append({"url":url,"error":str(e)});print("ACQUIRE_FAILED",label,y0,typ,str(e)[:1000],flush=True)
        else:
            (o/"failure.json").write_text(json.dumps({"completed":recs,"missing":[y0,y1],"failures":failures},indent=2));raise RuntimeError(f"unresolved {label} {y0}")
    z=validate(xr.concat(chunks,dim="time"),1950,2019,label)
    dest=o/(label+".nc");z.to_dataset(name=var).to_netcdf(dest)
    receipt={"label":label,"source_path":path,"chunks":recs,"sha256":digest(dest),"bytes":dest.stat().st_size,"dims":list(z.shape),"units":str(z.attrs.get("units",""))}
    (o/"receipt.json").write_text(json.dumps(receipt,indent=2));print("CLIMATE_RECEIPT",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
