#!/usr/bin/env python3
"""Low-latitude target selected before either sensor's outcomes."""
import argparse,hashlib,json,pathlib,tempfile,zipfile
import numpy as np
import pandas as pd
import xarray as xr
from analyze_satellite_drought_concentration_v1 import require,digest,unzip_member,exact_idx,axes,ordered,GPCC_SHA,FOREST_MD5
LAT=28.75-2.5*np.arange(12);LON=-178.75+2.5*np.arange(144)
def main():
    p=argparse.ArgumentParser();p.add_argument('--forest',type=pathlib.Path,required=True);p.add_argument('--climate',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as t:
        t=pathlib.Path(t);zpath=unzip_member(a.forest,'forest_cover.zip',t/'forest.zip')
        require(digest(zpath,'md5')==FOREST_MD5,'forest MD5')
        name='MODIS-TERRA_C6.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0.5degree__UHAM-ICDC__20000305__fv0.01.nc'
        file=unzip_member(zpath,name,t/'forest.nc')
        lats=(LAT[:,None]+np.array([1,.5,0,-.5,-1])[None,:]).ravel()
        lons=(LON[:,None]+np.array([-1,-.5,0,.5,1])[None,:]).ravel()
        with xr.open_dataset(file,decode_times=True) as ds:
            v=ds['forestcoverfraction'];require(v.attrs.get('units')=='percent','forest units changed')
            la=next(k for k in v.dims if k.lower() in ('lat','latitude'));lo=next(k for k in v.dims if k.lower() in ('lon','longitude'))
            for d in list(v.dims):
                if d not in (la,lo):require(v.sizes[d]==1,'forest not annual');v=v.isel({d:0},drop=True)
            v=v.transpose(la,lo).isel({la:exact_idx(np.asarray(v[la]),lats),lo:exact_idx((np.asarray(v[lo])+180)%360-180,lons)})
            arr=np.asarray(v,float)
        arr=arr.reshape(12,5,144,5).transpose(0,2,1,3);valid=np.isfinite(arr)&(arr>=0)&(arr<=100)
        w=np.cos(np.deg2rad(lats.reshape(12,5)))[:,None,:,None];den=(valid*w).sum(axis=(-2,-1));n=valid.sum(axis=(-2,-1))
        cover=np.divide((np.where(valid,arr,0)*w).sum(axis=(-2,-1)),den,out=np.full((12,144),np.nan),where=n>=20)
        gpcc=unzip_member(a.climate,'gpcc.nc',t/'gpcc.nc');require(digest(gpcc)==GPCC_SHA,'GPCC SHA')
        with xr.open_dataset(gpcc,decode_times=True) as ds:
            tt,la,lo=axes(ds);v=ordered(ds['precip'],tt,la,lo,LAT,LON)
            yy=np.asarray(v[tt].dt.year);mm=np.asarray(v[tt].dt.month);x=np.asarray(v,float)
        lookup={(int(y),int(m)):i for i,(y,m) in enumerate(zip(yy,mm))};require(len(lookup)==len(yy),'duplicate months')
        x=np.where(x>=0,x,np.nan)
        s=np.stack([x[[lookup[(y,m)] for m in range(5,9)]].sum(axis=0) for y in range(1940,2001)])
        count=np.isfinite(s).sum(axis=0)
        with np.errstate(invalid='ignore',divide='ignore'):
            mean=np.nanmean(s,axis=0);cv=np.nanstd(s,axis=0)/mean
        good=(count>=55)&(mean>0)&np.isfinite(cv)
        rows=[]
        for i,j in np.argwhere(np.isfinite(cover)):
            f=float(cover[i,j]);lon=float(LON[j]);rows.append(dict(cell=int((24+i)*144+j),i=int(i),j=int(j),lat=float(LAT[i]),lon=lon,forest=f,forest_valid_subcells=int(n[i,j]),forest_class='rich' if f>=40 else 'sparse' if f<=10 else 'middle',sector='AM' if lon< -30 else 'WE' if lon<60 else 'EA',summer_mean=float(mean[i,j]) if good[i,j] else None,summer_cv=float(cv[i,j]) if good[i,j] else None,summer_reference_years=int(count[i,j])))
    c=pd.DataFrame(rows).sort_values('cell').reset_index(drop=True);require(c.cell.is_unique and (c.lat>0).all() and (c.lat<30).all(),'target geometry')
    f=a.out/'target.csv';c.to_csv(f,index=False)
    rec={'schema':'284b.lowlat_target.v1','cells':len(c),'target_sha256':digest(f),'forest_classes':c.forest_class.value_counts().to_dict(),'sectors':c.sector.value_counts().to_dict(),'climate_complete':int(c.summer_cv.notna().sum()),'forest_md5':FOREST_MD5,'gpcc_sha256':GPCC_SHA,'new_confirmatory_endpoints':0}
    (a.out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print('LOWLAT_TARGET_JSON',json.dumps(rec),flush=True)
if __name__=='__main__':main()
