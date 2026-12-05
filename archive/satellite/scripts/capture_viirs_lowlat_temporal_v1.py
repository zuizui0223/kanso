#!/usr/bin/env python3
"""First capture of eight pre-fixed 2016–2017 VIIRS files; same low-latitude target."""
import argparse,hashlib,json,pathlib,re,tempfile
import numpy as np
import pandas as pd
from netCDF4 import Dataset,num2date
from capture_viirs_lowlat_v1 import target,grid
from capture_viirs_independent_support_v1 import BASE,DATES,request,grab_day,coordinates,sample_var
from analyze_viirs_native_qa_v2 import schema_lock
from audit_satellite_regional_qc_v1 import require
TARGET_SHA="414a99c8e93e01600fcd32785fdab972f6f762eded7f03f7e7b444168d8d654e"
def main():
    p=argparse.ArgumentParser();p.add_argument('--year',type=int,choices=[2016,2017],required=True);p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    c,th=target(a.target);require(len(c)==473 and th==TARGET_SHA,'frozen target mismatch');g=grid(c);directory=BASE+str(a.year)+'/'
    names=sorted(set(re.findall(r'VIIRS-Land_v001_NPP13C1_S-NPP_\d{8}_c\d{14}\.nc',request(directory).text)))
    parts=[];receipts=[]
    with tempfile.TemporaryDirectory() as tmp:
        path=pathlib.Path(tmp)/'day.nc'
        for day in DATES(a.year):
            m=[v for v in names if '_'+day+'_c' in v];require(len(m)==1,'fixed source ambiguity '+day)
            n,h=grab_day(directory+m[0],path)
            with Dataset(path) as ds:
                la,lo,rr,cc,dy,dx=coordinates(ds,g)
                tv=ds.variables['time'];t=num2date(np.asarray(tv[:]).ravel()[0],tv.units,getattr(tv,'calendar','standard'))
                require(tv.size==1 and t.strftime('%Y%m%d')==day,'date mismatch')
                qa,_,qm=sample_var(ds,'QA',la,lo,rr,cc);nd,_,nm=sample_var(ds,'NDVI',la,lo,rr,cc)
                rec=dict(date=day,sha256=h,bytes=n,url=directory+m[0],qa_schema=qm,ndvi_schema=nm,lat_max_offset=dy,lon_max_offset=dx);schema_lock(rec)
            d=g.copy();d['date']=day;d['qa_raw']=qa.astype(np.uint16);d['ndvi_raw']=nd
            parts.append(d);receipts.append(rec);path.unlink();print('LOWLAT_DAY',day,h,len(d),flush=True)
    d=pd.concat(parts,ignore_index=True);require(len(d)==len(c)*36*4 and not d.duplicated(['cell','pixel','date']).any(),'raw sample keys')
    f=a.out/'samples.csv';d.to_csv(f,index=False)
    r=dict(schema='284b.viirs_lowlat_temporal_raw.v1',year=a.year,target_sha256=th,dates=DATES(a.year),samples_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),receipts=receipts,new_confirmatory_endpoints=0)
    (a.out/'receipt.json').write_text(json.dumps(r,indent=2)+'\n');print('LOWLAT_YEAR',a.year,len(d),flush=True)
if __name__=='__main__':main()
