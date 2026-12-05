#!/usr/bin/env python3
"""Re-extract exact verified VIIRS source dates at the independently defined low-latitude coordinates."""
import argparse,hashlib,json,pathlib,re,tempfile
import numpy as np
import pandas as pd
from netCDF4 import Dataset,num2date
from capture_viirs_independent_support_v1 import BASE,DATES,request,grab_day,coordinates,sample_var
from analyze_viirs_native_qa_v2 import schema_lock,flags
from audit_satellite_regional_qc_v1 import require
SHA={
'20140515':'379b15a0b5e80efcac63cf1780f8689a77508d0939aaecc9d2972cb95225f411',
'20140615':'0c9f5c1c0272c021ded054900ff3b62fad5860cc3256e09f9a099315cf0c0946',
'20140715':'2dff48444c689de77182cd05ba52015a12d3650d2281deb9689deab7d92a8061',
'20140815':'462bac1489068585e98bc7358b80ff7f0ab239979b47e6919b5f5baa5420525b',
'20150515':'0c8dbdb9a7edd9d3b2e989f8abff3f97b62419d436559dab207780b5147544fd',
'20150615':'7d32d72bdf7370914c2e3201787b82f0b498babcd2a97f91b9e89e9a730e6f3c',
'20150715':'3fd7b544854945ffd7a4768adc7152ae974344b66399e844bc4f04cd2ef92b68',
'20150815':'f691b435b7bcd87929d64637818ab02921e7d7caa08b1685a933358715b155a0'}
def target(folder):
    f=folder/'target.csv';r=json.loads((folder/'receipt.json').read_text())
    require(r['schema']=='284b.lowlat_target.v1' and hashlib.sha256(f.read_bytes()).hexdigest()==r['target_sha256'],'target receipt')
    c=pd.read_csv(f);require(len(c)==c.cell.nunique()==r['cells'],'target keys')
    require(np.allclose(c.lat,28.75-2.5*c.i) and np.allclose(c.lon,-178.75+2.5*c.j),'target geometry')
    require((c.lat>0).all() and (c.lat<30).all() and (c.forest_valid_subcells>=20).all(),'target eligibility')
    require(np.array_equal(c.cell,(24+c.i)*144+c.j),'global cell keys')
    return c,r['target_sha256']
def grid(c):
    rows=[]
    for r in c.itertuples():
        for k,(i,j) in enumerate((i,j) for i in range(2,30,5) for j in range(2,30,5)):
            lat=90-(720+int(r.i)*30+i+.5)/12;lon=-180+(int(r.j)*30+j+.5)/12
            rows.append((r.cell,k,lat,lon,int(np.floor((90-lat)*20+1e-9)),int(np.floor((lon+180)*20+1e-9))))
    g=pd.DataFrame(rows,columns=['cell','pixel','sample_lat','sample_lon','ideal_row','ideal_col'])
    require(len(g)==len(c)*36 and not g.duplicated(['ideal_row','ideal_col']).any(),'sample keys')
    return g
def main():
    p=argparse.ArgumentParser();p.add_argument('--year',type=int,choices=[2014,2015],required=True);p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    c,th=target(a.target);g=grid(c);directory=BASE+str(a.year)+'/'
    names=sorted(set(re.findall(r'VIIRS-Land_v001_NPP13C1_S-NPP_\d{8}_c\d{14}\.nc',request(directory).text)))
    parts=[];receipts=[]
    with tempfile.TemporaryDirectory() as tmp:
        path=pathlib.Path(tmp)/'day.nc'
        for day in DATES(a.year):
            m=[v for v in names if '_'+day+'_c' in v];require(len(m)==1,'fixed source ambiguity '+day)
            n,h=grab_day(directory+m[0],path);require(h==SHA[day],'source differs from previous exact file '+day)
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
    r=dict(schema='284b.viirs_lowlat_raw.v1',year=a.year,target_sha256=th,dates=DATES(a.year),samples_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),receipts=receipts,new_confirmatory_endpoints=0)
    (a.out/'receipt.json').write_text(json.dumps(r,indent=2)+'\n');print('LOWLAT_YEAR',a.year,len(d),flush=True)
if __name__=='__main__':main()
