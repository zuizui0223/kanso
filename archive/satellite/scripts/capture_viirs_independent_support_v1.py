#!/usr/bin/env python3
"""Acquire and sample fixed VIIRS dates; preserve every planned observation opportunity."""
import argparse, hashlib, io, json, pathlib, re, tempfile, zipfile
from datetime import date
import numpy as np
import pandas as pd
import requests
from netCDF4 import Dataset, num2date
from audit_satellite_regional_qc_v1 import read,require

BASE='https://www.ncei.noaa.gov/data/land-normalized-difference-vegetation-index/access/'
OFFSETS=np.arange(2,30,5)
DATES=lambda y:[f'{y}{m:02d}15' for m in range(5,9)]
def request(url,**kw):
    r=requests.get(url,timeout=(20,150),headers={'User-Agent':'284b-reproducible-VIIRS-quality-support/1.0'},**kw)
    r.raise_for_status();return r

def cells(path):
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None,'support artifact CRC')
        c=pd.read_csv(io.BytesIO(read(z,'cells.csv'))).sort_values('cell').reset_index(drop=True)
    require(len(c)==c.cell.nunique()==182 and int(c.retained.sum())==90,'target keys')
    require(c.forest_class.value_counts().to_dict()=={'middle':94,'sparse':59,'rich':29},'forest class counts')
    require(np.allclose(c.lat,73.75-2.5*c.i) and np.allclose(c.lon,-178.75+2.5*c.j),'cell geometry')
    return c

def sample_grid(c):
    rows=[]
    for r in c.itertuples():
        for k,(a,b) in enumerate((x,y) for x in OFFSETS for y in OFFSETS):
            lat=90-(180+int(r.i)*30+a+.5)/12
            lon=-180+(int(r.j)*30+b+.5)/12
            # Ideal VIIRS centers; deterministic ties map to the lower coordinate index.
            ri=int(np.floor((90-lat)*20+1e-9));ci=int(np.floor((lon+180)*20+1e-9))
            rows.append((int(r.cell),k,lat,lon,ri,ci))
    g=pd.DataFrame(rows,columns=['cell','pixel','sample_lat','sample_lon','ideal_row','ideal_col'])
    require(len(g)==182*36 and not g.duplicated(['ideal_row','ideal_col']).any(),'duplicate VIIRS positions')
    return g

def axis(ds,choices):
    names=[k for k,v in ds.variables.items() if k.lower() in choices and v.ndim==1]
    require(len(names)==1,'axis '+str(choices)+' '+str(names))
    return names[0],np.asarray(ds.variables[names[0]][:],float)
def coordinates(ds,g):
    la,lats=axis(ds,{'lat','latitude'});lo,lons=axis(ds,{'lon','longitude'})
    require(len(lats)==3600 and len(lons)==7200,'unexpected global dimensions')
    ilat=90-(np.arange(3600)+.5)/20;ilon=-180+(np.arange(7200)+.5)/20
    il=np.argsort(lats)[::-1];io=np.argsort((lons+180)%360-180)
    dy=np.max(np.abs(lats[il]-ilat));dx=np.max(np.abs(((lons[io]+180)%360-180)-ilon))
    require(dy<=.0021 and dx<=.0201,'grid center deviations '+str((float(dy),float(dx))))
    return la,lo,il[g.ideal_row.to_numpy(int)],io[g.ideal_col.to_numpy(int)],float(dy),float(dx)
def sample_var(ds,name,la,lo,rr,cc):
    names=[k for k in ds.variables if k.lower()==name.lower()]
    require(len(names)==1,'variable '+name+' '+str(list(ds.variables)))
    v=ds.variables[names[0]];v.set_auto_maskandscale(False)
    ld=ds.variables[la].dimensions[0];od=ds.variables[lo].dimensions[0]
    require(ld in v.dimensions and od in v.dimensions,'spatial dims missing')
    sel=[];remain=[]
    for d,n in zip(v.dimensions,v.shape):
        if d in (ld,od):sel.append(slice(None));remain.append(d)
        else:require(n==1,'unexpected extra dimension '+str((d,n)));sel.append(0)
    data=np.asarray(v[tuple(sel)])
    if remain==[od,ld]:data=data.T
    require(data.shape==(3600,7200),'sample array shape '+str(data.shape))
    vals=data[rr,cc];valid=np.ones(vals.shape,bool)
    attrs={k:v.getncattr(k) for k in v.ncattrs()}
    def jsonable(x):return np.asarray(x).tolist() if isinstance(x,(np.ndarray,np.generic)) else x
    for key in ('_FillValue','missing_value'):
        if key in attrs:
            for f in np.asarray(attrs[key]).ravel():
                valid&=vals!=f
                if vals.dtype.kind in 'iu':
                    valid&=(vals.astype(np.int64)&65535)!=(int(f)&65535)
    # Explicit metadata or netCDF's typed default fill.
    fill=v.get_fill_value()
    if fill is not None:
        valid&=vals!=fill
    require(vals.dtype.kind in 'iu' and vals.dtype.itemsize==2,'unexpected raw dtype '+str(vals.dtype))
    return vals,valid,{'name':names[0],'dims':list(v.dimensions),'dtype':str(vals.dtype),'attrs':{k:jsonable(val) for k,val in attrs.items()},'netcdf_fill':jsonable(fill)}
def grab_day(url,path):
    h=hashlib.sha256();n=0
    with request(url,stream=True) as r,path.open('wb') as f:
        for b in r.iter_content(2**20):
            n+=len(b);require(n<=150_000_000,'unexpected file size')
            h.update(b);f.write(b)
        hdr=r.headers.get('Content-Length')
        if hdr:require(n==int(hdr),'HTTP length mismatch')
    return n,h.hexdigest()
def process(path,g,day):
    with Dataset(path) as ds:
        la,lo,rr,cc,dy,dx=coordinates(ds,g)
        tn=[k for k in ds.variables if k.lower()=='time']
        require(len(tn)==1,'time variable')
        tv=ds.variables[tn[0]];require(tv.size==1,'daily time size')
        t=num2date(np.asarray(tv[:]).ravel()[0],tv.units,getattr(tv,'calendar','standard'))
        require(t.strftime('%Y%m%d')==day,'time mismatch '+str(t))
        raw,qvalid,qmeta=sample_var(ds,'QA',la,lo,rr,cc)
        nraw,nvalid,nmeta=sample_var(ds,'NDVI',la,lo,rr,cc)
        require(np.isclose(float(nmeta['attrs'].get('scale_factor',0)),.0001),'NDVI scale mismatch')
        qa=raw.astype(np.uint16)
        qvalid&=qa!=65535
        nvalid&=(nraw>=-9998)&(nraw<=9998)
        bit=lambda i:(qa&(1<<i))!=0
        land=qvalid&~bit(3)&~bit(6)
        clear=land&~bit(1)&~bit(2)
        strict=clear&nvalid&bit(7)&((qa&sum(1<<k for k in range(8,13)))==0)
        d=g.copy();d['date']=day;d['qa_raw']=qa;d['qa_valid']=qvalid;d['ndvi_raw']=nraw;d['numeric_ndvi']=nvalid
        d['water']=qvalid&bit(3);d['night']=qvalid&bit(6)
        d['land_day']=land;d['cloud']=land&bit(1);d['shadow']=land&bit(2);d['clear']=clear;d['strict']=strict
        for k in range(16):d['qa_bit'+str(k)]=qvalid&bit(k)
        require(len(d)==6552 and (d.strict<=d.clear).all() and (d.clear<=d.land_day).all(),'nested flags')
        meta={'date':day,'time':str(t),'lat_max_offset':dy,'lon_max_offset':dx,'qa_schema':qmeta,'ndvi_schema':nmeta,'n_planned':len(d),'n_qa':int(qvalid.sum()),'n_land_day':int(land.sum()),'n_clear':int(clear.sum()),'n_strict':int(strict.sum())}
        return d,meta
def main():
    p=argparse.ArgumentParser();p.add_argument('--year',type=int,choices=[2014,2015],required=True);p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    c=cells(a.target);g=sample_grid(c);directory=BASE+str(a.year)+'/'
    html=request(directory).text
    (a.out/'directory.html').write_text(html)
    allnames=sorted(set(re.findall(r'VIIRS-Land_v001_NPP13C1_S-NPP_\d{8}_c\d{14}\.nc',html)))
    require(allnames,'no VIIRS files in official listing')
    results=[];receipts=[]
    with tempfile.TemporaryDirectory() as tmp:
        path=pathlib.Path(tmp)/'day.nc'
        for day in DATES(a.year):
            matches=[n for n in allnames if '_'+day+'_c' in n]
            require(len(matches)==1,'fixed day missing or ambiguous '+day)
            url=directory+matches[0];n,h=grab_day(url,path)
            d,meta=process(path,g,day);meta.update(url=url,bytes=n,sha256=h,filename=matches[0])
            results.append(d);receipts.append(meta);print('DAY_RECEIPT',json.dumps(meta,default=str),flush=True);path.unlink()
    d=pd.concat(results,ignore_index=True);require(len(d)==4*6552 and not d.duplicated(['cell','pixel','date']).any(),'annual keys')
    f=a.out/'samples.csv';d.to_csv(f,index=False)
    r={'schema':'284b.viirs_support_year.v1','year':a.year,'dates':DATES(a.year),'target_sha256':hashlib.sha256(a.target.read_bytes()).hexdigest(),'samples_sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'receipts':receipts,'new_confirmatory_endpoints':0}
    (a.out/'receipt.json').write_text(json.dumps(r,indent=2,default=str)+'\n')
    print('YEAR_RECEIPT',json.dumps(r,default=str),flush=True)
if __name__=='__main__':main()
