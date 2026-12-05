#!/usr/bin/env python3
"""Independent low-latitude quality support endpoints, no vegetation response inference."""
import argparse,hashlib,json,pathlib
import numpy as np
import pandas as pd
from capture_viirs_lowlat_v1 import target,grid,SHA,DATES
from analyze_viirs_native_qa_v2 import schema_lock,flags
from analyze_viirs_independent_support_v1 import contrast,models
from audit_satellite_regional_qc_v1 import require

def write(out,summary,c,label):
    out.mkdir(parents=True,exist_ok=True)
    c.to_csv(out/'cells.csv',index=False);(out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(label,json.dumps(summary,allow_nan=False),flush=True)

def contrasts(c,metrics):
    return {k:{'5deg':contrast(c,k),'10deg':contrast(c,k,10)} for k in metrics}
def means(c,metrics):
    def group(d):
        return {'cells':len(d),'metrics':{k:{'n':int(d[k].notna().sum()),'mean':float(d[k].mean()) if d[k].notna().any() else None} for k in metrics}}
    return {'forest':{k:group(d) for k,d in c.groupby('forest_class')},'sector':{k:group(d) for k,d in c.groupby('sector')},'all':group(c)}

def viirs(c,th,inputs,out):
    g=grid(c);parts=[];source=[]
    for y in (2014,2015):
        folder=inputs/f'viirs-lowlat-{y}';r=json.loads((folder/'receipt.json').read_text());f=folder/'samples.csv'
        require(r['schema']=='284b.viirs_lowlat_raw.v1' and r['target_sha256']==th and r['dates']==DATES(y) and r['year']==y,'source receipt mismatch')
        require(hashlib.sha256(f.read_bytes()).hexdigest()==r['samples_sha256'],'sample hash')
        require([rec['date'] for rec in r['receipts']]==DATES(y),'source dates')
        for rec in r['receipts']:
            schema_lock(rec);require(rec['sha256']==SHA[rec['date']],'source SHA')
            source.append({'date':rec['date'],'sha256':rec['sha256'],'bytes':rec['bytes']})
        d=pd.read_csv(f,dtype={'date':str})
        require(len(d)==len(c)*144 and not d.duplicated(['cell','pixel','date']).any() and sorted(d.date.unique())==DATES(y),'sample keys')
        require(d.qa_raw.between(0,65535).all() and d.ndvi_raw.between(-32768,32767).all(),'raw codes')
        for day,dd in d.groupby('date'):
            joined=dd.merge(g,on=['cell','pixel'],suffixes=('','_ref'),validate='one_to_one')
            require(len(joined)==len(g),'grid key count')
            for k in ['sample_lat','sample_lon','ideal_row','ideal_col']:
                require(np.allclose(joined[k],joined[k+'_ref'],atol=1e-9,rtol=0),'grid mismatch '+k)
        parts.append(flags(d))
    d=pd.concat(parts,ignore_index=True);require(len(d)==len(c)*288 and (d.groupby(['cell','pixel']).size()==8).all(),'full sample count')
    x=c.merge(d.drop(columns=['pixel','date']).groupby('cell').sum().add_suffix('_n'),on='cell',validate='one_to_one')
    require(len(x)==len(c),'target lost')
    def ratio(a,b):return (x[a+'_n']/x[b+'_n']).where(x[b+'_n']>=144)
    x['clear_fraction']=ratio('clear','land');x['strict_fraction']=ratio('strict','land');x['clear_coastal_fraction']=ratio('clear_coastal','land_coastal')
    for k in ['clear','strict','land','qa_valid','numeric','water','coastal']:x['absolute_'+k]=x[k+'_n']/288
    x['fixed_secondary_pass']=(x.cell.map(d.groupby(['cell','pixel']).clear.sum().ge(6).groupby('cell').sum())>=29).astype(float)
    metrics=['clear_fraction','strict_fraction','clear_coastal_fraction','absolute_clear','absolute_strict','absolute_land','absolute_qa_valid','absolute_numeric','absolute_water','absolute_coastal','fixed_secondary_pass']
    ct=contrasts(x,metrics);p=ct['clear_fraction']['5deg'];a=ct['absolute_clear']['5deg'];s=ct['clear_fraction']['10deg']
    daily={}
    for day,dd in d.groupby('date'):
        q=dd.groupby('cell')[['land','clear']].sum().reset_index().merge(c[['cell','forest_class']],on='cell',validate='one_to_one')
        q['clear_fraction']=(q.clear/q.land).where(q.land>0)
        daily[day]={k:{'n':int(t.clear_fraction.notna().sum()),'mean':float(t.clear_fraction.mean()) if t.clear_fraction.notna().any() else None} for k,t in q.groupby('forest_class')}
    # Sector contrasts and conditional climate adjustment were prespecified; report every sector.
    sector={k:contrast(t,'clear_fraction') for k,t in x.groupby('sector')}
    complete=x[x.summer_mean.notna()&x.summer_cv.notna()].copy()
    mdl=models(complete)
    res={'schema':'284b.viirs_lowlat_support.v1','target_sha256':th,'cells':len(x),'eligible_cells':int(x.clear_fraction.notna().sum()),'planned_samples':len(d),'means':means(x,metrics),'contrasts':ct,'daily':daily,'sector_contrasts':sector,'environment_models':mdl,'source_receipts':source,'recurrence_gate':bool(p.get('hi',1)<0 and a.get('estimate',1)<0 and s.get('estimate',1)<0),'new_confirmatory_endpoints':0,'scope':'independent forest-defined 0–30N geography; same eight dates, no drought response'}
    write(out,res,x,'LOWLAT_VIIRS_JSON')

def avhrr(c,th,panel,out):
    r=json.loads((panel/'receipt.json').read_text());f=panel/'annual_ndvi_panel.npz'
    require(r['schema']=='284b.ndvi_lowlat_complete_panel.v1' and hashlib.sha256(f.read_bytes()).hexdigest()==r['panel_sha256'],'AVHRR panel receipt')
    i=c.i.to_numpy(int);j=c.j.to_numpy(int);x=c.copy()
    with np.load(f,allow_pickle=False) as z:
        require(np.array_equal(z['years'],np.arange(1982,2016)) and np.array_equal(z['lat'],28.75-2.5*np.arange(12)) and np.array_equal(z['lon'],-178.75+2.5*np.arange(144)),'grid/year mismatch')
        for k,name in [('sums','primary'),('sums_qc_le1','strict'),('sums_qc0','qc0')]:
            n=z[k+'_fixed_pixel_count'][i,j];require(np.all((n>=0)&(n<=36)),'pixel count range')
            x[name+'_pixel_fraction']=n/36;x[name+'_pass']=(n>=29).astype(float)
    require((x.strict_pixel_fraction<=x.primary_pixel_fraction).all() and (x.qc0_pixel_fraction<=x.strict_pixel_fraction).all(),'mask nesting')
    x['strict_given_primary']=x.strict_pass.where(x.primary_pass==1);x['pass_loss']=x.primary_pass-x.strict_pass
    metrics=['strict_pass','strict_pixel_fraction','primary_pass','primary_pixel_fraction','qc0_pass','qc0_pixel_fraction','strict_given_primary','pass_loss']
    ct=contrasts(x,metrics);p=ct['strict_pass']['5deg'];s=ct['strict_pass']['10deg']
    res={'schema':'284b.avhrr_lowlat_support.v1','target_sha256':th,'cells':len(x),'means':means(x,metrics),'contrasts':ct,'sector_contrasts':{k:contrast(t,'strict_pass') for k,t in x.groupby('sector')},'source_receipts':r['source_receipts'],'panel_sha256':r['panel_sha256'],'recurrence_gate':bool(p.get('hi',1)<0 and s.get('estimate',1)<0),'new_confirmatory_endpoints':0,'scope':'all independently forest-qualified cells; no NDVI or drought event selection'}
    write(out,res,x,'LOWLAT_AVHRR_JSON')

def main():
    p=argparse.ArgumentParser();p.add_argument('--product',choices=['viirs','avhrr'],required=True);p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--input',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();c,th=target(a.target)
    (viirs if a.product=='viirs' else avhrr)(c,th,a.input,a.out)
if __name__=='__main__':main()
