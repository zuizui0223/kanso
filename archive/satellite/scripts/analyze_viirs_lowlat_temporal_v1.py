#!/usr/bin/env python3
"""Fixed 2016–2017 VIIRS temporal recurrence, same target and native QA."""
import argparse,hashlib,json,pathlib,re
import numpy as np
import pandas as pd
from capture_viirs_lowlat_v1 import target,grid,DATES
from analyze_viirs_native_qa_v2 import schema_lock,flags
from analyze_viirs_independent_support_v1 import contrast,models
from analyze_lowlat_quality_support_v1 import write,contrasts,means
from audit_satellite_regional_qc_v1 import require
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr

def viirs(c,th,inputs,out,old):
    g=grid(c);parts=[];source=[]
    for y in (2016,2017):
        folder=inputs/f'viirs-lowlat-{y}';r=json.loads((folder/'receipt.json').read_text());f=folder/'samples.csv'
        require(r['schema']=='284b.viirs_lowlat_temporal_raw.v1' and r['target_sha256']==th and r['dates']==DATES(y) and r['year']==y,'source receipt mismatch')
        require(hashlib.sha256(f.read_bytes()).hexdigest()==r['samples_sha256'],'sample hash')
        require([rec['date'] for rec in r['receipts']]==DATES(y),'source dates')
        for rec in r['receipts']:
            schema_lock(rec);require(re.fullmatch(r'[0-9a-f]{64}',rec['sha256']) is not None and rec['bytes']>0,'source receipt')
            source.append({'date':rec['date'],'sha256':rec['sha256'],'bytes':rec['bytes'],'url':rec['url']})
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
    res={'schema':'284b.viirs_lowlat_temporal_support.v1','target_sha256':th,'cells':len(x),'eligible_cells':int(x.clear_fraction.notna().sum()),'planned_samples':len(d),'means':means(x,metrics),'contrasts':ct,'daily':daily,'sector_contrasts':sector,'environment_models':mdl,'source_receipts':source,'recurrence_gate':bool(p.get('hi',1)<0 and a.get('estimate',1)<0 and s.get('estimate',1)<0),'new_confirmatory_endpoints':0,'scope':'fixed independent geography; 2016–2017 held-out dates, not independent geography; no drought response'}
    res['annual_descriptive']=annual_panels(c,d)
    res['temporal_transfer']=transfer(c,old,x,th)
    write(out,res,x,'TEMPORAL_VIIRS_JSON')

def annual_panels(c,d):
    out={}
    for y in (2016,2017):
        z=d[d.date.str.startswith(str(y))];require(len(z)==len(c)*144,'annual count')
        x=c.merge(z.groupby('cell')[['land','clear']].sum().add_suffix('_n'),on='cell',validate='one_to_one')
        x['clear_fraction']=(x.clear_n/x.land_n).where(x.land_n>=72)
        x['absolute_clear']=x.clear_n/144
        out[str(y)]={'eligible':int(x.clear_fraction.notna().sum()),'conditional':contrast(x,'clear_fraction'),'absolute':contrast(x,'absolute_clear'),'means':means(x,['clear_fraction','absolute_clear'])}
    return out

def transfer(c,old,x,th):
    fs=list(old.rglob('cells.csv'));require(len(fs)==1,'old VIIRS cells ambiguity')
    f=fs[0];r=json.loads((f.parent/'summary.json').read_text())
    require(r['schema']=='284b.viirs_lowlat_support.v1' and r['target_sha256']==th and r['cells']==473 and r['recurrence_gate'],'old receipt')
    oldx=c.merge(pd.read_csv(f)[['cell','clear_fraction','absolute_clear']],on='cell',validate='one_to_one')
    require(len(oldx)==473 and oldx.clear_fraction.notna().sum()==469,'old cell coverage')
    common=oldx.merge(x[['cell','clear_fraction','absolute_clear']],on='cell',suffixes=('_old','_new'),validate='one_to_one')
    common=common[common.clear_fraction_old.notna()&common.clear_fraction_new.notna()].copy()
    train=oldx[oldx.clear_fraction.notna()].copy()
    def features(t):
        return np.column_stack([t.lat,t.summer_mean,t.summer_cv,t.forest,(t.sector=='WE').astype(float),(t.sector=='EA').astype(float)])
    a=features(train);b=features(common);require(np.isfinite(a).all() and np.isfinite(b).all(),'environment missing')
    y=train.clear_fraction.to_numpy();actual=common.clear_fraction_new.to_numpy();carry=common.clear_fraction_old.to_numpy()
    m=make_pipeline(StandardScaler(),Ridge(alpha=1));m.fit(a,y);pred=m.predict(b)
    mse=float(np.mean((actual-pred)**2));base=float(np.mean((actual-y.mean())**2));carry_mse=float(np.mean((actual-carry)**2))
    common['conditional_change']=actual-carry
    allcells=oldx.merge(x[['cell','absolute_clear']],on='cell',suffixes=('_old','_new'),validate='one_to_one')
    allcells['absolute_change']=allcells.absolute_clear_new-allcells.absolute_clear_old
    return {'train_cells':len(train),'test_common_cells':len(common),'mse':mse,'old_mean_mse':base,'carry_forward_mse':carry_mse,'relative_mse_reduction_vs_old_mean':1-mse/base,'relative_mse_reduction_vs_carry_forward':1-mse/carry_mse,'old_new_spearman':float(spearmanr(carry,actual).statistic),'conditional_contrast_change':contrast(common,'conditional_change'),'absolute_contrast_change':contrast(allcells,'absolute_change'),'scope':'time transfer in same geography; no recalibration; not a spatially independent forecast'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--input',type=pathlib.Path,required=True);p.add_argument('--old',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    c,th=target(a.target);require(len(c)==473 and th=='414a99c8e93e01600fcd32785fdab972f6f762eded7f03f7e7b444168d8d654e','target changed')
    viirs(c,th,a.input,a.out,a.old)
if __name__=='__main__':main()
