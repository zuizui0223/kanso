#!/usr/bin/env python3
"""Source-native VIIRS QA: re-decode frozen raw samples, not catalog-derived flags."""
import argparse,hashlib,json,pathlib
import numpy as np
import pandas as pd
from capture_viirs_independent_support_v1 import cells,sample_grid,DATES
from analyze_viirs_independent_support_v1 import contrast,models
from audit_satellite_regional_qc_v1 import require

MASKS=[32768,32768,1024,1024,512,512,256,256,192,192,192,192,56,56,56,56,56,4,4,3,3,3,3]
VALUES=[32768,0,1024,0,512,0,256,0,0,64,128,192,0,8,16,24,40,4,0,0,1,2,3]
def schema_lock(r):
    q=r['qa_schema'];n=r['ndvi_schema'];a=q['attrs'];b=n['attrs']
    require(q['dtype']=='int16' and n['dtype']=='int16','native dtype changed')
    require(a['flag_masks']==MASKS and a['flag_values']==VALUES,'native QA mapping differs')
    for phrase in ['land-water_flag_land_and_desert','land-water_flag_land_no_desert','land-water_flag_coastal','cloud_state_confident_clear','cloud_state_probably_clear','cloud_state_probably_cloudy','cloud_state_confident_cloudy','cloud_shadow_yes','cloud_flag_cloud','thin_cirrus_emissive_yes','thin_cirrus_reflective_yes','snow-ice_flag_snow-ice']:
        require(phrase in a['flag_meanings'],'native QA meaning missing '+phrase)
    require(q['netcdf_fill']==-32767 and b['valid_range']==[-1000,10000] and b['_FillValue']==-9999 and np.isclose(b['scale_factor'],.0001),'native fill/range changed')
def flags(d):
    qa=d.qa_raw.to_numpy(np.uint16);nd=d.ndvi_raw.to_numpy(np.int16)
    ok=(qa!=65535)&(qa!=32769);cat=qa&56;state=qa&3
    land=ok&np.isin(cat,[0,8]);coast=ok&(cat==40)
    cloud=(qa&1024)!=0;shadow=(qa&4)!=0;cirrus=(qa&768)!=0;snow=(qa&32768)!=0
    clearflag=(state<=1)&~cloud&~shadow
    numeric=(nd>=-1000)&(nd<=10000)
    out=d[['cell','pixel','date']].copy()
    for k,v in dict(qa_valid=ok,land=land,coastal=coast,land_coastal=land|coast,water=ok&np.isin(cat,[16,24]),unknown_class=ok&~np.isin(cat,[0,8,16,24,40]),clear=land&clearflag,clear_coastal=(land|coast)&clearflag,strict=land&clearflag&numeric&~snow&~cirrus,numeric=numeric,cloud_state_cloudy=land&(state>=2),cloud_flag=land&cloud,shadow=land&shadow,snow=land&snow,cirrus=land&cirrus,cloud_disagreement=land&((state>=2)!=cloud)).items():out[k]=v
    require((out.strict<=out.clear).all() and (out.clear<=out.land).all(),'native mask nesting')
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--input',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    target=cells(a.target)
    # pandas treats the literal North American sector label NA as missing by default.
    # Reconstruct sector from the frozen longitude boundaries, independently of CSV parsing.
    sector=np.select([target.lon< -30,target.lon<60],['NA','WE'],default='EA')
    require(np.all(target.sector.isna()|(target.sector==sector)),'stored sector disagrees with frozen longitude rule')
    target['sector']=sector
    require(target.sector.value_counts().to_dict()=={'EA':72,'NA':56,'WE':54},'fixed sector counts')
    grid=sample_grid(target);th=hashlib.sha256(a.target.read_bytes()).hexdigest()
    parts=[];receipts=[]
    for year in (2014,2015):
        folder=a.input/f'viirs-{year}';r=json.loads((folder/'receipt.json').read_text());f=folder/'samples.csv'
        require(r['year']==year and r['dates']==DATES(year) and r['target_sha256']==th,'year receipt mismatch')
        require(hashlib.sha256(f.read_bytes()).hexdigest()==r['samples_sha256'],'sample hash')
        for rec in r['receipts']:schema_lock(rec)
        require([rec['date'] for rec in r['receipts']]==DATES(year),'receipt dates')
        d=pd.read_csv(f,dtype={'date':str})
        require(len(d)==26208 and not d.duplicated(['cell','pixel','date']).any() and sorted(d.date.unique())==DATES(year),'date sample keys')
        require(d.qa_raw.between(0,65535).all() and d.ndvi_raw.between(-32768,32767).all(),'raw integer range')
        for day,dd in d.groupby('date'):
            gg=dd.merge(grid,on=['cell','pixel'],suffixes=('','_expected'),validate='one_to_one')
            require(len(gg)==6552,'grid key count')
            for k in ['sample_lat','sample_lon','ideal_row','ideal_col']:require(np.allclose(gg[k],gg[k+'_expected'],rtol=0,atol=1e-9),'grid differs '+k)
        parts.append(flags(d));receipts.extend(r['receipts'])
    d=pd.concat(parts,ignore_index=True)
    require(len(d)==52416 and (d.groupby(['cell','pixel']).size()==8).all(),'full grid/date count')
    cnt=d.drop(columns=['pixel','date']).groupby('cell').sum().add_suffix('_n');c=target.merge(cnt,on='cell',validate='one_to_one')
    require(len(c)==182,'target join count')
    def ratio(k,den):
        return np.divide(c[k+'_n'],c[den+'_n']).where(c[den+'_n']>=144)
    c['clear_fraction']=ratio('clear','land');c['clear_coastal_fraction']=ratio('clear_coastal','land_coastal')
    c['strict_fraction']=ratio('strict','land')
    for k in ['clear','strict','qa_valid','land','coastal','water','unknown_class','numeric']:c['absolute_'+k]=c[k+'_n']/288
    for k in ['cloud_state_cloudy','cloud_flag','shadow','snow','cirrus','cloud_disagreement']:c[k+'_fraction']=ratio(k,'land')
    c['pixels_clear_ge6']=c.cell.map(d.groupby(['cell','pixel']).clear.sum().ge(6).groupby('cell').sum())
    c['fixed_secondary_pass']=c.pixels_clear_ge6>=29
    metrics=['clear_fraction','clear_coastal_fraction','strict_fraction','absolute_clear','absolute_strict','absolute_qa_valid','absolute_land','absolute_coastal','absolute_water','absolute_unknown_class','absolute_numeric','cloud_state_cloudy_fraction','cloud_flag_fraction','shadow_fraction','snow_fraction','cirrus_fraction','cloud_disagreement_fraction']
    def group_stats(sub):
        return {'cells':len(sub),'eligible':int(sub.clear_fraction.notna().sum()),'pass_secondary':int(sub.fixed_secondary_pass.sum()),'means':{k:None if not sub[k].notna().any() else float(sub[k].mean()) for k in metrics}}
    groups={k:group_stats(s) for k,s in c.groupby('forest_class')}
    sectors={k:group_stats(s) for k,s in c.groupby('sector')}
    prior={str(k):group_stats(s) for k,s in c.groupby('retained')}
    daily={}
    for day,dd in d.groupby('date'):
        t=dd.groupby('cell')[['land','clear']].sum().reset_index().merge(target[['cell','forest_class']],on='cell')
        t['cf']=np.where(t.land>0,t.clear/t.land,np.nan)
        daily[day]={k:{'cells':int(s.cf.notna().sum()),'clear_fraction':None if not s.cf.notna().any() else float(s.cf.mean())} for k,s in t.groupby('forest_class')}
    primary=contrast(c,'clear_fraction');absolute=contrast(c,'absolute_clear');sens=contrast(c,'clear_fraction',10)
    coastal=contrast(c,'clear_coastal_fraction');strict=contrast(c,'strict_fraction')
    out={'schema':'284b.viirs_native_support.v2','target_sha256':th,'source_receipts':receipts,'planned_samples':len(d),'cells':len(c),'eligible_cells':int(c.clear_fraction.notna().sum()),'groups':groups,'sectors':sectors,'primary':primary,'absolute_clear_contrast':absolute,'ten_degree':sens,'coastal_contrast':coastal,'strict_contrast':strict,'daily_groups':daily,'previous_avhrr_membership_groups':prior,'environment_models':models(c),'secondary_fixed_pass':int(c.fixed_secondary_pass.sum()),'new_confirmatory_endpoints':0,'scope':'eight daily snapshots; native file QA; same AVHRR-conditioned geography; no drought outcome or causal claim'}
    out['recurrent_selection_gate']=bool(primary.get('hi',1)<0 and absolute.get('estimate',1)<0 and sens.get('estimate',1)<0)
    c.to_csv(a.out/'viirs_native_cells.csv',index=False);d.to_csv(a.out/'native_sample_flags.csv',index=False)
    (a.out/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('VIIRS_NATIVE_RESULT_JSON',json.dumps({k:v for k,v in out.items() if k!='source_receipts'},allow_nan=False),flush=True)
if __name__=='__main__':main()
