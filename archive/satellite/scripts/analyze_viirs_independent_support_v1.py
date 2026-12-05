#!/usr/bin/env python3
"""Fixed cross-sensor quality support comparison, not drought-response inference."""
import argparse,hashlib,json,pathlib
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from scipy.stats import spearmanr
from capture_viirs_independent_support_v1 import cells,sample_grid,DATES
from audit_satellite_regional_qc_v1 import require,blocks

def contrast(c,y,step=5,seed=284202612044):
    x=c[c.forest_class.isin(['rich','sparse'])&c[y].notna()].copy()
    rich=(x.forest_class=='rich').to_numpy();sparse=~rich
    b=blocks(x,step); unique=sorted(set(b));idx=np.array([unique.index(t) for t in b])
    info={'rich':int(rich.sum()),'sparse':int(sparse.sum()),'blocks':len(unique),'rich_blocks':len(set(t for t,r in zip(b,rich) if r)),'sparse_blocks':len(set(t for t,r in zip(b,sparse) if r))}
    if min(info['rich'],info['sparse'])<15 or min(info['rich_blocks'],info['sparse_blocks'])<5 or info['blocks']<10:return dict(info,status='unresolved_support')
    a=x[y].to_numpy(float);point=a[rich].mean()-a[sparse].mean()
    w=np.random.default_rng(seed).exponential(size=(1000,len(unique)))[:,idx]
    dr=(w[:,rich]@a[rich])/w[:,rich].sum(axis=1)-(w[:,sparse]@a[sparse])/w[:,sparse].sum(axis=1)
    return dict(info,status='estimated',estimate=float(point),lo=float(np.quantile(dr,.025)),hi=float(np.quantile(dr,.975)),rich_mean=float(a[rich].mean()),sparse_mean=float(a[sparse].mean()))

def models(c):
    q=c[c.clear_fraction.notna()].copy(); features=['lat','summer_mean','summer_cv','forest','sector_WE','sector_EA']
    q['sector_WE']=(q.sector=='WE').astype(int);q['sector_EA']=(q.sector=='EA').astype(int)
    X=q[features].to_numpy(float);y=q.clear_fraction.to_numpy(float)
    b=blocks(q);un=sorted(set(b));idx=np.array([un.index(t) for t in b])
    if len(q)<30 or len(un)<10:return {'status':'unresolved_support'}
    require(np.isfinite(X).all(),'environment missing')
    sd=X.std(axis=0);require((sd>0).all(),'constant predictor')
    z=np.column_stack([np.ones(len(X)),(X-X.mean(axis=0))/sd]);require(np.linalg.matrix_rank(z)==z.shape[1],'rank')
    beta=np.linalg.lstsq(z,y,rcond=None)[0]
    rng=np.random.default_rng(284202612045);draws=[]
    for w in rng.exponential(size=(1000,len(un)))[:,idx]:
        draws.append(np.linalg.lstsq(z*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0])
    dr=np.asarray(draws);pred=np.full(len(y),np.nan);base=pred.copy();fold=np.full(len(y),-1)
    for k,(tr,te) in enumerate(GroupKFold(n_splits=5).split(X,y,idx)):
        require(not set(idx[tr])&set(idx[te]),'block leakage')
        m=make_pipeline(StandardScaler(),Ridge(alpha=1));m.fit(X[tr],y[tr]);pred[te]=m.predict(X[te]);base[te]=y[tr].mean();fold[te]=k
    require(np.isfinite(pred).all(),'incomplete OOF')
    mse=np.mean((y-pred)**2);bm=np.mean((y-base)**2)
    return {'status':'estimated','cells':len(q),'blocks':len(un),'slopes':{k:{'estimate':float(beta[i]),'lo':float(np.quantile(dr[:,i],.025)),'hi':float(np.quantile(dr[:,i],.975))} for i,k in enumerate(['intercept']+features)},'oof_mse':float(mse),'baseline_mse':float(bm),'relative_mse_reduction':float(1-mse/bm),'oof_r2':float(1-mse/np.mean((y-y.mean())**2)),'fold_counts':[int((fold==k).sum()) for k in range(5)]}

def main():
    p=argparse.ArgumentParser();p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--input',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    target=cells(a.target);grid=sample_grid(target);th=hashlib.sha256(a.target.read_bytes()).hexdigest()
    parts=[];receipts=[]
    for year in (2014,2015):
        folder=a.input/f'viirs-{year}'
        r=json.loads((folder/'receipt.json').read_text());f=folder/'samples.csv'
        require(r['year']==year and r['dates']==DATES(year) and r['target_sha256']==th,'year receipt mismatch')
        require(hashlib.sha256(f.read_bytes()).hexdigest()==r['samples_sha256'],'sample hash')
        d=pd.read_csv(f,dtype={'date':str})
        require(len(d)==26208 and not d.duplicated(['cell','pixel','date']).any() and sorted(d.date.unique())==DATES(year),'date sample keys')
        for day,dd in d.groupby('date'):
            gg=dd.merge(grid,on=['cell','pixel'],suffixes=('','_expected'),validate='one_to_one')
            require(len(gg)==6552,'grid key count')
            for k in ['sample_lat','sample_lon','ideal_row','ideal_col']:require(np.allclose(gg[k],gg[k+'_expected'],rtol=0,atol=1e-9),'grid differs '+k)
        parts.append(d);receipts.extend(r['receipts'])
    d=pd.concat(parts,ignore_index=True)
    require(len(d)==52416 and (d.groupby(['cell','pixel']).size()==8).all(),'full grid/date count')
    qa=d.qa_raw.to_numpy(np.uint16);ok=d.qa_valid.to_numpy(bool)
    land=ok&((qa&(8+64))==0);clear=land&((qa&6)==0)
    strict=clear&d.numeric_ndvi.to_numpy(bool)&((qa&128)!=0)&((qa&7936)==0)
    for name,arr in [('land_day',land),('clear',clear),('strict',strict)]:require(np.array_equal(d[name].to_numpy(bool),arr),'independent QA mismatch '+name)
    cols=['qa_valid','land_day','clear','strict','numeric_ndvi','water','night','cloud','shadow']
    cnt=d.groupby('cell')[cols].sum().add_suffix('_n');c=target.merge(cnt,on='cell',validate='one_to_one')
    require(len(c)==182,'target join count')
    c['clear_fraction']=np.where(c.land_day_n>=144,c.clear_n/c.land_day_n,np.nan)
    c['absolute_clear']=c.clear_n/288;c['absolute_strict']=c.strict_n/288
    c['strict_fraction']=np.where(c.land_day_n>=144,c.strict_n/c.land_day_n,np.nan)
    c['qa_fraction']=c.qa_valid_n/288;c['land_day_fraction']=c.land_day_n/288;c['numeric_fraction']=c.numeric_ndvi_n/288
    c['water_fraction']=c.water_n/288;c['night_fraction']=c.night_n/288
    c['cloud_fraction']=np.where(c.land_day_n>=144,c.cloud_n/c.land_day_n,np.nan)
    c['shadow_fraction']=np.where(c.land_day_n>=144,c.shadow_n/c.land_day_n,np.nan)
    pix=d.groupby(['cell','pixel']).clear.sum().ge(6).groupby('cell').sum()
    c['pixels_clear_ge6']=c.cell.map(pix);c['fixed_secondary_pass']=c.pixels_clear_ge6>=29
    group={}
    for name,sub in c.groupby('forest_class'):
        group[name]={'cells':len(sub),'eligible':int(sub.clear_fraction.notna().sum()),'pass_secondary':int(sub.fixed_secondary_pass.sum()),'means':{k:None if sub[k].notna().sum()==0 else float(sub[k].mean()) for k in ['clear_fraction','absolute_clear','absolute_strict','strict_fraction','qa_fraction','land_day_fraction','numeric_fraction','water_fraction','night_fraction','cloud_fraction','shadow_fraction']}}
    daily={}
    for day,dd in d.groupby('date'):
        t=dd.groupby('cell')[['land_day','clear']].sum().reset_index().merge(target[['cell','forest_class']],on='cell')
        t['cf']=np.where(t.land_day>0,t.clear/t.land_day,np.nan)
        daily[day]={k:{'cells':int(sub.cf.notna().sum()),'clear_fraction':None if not sub.cf.notna().any() else float(sub.cf.mean())} for k,sub in t.groupby('forest_class')}
    primary=contrast(c,'clear_fraction');absolute=contrast(c,'absolute_clear');sens=contrast(c,'clear_fraction',10);strictc=contrast(c,'strict_fraction')
    prior=c[c.clear_fraction.notna()]
    prior_group={str(k):{'cells':len(s),'mean_clear_fraction':float(s.clear_fraction.mean())} for k,s in prior.groupby('retained')}
    pred=models(c)
    out={'schema':'284b.viirs_independent_support.v1','target_sha256':th,'source_receipts':receipts,'planned_samples':len(d),'cells':len(c),'eligible_cells':int(c.clear_fraction.notna().sum()),'groups':group,'primary':primary,'absolute_clear_contrast':absolute,'ten_degree':sens,'strict_contrast':strictc,'daily_groups':daily,'previous_avhrr_membership_groups':prior_group,'environment_models':pred,'secondary_fixed_pass':int(c.fixed_secondary_pass.sum()),'new_confirmatory_endpoints':0,'scope':'eight daily snapshots, same AVHRR-conditioned geography, no drought outcome or cloud-causality claim'}
    out['recurrent_selection_gate']=bool(primary.get('hi',1)<0 and absolute.get('estimate',1)<0 and sens.get('estimate',1)<0)
    c.to_csv(a.out/'viirs_cells.csv',index=False);(a.out/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('VIIRS_RESULT_JSON',json.dumps({k:v for k,v in out.items() if k!='source_receipts'},allow_nan=False),flush=True)
if __name__=='__main__':main()
