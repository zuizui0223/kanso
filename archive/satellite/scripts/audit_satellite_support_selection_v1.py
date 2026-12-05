#!/usr/bin/env python3
"""Fixed support-selection and matched-size sensitivity diagnostic."""
import argparse, hashlib, io, itertools, json, pathlib, tempfile, zipfile
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,brier_score_loss
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from analyze_satellite_drought_concentration_v1 import climate,unzip_member
from audit_satellite_regional_qc_v1 import FEATURES,OUTCOMES,SECTORS,validate,read,require,blocks

def point(d,cell_weights=None,regional=False,pair=False):
    d=d.sort_values(['cell','year']).reset_index(drop=True)
    n=d.cell.nunique(); b=len(set(blocks(d)))
    if n<(15 if regional else 30) or b<(5 if regional else 10):return None
    w=1/(2*d.groupby(['cell','H']).cell.transform('size').to_numpy(float))
    if cell_weights is not None:w*=d.cell.map(cell_weights).to_numpy(float)
    require(np.all(np.isfinite(w)&(w>0)),'invalid cell weights')
    X=np.column_stack([d[FEATURES].to_numpy(float),pd.get_dummies(d.year,dtype=float,drop_first=True).to_numpy()])
    Y=d[['D','P','B','phase','P_B']].to_numpy(float)
    if pair:
        xx=[];yy=[]
        for idx in d.groupby('cell',sort=True).indices.values():
            for i,j in itertools.combinations(idx,2):
                a=np.sqrt(w[i]*w[j]/w[idx].sum());xx.append(a*(X[i]-X[j]));yy.append(a*(Y[i]-Y[j]))
        X,Y=np.asarray(xx),np.asarray(yy)
    else:
        code=pd.factorize(d.cell)[0]; total=np.bincount(code,weights=w)
        for mat in (X,Y):
            means=np.stack([np.bincount(code,weights=w*mat[:,j])/total for j in range(mat.shape[1])],axis=1)
            mat-=means[code];mat*=np.sqrt(w)[:,None]
    u,s,vt=np.linalg.svd(X,full_matrices=False)
    keep=s>s[0]*1e-10;V=vt[keep].T
    t=FEATURES.index('sA');e=np.eye(X.shape[1])[t]
    if np.linalg.norm(e-V@V.T@e)>1e-7:return None
    beta=(V@((u[:,keep].T@Y)/s[keep,None]))[t]
    return dict(zip(['D','P','B','phase','P_B'],map(float,beta)))

def summarize(a):
    a=np.asarray(a,float);a=a[np.isfinite(a)]
    if not len(a):return {'n':0}
    return {'n':len(a),'median':float(np.median(a)),'lo':float(np.quantile(a,.025)),'hi':float(np.quantile(a,.975)),'fraction_positive':float((a>0).mean())}

def profile(c,features,weights=None):
    out={}
    for k in features:
        x=c[k].to_numpy(float);sel=c.retained.to_numpy(bool);valid=np.isfinite(x)
        t=x[valid];v=np.std(t) if len(t) else np.nan
        def mean(m,w=None):
            if not np.any(m):return None
            return float(np.average(x[m],weights=None if w is None else w[m]))
        a=mean(valid&sel);b=mean(valid&~sel);full=mean(valid);wmean=mean(valid&sel,weights) if weights is not None else a
        out[k]={'retained_mean':a,'excluded_mean':b,'all_mean':full,'weighted_retained_mean':wmean,'retained_excluded_smd':None if a is None or b is None or not v>0 else (a-b)/v,'retained_target_smd':None if a is None or not v>0 else (a-full)/v,'weighted_target_smd':None if wmean is None or not v>0 else (wmean-full)/v,'missing_retained':int((~valid&sel).sum()),'missing_excluded':int((~valid&~sel).sum())}
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--artifact',type=pathlib.Path,required=True);p.add_argument('--climate-artifact',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(a.artifact) as z:
        require(z.testzip() is None,'CRC failure')
        base=pd.read_csv(io.BytesIO(read(z,'sums_events.csv')));qc=pd.read_csv(io.BytesIO(read(z,'sums_qc_le1_events.csv')))
        old=json.loads(read(z,'summary.json'))
        with np.load(io.BytesIO(read(z,'annual_ndvi_panel.npz')),allow_pickle=False) as f:
            ndvi=np.mean(f['sums_ndvi'],axis=0);n1=f['sums_fixed_pixel_count'];n2=f['sums_qc_le1_fixed_pixel_count']
    require((len(base),base.cell.nunique(),len(qc),qc.cell.nunique())==(543,182,266,90),'unexpected support')
    validate(base);validate(qc)
    retained=set(qc.cell);common=base[base.cell.isin(retained)].copy()
    joined=common.merge(qc,on=['cell','year'],suffixes=('','_q'),validate='one_to_one')
    require(len(joined)==len(common)==len(qc),'nested cell keys failed')
    for k in FEATURES+['H','lat','lon','forest']:
        require(np.allclose(joined[k],joined[k+'_q'],atol=1e-10,rtol=0,equal_nan=True),'climate key mismatch '+k)
    with tempfile.TemporaryDirectory() as td:
        gpcc=unzip_member(a.climate_artifact,'gpcc.nc',pathlib.Path(td)/'gpcc.nc')
        summer,z,q,good=climate(gpcc)
    c=base.groupby('cell',as_index=False).agg(lat=('lat','first'),lon=('lon','first'),forest=('forest','first'),i=('i','first'),j=('j','first'),events=('year','size'),H_fraction=('H','mean'),A_mean=('sA','mean'))
    ii=c.i.to_numpy(int);jj=c.j.to_numpy(int)
    ref=summer[:61,ii,jj];c['summer_mean']=np.nanmean(ref,axis=0);c['summer_cv']=np.nanstd(ref,axis=0)/c.summer_mean
    c['ndvi_mean']=ndvi[ii,jj];c['primary_pixels']=n1[ii,jj];c['strict_pixels']=n2[ii,jj]
    c['retained']=c.cell.isin(retained);c['forest_missing']=c.forest.isna().astype(int)
    c['sector']=np.select([c.lon< -30,c.lon<60],['NA','WE'],default='EA')
    c['forest_class']=np.select([c.forest.isna(),c.forest>=40,c.forest<=10],['unknown','rich','sparse'],default='middle')
    c['sector_WE']=(c.sector=='WE').astype(int);c['sector_EA']=(c.sector=='EA').astype(int)
    require(np.isfinite(c[['lat','summer_mean','summer_cv','ndvi_mean']]).all().all(),'nonfinite covariate')
    predictors=['lat','summer_mean','summer_cv','forest','forest_missing','sector_WE','sector_EA']
    x=c[predictors];y=c.retained.to_numpy(int);groups=pd.factorize(pd.MultiIndex.from_tuples(blocks(c)))[0]
    prob=np.full(len(c),np.nan);baseline=prob.copy();fold=np.full(len(c),-1)
    for k,(tr,te) in enumerate(GroupKFold(n_splits=5).split(x,y,groups)):
        require(not set(groups[tr])&set(groups[te]),'block leakage')
        require(len(set(y[tr]))==2,'training class support')
        mod=make_pipeline(SimpleImputer(strategy='median',keep_empty_features=True),StandardScaler(),LogisticRegression(C=1,max_iter=2000,solver='lbfgs'))
        mod.fit(x.iloc[tr],y[tr]);prob[te]=mod.predict_proba(x.iloc[te])[:,1];baseline[te]=y[tr].mean();fold[te]=k
    require(np.isfinite(prob).all() and (fold>=0).all(),'OOF incomplete')
    clip=np.clip(prob,.05,.95);w=1/clip;mask=y.astype(bool)
    c['oof_p']=prob;c['fold']=fold;c['retention_weight']=np.where(mask,w,np.nan)
    weights=dict(zip(c.cell[mask],w[mask]))
    features=['lat','summer_mean','summer_cv','forest','forest_missing','ndvi_mean','primary_pixels','strict_pixels','events','H_fraction','A_mean','sector_WE','sector_EA']
    profiles=profile(c,features,w)
    retention={k:[{'group':str(g),'n':len(d),'retained':int(d.retained.sum()),'fraction':float(d.retained.mean())} for g,d in c.groupby(k)] for k in ('sector','forest_class')}
    estimates={};maxerr=0.;nchecks=0
    for name,sub in [('all',base)]+[(s,base[m(base)]) for s,m in SECTORS.items()]:
        small=sub[sub.cell.isin(retained)]
        estimates[name]={}
        for typ,df,ww in [('full',sub,None),('common',small,None),('reweighted',small,weights)]:
            v=point(df,ww,regional=name!='all');pair=point(df,ww,regional=name!='all',pair=True)
            require((v is None)==(pair is None),'point audit support mismatch')
            if v is not None:
                err=max(abs(v[k]-pair[k]) for k in v);require(err<1e-7,'point audit mismatch');maxerr=max(maxerr,err);nchecks+=len(v)
            estimates[name][typ]=v
        ref=old['panels']['sums_all_vegetation'+('' if name=='all' else '_'+name)]
        require(abs(estimates[name]['full']['phase']-ref['parameters']['phase']['estimate'])<1e-7,'old full phase mismatch')
    rng=np.random.default_rng(284202612043);draws=[];size={'NA':29,'WE':30,'EA':31}
    for k in range(1000):
        r={'draw':k}
        for s,m in SECTORS.items():
            sub=base[m(base)];ids=np.sort(sub.cell.unique());selected=rng.choice(ids,size=size[s],replace=False)
            v=point(sub[sub.cell.isin(selected)],regional=True)
            r[s]=np.nan if v is None else v['phase']
        for u,v in itertools.combinations(SECTORS,2):r[u+'-'+v]=r[u]-r[v]
        draws.append(r)
    d=pd.DataFrame(draws)
    random={k:summarize(d[k]) for k in d if k!='draw'}
    for k,v in random.items():
        actual=estimates[k]['common']['phase'] if k in estimates else estimates[k.split('-')[0]]['common']['phase']-estimates[k.split('-')[1]]['common']['phase']
        v['actual_common']=actual
        v['fraction_estimable']=v['n']/1000
    c.to_csv(a.out/'cells.csv',index=False);d.to_csv(a.out/'matched_size_draws.csv',index=False)
    result={'schema':'284b.satellite_support_selection.v1','source_sha256':hashlib.sha256(a.artifact.read_bytes()).hexdigest(),'n_cells':len(c),'retained_cells':int(mask.sum()),'retention':retention,'profiles':profiles,'membership':{'auc':float(roc_auc_score(y,prob)),'brier':float(brier_score_loss(y,prob)),'baseline_brier':float(brier_score_loss(y,baseline)),'retained_p_quantiles':list(map(float,np.quantile(prob[mask],[0,.1,.5,.9,1]))),'excluded_p_quantiles':list(map(float,np.quantile(prob[~mask],[0,.1,.5,.9,1]))),'n_clipped':int((clip!=prob).sum()),'ess':float(w[mask].sum()**2/(w[mask]**2).sum()),'fold_counts':[{ 'fold':int(k),'n':int((fold==k).sum()),'retained':int(y[fold==k].sum())} for k in np.unique(fold)]},'phase_and_reference_estimates':estimates,'matched_size_diagnostics':random,'point_audit':{'n_coefficients':nchecks,'max_error':maxerr},'new_confirmatory_endpoints':0,'scope':'outcome-aware support diagnostic, no causal correction or inference from random-subset ranges'}
    (a.out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('SUPPORT_JSON',json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
