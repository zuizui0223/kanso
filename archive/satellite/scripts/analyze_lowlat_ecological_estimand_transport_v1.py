#!/usr/bin/env python3
"""Fixed ecological-estimand sensitivity to already frozen nested QA gates."""
import argparse,json,pathlib,tempfile,hashlib
import numpy as np
import pandas as pd
import xarray as xr
from capture_viirs_lowlat_v1 import target
from analyze_satellite_drought_concentration_v1 import unzip_member,digest,exact_idx,FOREST_MD5
from audit_satellite_regional_qc_v1 import require,blocks

TARGET_SHA='414a99c8e93e01600fcd32785fdab972f6f762eded7f03f7e7b444168d8d654e'
SEED=284202612047
STAGES=('full','primary','strict')
LAT=28.75-2.5*np.arange(12);LON=-178.75+2.5*np.arange(144)

def cover_arrays(outer):
    with tempfile.TemporaryDirectory() as td:
        t=pathlib.Path(td);z=unzip_member(outer,'forest_cover.zip',t/'forest.zip')
        require(digest(z,'md5')==FOREST_MD5,'MOD44B MD5 mismatch')
        lats=(LAT[:,None]+np.array([1,.5,0,-.5,-1])[None,:]).ravel()
        lons=(LON[:,None]+np.array([-1,-.5,0,.5,1])[None,:]).ravel()
        arr=[]
        for y,date in [(2000,'20000305'),(2015,'20150306')]:
            name='MODIS-TERRA_C6.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0.5degree__UHAM-ICDC__'+date+'__fv0.01.nc'
            f=unzip_member(z,name,t/f'{y}.nc')
            with xr.open_dataset(f,decode_times=True) as ds:
                a=ds['forestcoverfraction'];require(a.attrs.get('units')=='percent','cover units mismatch')
                la=next(k for k in a.dims if k.lower() in ('lat','latitude'));lo=next(k for k in a.dims if k.lower() in ('lon','longitude'))
                for d in list(a.dims):
                    if d not in (la,lo):
                        require(a.sizes[d]==1,'forest annual dimension')
                        if d.lower() in ('time','year','years') and d in a.coords:
                            try: yy=int(a[d].dt.year.item())
                            except (AttributeError,TypeError): yy=int(a[d].item())
                            require(yy==y,'forest annual date mismatch')
                        a=a.isel({d:0},drop=True)
                a=a.transpose(la,lo).isel({la:exact_idx(np.asarray(a[la]),lats),lo:exact_idx((np.asarray(a[lo])+180)%360-180,lons)})
                arr.append(np.asarray(a,float).reshape(12,5,144,5).transpose(0,2,1,3))
        v0,v1=arr
        ok0=np.isfinite(v0)&(v0>=0)&(v0<=100);ok1=np.isfinite(v1)&(v1>=0)&(v1<=100)
        common=ok0&ok1;w=np.cos(np.deg2rad(lats.reshape(12,5)))[:,None,:,None]
        def avg(v,m):
            n=m.sum(axis=(-2,-1));den=(m*w).sum(axis=(-2,-1))
            return np.divide((np.where(m,v,0)*w).sum(axis=(-2,-1)),den,out=np.full((12,144),np.nan),where=n>=20)
        base=avg(v0,ok0);old_common=avg(v0,common);new_common=avg(v1,common)
        return base,old_common,new_common,common.sum(axis=(-2,-1))

def interval(z):
    return {'estimate':float(z[0]),'lo':float(np.quantile(z[1:],.025)),'hi':float(np.quantile(z[1:],.975))}

def stage_summary(d,mask,outcome,x):
    z=d[mask]
    return {'cells':len(z),'forest_classes':{str(k):int(v) for k,v in z.forest_class.value_counts().items()},'rain_log_min':float(x[mask].min()) if len(z) else None,'rain_log_max':float(x[mask].max()) if len(z) else None,'outcome_sd':float(z[outcome].std(ddof=0)) if len(z) else None}

def evaluate(c,outcome,step=5,area=False):
    d=c[c[outcome].notna()].copy().reset_index(drop=True)
    require(len(d)>=30 and np.isfinite(d[['summer_mean','summer_cv','lat']]).all().all(),'reference covariate support')
    # Fixed scaling on the reference-complete full frame, never separately by stage.
    raw=np.log1p(d.summer_mean.to_numpy()); require(np.std(raw)>0,'rain constant')
    def std(a):
        a=np.asarray(a,float);s=a.std()
        require(s>0,'constant continuous covariate')
        return (a-a.mean())/s
    x=std(raw);y=d[outcome].to_numpy(float)
    X={'mean':np.ones((len(d),1)), 'marginal':np.column_stack([np.ones(len(d)),x]),
       'adjusted':np.column_stack([np.ones(len(d)),x,std(d.lat),std(d.summer_cv),(d.sector=='WE').astype(float),(d.sector=='EA').astype(float)])}
    masks={'full':np.ones(len(d),bool),'primary':d.primary_pass.to_numpy()==1,'strict':d.strict_pass.to_numpy()==1}
    b=blocks(d,step);u=sorted(set(b));idx=np.array([u.index(k) for k in b]);w=np.vstack([np.ones(len(d)),np.random.default_rng(SEED).exponential(size=(1000,len(u)))[:,idx]])
    if area:w*=np.cos(np.deg2rad(d.lat.to_numpy()))[None,:]
    result={'full_reference_cells':len(d),'rain_log_sd_full':float(raw.std()),'step':step,'area_weights':area,'stages':{},'models':{},'max_shift_identity_error':0.,'max_telescope_error':0.}
    for s,m in masks.items():
        info=stage_summary(d,m,outcome,raw);info['blocks']=len(set(k for k,v in zip(b,m) if v));result['stages'][s]=info
    for name,z in X.items():
        fit={};model={'stage_estimates':{},'contrasts':{}}
        for stage,m in masks.items():
            support=result['stages'][stage];a=z[m];v=y[m];ww=w[:,m]
            if support['cells']<30 or support['blocks']<10 or np.linalg.matrix_rank(a)<a.shape[1]:
                model['stage_estimates'][stage]={'status':'unresolved_support_or_rank'};continue
            G=np.einsum('ri,ij,ik->rjk',ww,a,a);h=np.einsum('ri,ij,i->rj',ww,a,v)
            beta=np.linalg.solve(G,h[...,None])[...,0]
            # Independent point least-squares, check normal-equation computation.
            point=np.linalg.lstsq(a*np.sqrt(ww[0])[:,None],v*np.sqrt(ww[0]),rcond=None)[0]
            require(np.max(abs(point-beta[0]))<1e-8,'point WLS audit')
            fit[stage]=(beta,G,a,v,ww)
            model['stage_estimates'][stage]={'status':'estimated','estimate':interval(beta[:,0 if name=='mean' else 1]),'condition_number':float(np.linalg.cond(G[0]))}
        for pa,ch in [('full','primary'),('primary','strict'),('full','strict')]:
            key=ch+'_minus_'+pa
            if pa not in fit or ch not in fit:
                model['contrasts'][key]={'status':'unresolved'};continue
            bp=fit[pa][0];bc,G,a,v,ww=fit[ch]
            residual=v[None,:]-bp@a.T
            rhs=np.einsum('ri,ij,ri->rj',ww,a,residual)
            derived=np.linalg.solve(G,rhs[...,None])[...,0]
            delta=bc-bp;err=float(np.max(abs(derived-delta)))
            require(err<1e-7,'parent residual identity')
            result['max_shift_identity_error']=max(err,result['max_shift_identity_error'])
            model['contrasts'][key]={'status':'estimated',**interval(delta[:,0 if name=='mean' else 1])}
        if all(k in fit for k in STAGES):
            a,p,s=(fit[k][0] for k in STAGES);err=float(np.max(abs((p-a)+(s-p)-(s-a))))
            require(err<1e-10,'telescoping identity')
            result['max_telescope_error']=max(err,result['max_telescope_error'])
        result['models'][name]=model
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--avhrr',type=pathlib.Path,required=True);p.add_argument('--forest',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    c,th=target(a.target);require(th==TARGET_SHA and len(c)==473,'frozen target changed')
    f=list(a.avhrr.rglob('cells.csv'));require(len(f)==1,'AVHRR file ambiguity');f=f[0]
    r=json.loads((f.parent/'summary.json').read_text());require(r['target_sha256']==th and r['schema']=='284b.avhrr_lowlat_support.v1','AVHRR source mismatch')
    c=c.merge(pd.read_csv(f)[['cell','primary_pass','strict_pass']],on='cell',validate='one_to_one')
    require(len(c)==473 and int(c.primary_pass.sum())==256 and int(c.strict_pass.sum())==35 and (c.strict_pass<=c.primary_pass).all(),'frozen stage counts')
    baseline,old,new,n=cover_arrays(a.forest);i=c.i.to_numpy(int);j=c.j.to_numpy(int)
    c['cover2000']=baseline[i,j];c['common_cover2000']=old[i,j];c['common_cover2015']=new[i,j];c['common_subcells']=n[i,j];c['change']=c.common_cover2015-c.common_cover2000
    err=float(np.max(abs(c.cover2000-c.forest)));require(err<1e-8,'baseline target cover mismatch')
    results={k:{'main':evaluate(c,k),'10deg':evaluate(c,k,10),'area':evaluate(c,k,5,True)} for k in ['cover2000','change']}
    out={'schema':'284b.lowlat_ecological_estimand_transport.v1','target_sha256':th,'target_cells':len(c),'baseline_max_error':err,'reference_complete':{k:{'full':int(c[k].notna().sum()),'primary':int((c[k].notna()&(c.primary_pass==1)).sum()),'strict':int((c[k].notna()&(c.strict_pass==1)).sum())} for k in results},'results':results,'new_confirmatory_endpoints':0,'scope':'reference optical forest-cover proxy; fixed nested mask benchmark, no causal or biological-truth interpretation'}
    a.out.mkdir(parents=True,exist_ok=True);c.to_csv(a.out/'cells.csv',index=False);(a.out/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('ECO_ESTIMAND_JSON',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
