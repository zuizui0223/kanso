#!/usr/bin/env python3
"""Frozen nonlinear climate-support and reference-residual projection diagnostic."""
import argparse,json,pathlib
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from audit_satellite_regional_qc_v1 import require,blocks

SEED=284202612048
TARGET="414a99c8e93e01600fcd32785fdab972f6f762eded7f03f7e7b444168d8d654e"
STAGES=('full','primary','strict')
PAIRS=(('full','primary'),('primary','strict'),('full','strict'))
OUTCOMES=('cover2000','change')

def interval(v):
    return dict(estimate=float(v[0]),lo=float(np.quantile(v[1:],.025)),hi=float(np.quantile(v[1:],.975)))

def basis(x,kind,knots):
    if kind=='cubic':return np.column_stack([np.ones(len(x)),x,x*x,x*x*x])
    return np.column_stack([np.ones(len(x)),x,*[np.maximum(x-k,0) for k in knots]])

def slopes(x,y,w,m):
    x=x[m];y=y[:,m];a=w[:,m];den=a.sum(axis=1)
    xx=(a@x)/den;yy=(a*y).sum(axis=1)/den
    dx=x[None,:]-xx[:,None];dy=y-yy[:,None]
    var=(a*dx*dx).sum(axis=1)
    require((var>0).all(),'zero climate variance')
    return np.column_stack([yy,(a*dx*dy).sum(axis=1)/var])

def make_design(d,step,area):
    raw=np.log1p(d.summer_mean.to_numpy(float));x=(raw-raw.mean())/raw.std()
    kn=np.quantile(x,[.2,.4,.6,.8]);require(len(np.unique(kn))==4,'duplicate frozen knots')
    b=blocks(d,step);u=sorted(set(b));i=np.array([u.index(t) for t in b])
    w=np.vstack([np.ones(len(d)),np.random.default_rng(SEED).exponential(size=(1000,len(u)))[:,i]])
    if area:w*=np.cos(np.deg2rad(d.lat.to_numpy(float)))[None,:]
    masks={'full':np.ones(len(d),bool),'primary':d.primary_pass.to_numpy()==1,'strict':d.strict_pass.to_numpy()==1}
    lo=x[masks['strict']].min();hi=x[masks['strict']].max()
    inside=(x>=lo)&(x<=hi)
    masks.update(range_full=inside,range_primary=inside&masks['primary'])
    status={}
    for k,m in masks.items():
        nb=len(set(t for t,v in zip(b,m) if v))
        status[k]={'cells':int(m.sum()),'blocks':nb,'raw_log_min':float(raw[m].min()) if m.any() else None,'raw_log_max':float(raw[m].max()) if m.any() else None,'valid':bool(m.sum()>=30 and nb>=10 and np.std(x[m])>0)}
    return x,kn,w,masks,status,b

def project(v,x,w,masks,status):
    return {k:slopes(x,v,w,m) for k,m in masks.items() if status[k]['valid']}

def pack(a):
    return {k:{'mean':interval(v[:,0]),'gradient':interval(v[:,1])} for k,v in a.items()}

def split(actual,pred,resid):
    out={};maxerr=0.
    for p,s in PAIRS:
        if p not in actual or s not in actual:
            out[s+'_minus_'+p]={'status':'unresolved_support'};continue
        a=actual[s]-actual[p];m=pred[s]-pred[p];r=resid[s]-resid[p]
        err=float(np.max(abs(a-m-r)));require(err<1e-8,'curve projection identity')
        maxerr=max(maxerr,err)
        out[s+'_minus_'+p]={k:{'actual':interval(a[:,i]),'curve':interval(m[:,i]),'residual':interval(r[:,i])} for i,k in enumerate(['mean','gradient'])}
    return out,maxerr

def run(d,step,area):
    x,kn,w,masks,status,b=make_design(d,step,area)
    out={'step':step,'area':area,'stages':status,'curve_knots_std_lograin':kn.tolist(),'outcomes':{},'max_identity_error':0.}
    for yname in OUTCOMES:
        y=d[yname].to_numpy(float);v=np.broadcast_to(y,w.shape)
        actual=project(v,x,w,masks,status);r={'actual_stage_estimates':pack(actual),'curves':{}}
        for kind in ('cubic','spline'):
            a=basis(x,kind,kn)
            require(np.linalg.matrix_rank(a)==a.shape[1],'reference design rank')
            G=np.einsum('ri,ij,ik->rjk',w,a,a);h=np.einsum('ri,ij,i->rj',w,a,y)
            coef=np.linalg.solve(G,h[...,None])[...,0]
            check=np.linalg.lstsq(a*np.sqrt(w[0])[:,None],y*np.sqrt(w[0]),rcond=None)[0]
            require(np.max(abs(check-coef[0]))<1e-7,'point curve fit check')
            m=coef@a.T;res=v-m
            fitted=project(m,x,w,masks,status);residual=project(res,x,w,masks,status)
            splits,err=split(actual,fitted,residual);out['max_identity_error']=max(out['max_identity_error'],err)
            r['curves'][kind]={'stage_curve_estimates':pack(fitted),'stage_residual_estimates':pack(residual),'contrasts':splits,'point_coefficients':coef[0].tolist()}
        rr={}
        if all(k in actual for k in ['full','range_full','strict']):
            a=actual['range_full']-actual['full'];b=actual['strict']-actual['range_full'];c=actual['strict']-actual['full']
            err=float(np.max(abs(a+b-c)));require(err<1e-8,'range identity')
            out['max_identity_error']=max(out['max_identity_error'],err)
            rr={k:{'range_restriction':interval(a[:,i]),'remaining':interval(b[:,i]),'total':interval(c[:,i])} for i,k in enumerate(['mean','gradient'])}
            if 'range_primary' in actual:
                rr['range_primary_minus_range_full']={k:interval((actual['range_primary']-actual['range_full'])[:,i]) for i,k in enumerate(['mean','gradient'])}
                rr['strict_minus_range_primary']={k:interval((actual['strict']-actual['range_primary'])[:,i]) for i,k in enumerate(['mean','gradient'])}
        r['range_diagnostic']=rr or {'status':'unresolved_support'}
        out['outcomes'][yname]=r
    return out

def oof(d):
    x,kn,w,masks,status,b=make_design(d,5,False)
    w=w[:1];u=sorted(set(b));g=np.array([u.index(t) for t in b])
    fold=np.full(len(d),-1);preds={};result={}
    splits=list(GroupKFold(n_splits=5).split(x,groups=g))
    for i,(tr,te) in enumerate(splits):
        require(not set(g[tr])&set(g[te]),'spatial fold leakage');fold[te]=i
    require((fold>=0).all(),'missing fold')
    for yname in OUTCOMES:
        y=d[yname].to_numpy(float);v=y[None,:];actual=project(v,x,w,masks,status)
        pred={k:np.full(len(d),np.nan) for k in ['mean','linear','cubic','spline']}
        for tr,te in splits:
            pred['mean'][te]=y[tr].mean()
            for k in ['linear','cubic','spline']:
                a=np.column_stack([np.ones(len(x)),x]) if k=='linear' else basis(x,k,kn)
                require(np.linalg.matrix_rank(a[tr])==a.shape[1],'OOF rank')
                pred[k][te]=a[te]@np.linalg.lstsq(a[tr],y[tr],rcond=None)[0]
        require(all(np.isfinite(p).all() for p in pred.values()),'missing OOF prediction')
        mse={k:float(np.mean((y-p)**2)) for k,p in pred.items()}
        curves={}
        for kind in ('cubic','spline'):
            m=pred[kind][None,:];p=project(m,x,w,masks,status);r=project(v-m,x,w,masks,status)
            cs={}
            for parent,child in PAIRS:
                if parent not in actual or child not in actual:continue
                da=actual[child]-actual[parent];dp=p[child]-p[parent];dr=r[child]-r[parent]
                require(np.max(abs(da-dp-dr))<1e-8,'OOF identity')
                cs[child+'_minus_'+parent]={k:dict(actual=float(da[0,i]),curve=float(dp[0,i]),residual=float(dr[0,i])) for i,k in enumerate(['mean','gradient'])}
            curves[kind]={'contrasts':cs,'mse_reduction_vs_mean':1-mse[kind]/mse['mean'],'mse_reduction_vs_linear':1-mse[kind]/mse['linear']}
        result[yname]={'mse':mse,'curves':curves}
        for k,p in pred.items():preds[yname+'_'+k+'_oof']=p
    return result,dict(fold=fold,**preds)

def main():
    p=argparse.ArgumentParser();p.add_argument('--benchmark',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    f=list(a.benchmark.rglob('cells.csv'));require(len(f)==1,'benchmark cell file ambiguity');f=f[0]
    r=json.loads((f.parent/'summary.json').read_text())
    require(r['schema']=='284b.lowlat_ecological_estimand_transport.v1' and r['target_sha256']==TARGET and r['baseline_max_error']==0,'benchmark receipt mismatch')
    d=pd.read_csv(f).sort_values('cell').reset_index(drop=True)
    require(len(d)==473 and d.cell.is_unique and int(d.primary_pass.sum())==256 and int(d.strict_pass.sum())==35 and (d.strict_pass<=d.primary_pass).all(),'frozen mask mismatch')
    require(np.isfinite(d[['summer_mean','lat','cover2000','change']]).all().all(),'reference missing')
    runs={'main':run(d,5,False),'10deg':run(d,10,False),'area':run(d,5,True)}
    cv,pred=oof(d)
    for y in OUTCOMES:
        for stage in STAGES:
            orig=r['results'][y]['main']['models']['marginal']['stage_estimates'][stage]['estimate']['estimate']
            got=runs['main']['outcomes'][y]['actual_stage_estimates'][stage]['gradient']['estimate']
            require(abs(orig-got)<1e-9,'prior coefficient reproduction')
    z={'schema':'284b.lowlat_climate_support_decomposition.v1','target_sha256':TARGET,'cells':len(d),'runs':runs,'oof':cv,'new_confirmatory_endpoints':0,'scope':'fixed reference curve and residual projection; model-dependent descriptive allocation, not causal'}
    a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(dict(cell=d.cell,**pred)).to_csv(a.out/'oof_predictions.csv',index=False)
    (a.out/'summary.json').write_text(json.dumps(z,indent=2,allow_nan=False)+'\n')
    print('CLIMATE_SUPPORT_JSON',json.dumps(z,allow_nan=False),flush=True)
if __name__=='__main__':main()
