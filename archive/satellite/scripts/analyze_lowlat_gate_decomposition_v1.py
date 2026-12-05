#!/usr/bin/env python3
"""Paired spatial decomposition of already opened nested AVHRR gates."""
import argparse,json,pathlib
import numpy as np
import pandas as pd
from capture_viirs_lowlat_v1 import target
from audit_satellite_regional_qc_v1 import require,blocks

SHA="414a99c8e93e01600fcd32785fdab972f6f762eded7f03f7e7b444168d8d654e"
SEED=284202612046

def paired(x,step):
    b=blocks(x,step);u=sorted(set(b));idx=np.array([u.index(k) for k in b])
    w=np.vstack([np.ones(len(x)),np.random.default_rng(SEED).exponential(size=(1000,len(u)))[:,idx]])
    p0=x.primary_pass.to_numpy(float);s0=x.strict_pass.to_numpy(float)
    g=x.forest_class.to_numpy()
    groups={}
    for name in ('rich','middle','sparse'):
        m=g==name;den=w[:,m].sum(axis=1)
        p=(w[:,m]@p0[m])/den;s=(w[:,m]@s0[m])/den
        require((p>0).all(),'conditional denominator zero')
        groups[name]=(p,s/p,s)
    pr,qr,sr=groups['rich'];ps,qs,ss=groups['sparse']
    A=(pr-ps)*(qr+qs)/2
    Q=(qr-qs)*(pr+ps)/2
    diff=sr-ss
    residual=float(np.max(np.abs(A+Q-diff)))
    require(residual<1e-12,'product identity')
    def interval(z):return dict(estimate=float(z[0]),lo=float(np.quantile(z[1:],.025)),hi=float(np.quantile(z[1:],.975)))
    shares={}
    for label,a in [('target',np.ones(len(x))),('primary',p0),('strict',s0)]:
        den=w@a;require((den>0).all(),'empty stage')
        shares[label]={name:interval((w@(a*(g==name)))/den) for name in ('rich','middle','sparse')}
    return dict(blocks=len(u),components={'availability':interval(A),'conditional_qualification':interval(Q),'net':interval(diff)},class_rates={k:dict(primary=interval(p),conditional=interval(q),strict=interval(s)) for k,(p,q,s) in groups.items()},shares=shares,max_identity_error=residual)

def main():
    p=argparse.ArgumentParser();p.add_argument('--target',type=pathlib.Path,required=True);p.add_argument('--avhrr',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    c,th=target(a.target);require(th==SHA and len(c)==473,'target changed')
    files=list(a.avhrr.rglob('cells.csv'));require(len(files)==1,'AVHRR cells file ambiguity')
    f=files[0];r=json.loads((f.parent/'summary.json').read_text());require(r['target_sha256']==th and r['schema']=='284b.avhrr_lowlat_support.v1' and not r['recurrence_gate'],'prior receipt')
    x=c.merge(pd.read_csv(f)[['cell','primary_pass','strict_pass']],on='cell',validate='one_to_one')
    require(len(x)==len(c) and np.isin(x.primary_pass,[0,1]).all() and np.isin(x.strict_pass,[0,1]).all() and (x.strict_pass<=x.primary_pass).all(),'nested mask')
    counts={k:{'target':len(t),'primary':int(t.primary_pass.sum()),'strict':int(t.strict_pass.sum())} for k,t in x.groupby('forest_class')}
    require(counts=={'rich':{'target':66,'primary':55,'strict':3},'middle':{'target':128,'primary':110,'strict':9},'sparse':{'target':279,'primary':91,'strict':23}},'frozen group counts mismatch')
    z={'schema':'284b.lowlat_gate_decomposition.v1','target_sha256':th,'counts':counts,'5deg':paired(x,5),'10deg':paired(x,10),'new_confirmatory_endpoints':0,'scope':'exact symmetric descriptive decomposition of frozen observed nested masks; not causal or independent evidence'}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'summary.json').write_text(json.dumps(z,indent=2,allow_nan=False)+'\n')
    print('GATE_DECOMP_JSON',json.dumps(z,allow_nan=False),flush=True)
if __name__=='__main__':main()
