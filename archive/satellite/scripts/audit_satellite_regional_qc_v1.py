#!/usr/bin/env python3
"""Outcome-aware diagnostic of fixed satellite event tables. No new endpoint."""
import argparse, hashlib, io, itertools, json, pathlib, zipfile
import numpy as np
import pandas as pd

FEATURES=['sM','sM2','sM3','sO','sA','cM','cM2','cM3','cO','cA']+[p+t for p in ['s','c'] for t in ['prior1','during','post1','post2']]
OUTCOMES=['D','P','B','phase','D_B','P_B','D_Q','P_Q','B_Q','post1','post2']
SECTORS={'NA':lambda d:d.lon< -30,'WE':lambda d:(d.lon>=-30)&(d.lon<60),'EA':lambda d:d.lon>=60}

def require(ok,msg):
    if not ok:raise ValueError(msg)

def read(z,name):
    matches=[i for i in z.infolist() if pathlib.PurePosixPath(i.filename).name==name]
    require(len(matches)==1,'missing/duplicate '+name)
    return z.read(matches[0])

def blocks(d,step=5):
    return list(zip(np.floor(d.lat/step).astype(int),np.floor(d.lon/step).astype(int)))

def validate(d):
    require(not d.duplicated(['cell','year']).any(),'duplicate event key')
    require((d.groupby('cell').H.nunique()==2).all(),'missing history level')
    require(np.isfinite(d[FEATURES+OUTCOMES].to_numpy(float)).all(),'nonfinite data')
    for a,b in [('phase',d.P-d.D),('D_B',d.D-d.B),('P_B',d.P-d.B),('P', (d.post1+d.post2)/2)]:
        require(np.allclose(d[a],b,atol=1e-10,rtol=0),'identity '+a)
    require(np.allclose(d.D_Q-d.B_Q,d.D_B,atol=1e-10,rtol=0),'quiet reference identity')
    require(np.allclose(d.P_Q-d.B_Q,d.P_B,atol=1e-10,rtol=0),'quiet reference identity')
    require(np.allclose(d.sA,abs(d.sO),atol=1e-12,rtol=0),'asymmetry identity')

def interval(x):
    return {'lo':float(np.quantile(x,.025)),'hi':float(np.quantile(x,.975))}

def pair_model(d,ys=OUTCOMES,area=False,regional=False,multipliers=None,block_step=5):
    d=d.sort_values(['cell','year']).reset_index(drop=True)
    bs=blocks(d,block_step); unique=sorted(set(bs))
    info={'cells':int(d.cell.nunique()),'events':len(d),'blocks':len(unique)}
    if info['cells']<(15 if regional else 30) or info['blocks']<(5 if regional else 10):
        return dict(info,status='unresolved_support'),None
    w=1/(2*d.groupby(['cell','H']).cell.transform('size').to_numpy(float))
    if area:w*=np.cos(np.deg2rad(d.lat.to_numpy(float)))
    X=np.column_stack([d[FEATURES].to_numpy(float),pd.get_dummies(d.year,dtype=float,drop_first=True).to_numpy()])
    Y=d[ys].to_numpy(float)
    dx=[];dy=[];pairblocks=[]
    for idx in d.groupby('cell',sort=True).indices.values():
        for i,j in itertools.combinations(idx,2):
            require(bs[i]==bs[j],'cell spans blocks')
            a=np.sqrt(w[i]*w[j]/w[idx].sum())
            dx.append(a*(X[i]-X[j]));dy.append(a*(Y[i]-Y[j]));pairblocks.append(bs[i])
    x,y=np.asarray(dx),np.asarray(dy)
    u,s,vt=np.linalg.svd(x,full_matrices=False);keep=s>s[0]*1e-10
    t=FEATURES.index('sA');e=np.eye(x.shape[1])[t];V=vt[keep].T
    if np.linalg.norm(e-V@V.T@e)>1e-7:return dict(info,status='unresolved_target_rank',rank=int(keep.sum())),None
    beta=np.linalg.lstsq(x,y,rcond=1e-10)[0][t]
    if multipliers is None:
        return dict(info,status='estimated',rank=int(keep.sum()),parameters={k:{'estimate':float(v)} for k,v in zip(ys,beta)}),None
    r=x@V;ids=np.array([unique.index(b) for b in pairblocks])
    xx=np.stack([r[ids==i].T@r[ids==i] for i in range(len(unique))])
    xy=np.stack([r[ids==i].T@y[ids==i] for i in range(len(unique))])
    draws=[]
    for k in range(1000):
        m=np.array([multipliers[b][k] for b in unique])
        draws.append(V[t]@np.linalg.solve(np.einsum('b,bij->ij',m,xx),np.einsum('b,bij->ij',m,xy)))
    draws=np.asarray(draws)
    return dict(info,status='estimated',rank=int(keep.sum()),parameters={k:dict(estimate=float(v),**interval(draws[:,i])) for i,(k,v) in enumerate(zip(ys,beta))}),draws

def main():
    p=argparse.ArgumentParser();p.add_argument('--artifact',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    with zipfile.ZipFile(a.artifact) as z:
        require(z.testzip() is None,'CRC failure')
        old=json.loads(read(z,'summary.json')); base=pd.read_csv(io.BytesIO(read(z,'sums_events.csv'))); qc=pd.read_csv(io.BytesIO(read(z,'sums_qc_le1_events.csv')))
    require(old['new_confirmatory_endpoints']==0 and old['climate_preflight']['all']['events']==1493,'wrong source receipt')
    require((len(base),base.cell.nunique(),len(qc),qc.cell.nunique())==(543,182,266,90),'unexpected event support')
    for d in (base,qc):validate(d)
    checks={}; maxerr=0; ncheck=0
    for key,d in [('sums',base),('sums_qc_le1',qc)]:
        for label,sub in [('all_vegetation',d),('forest_rich',d[d.forest>=40]),('sparse_tree',d[d.forest<=10])]:
            tests=[(key+'_'+label,sub,False,False,5)]
            if key=='sums':
                tests.extend([(key+'_'+label+'_area',sub,True,False,5),(key+'_'+label+'_10deg',sub,False,False,10)])
                tests.extend((key+'_'+label+'_'+s,sub[m(sub)],False,True,5) for s,m in SECTORS.items())
            for n,rows,area,regional,bs in tests:
                new,_=pair_model(rows,area=area,regional=regional,block_step=bs);ref=old['panels'][n]
                require(new['status']==ref['status'],'status mismatch '+n)
                require(all(new[k]==ref[k] for k in ('cells','events','blocks')),'support mismatch '+n)
                if new['status']=='estimated':
                    err=max(abs(new['parameters'][k]['estimate']-ref['parameters'][k]['estimate']) for k in OUTCOMES)
                    require(err<1e-7,'coefficient mismatch '+n);maxerr=max(maxerr,err);ncheck+=len(OUTCOMES)
                    checks[n]={'max_abs_error':err,'n_coefficients':len(OUTCOMES)}
                else:checks[n]={'status':new['status']}
    # One draw per global block, hence disjoint regions use independent multipliers.
    rng=np.random.default_rng(284202612042)
    multiplier={b:rng.exponential(size=1000) for b in sorted(set(blocks(base))|set(blocks(qc)))}
    reg={}; regdraw={}
    for s,m in SECTORS.items():
        reg[s],regdraw[s]=pair_model(base[m(base)],regional=True,multipliers=multiplier)
    contrasts={}
    for s,t in itertools.combinations(SECTORS,2):
        if regdraw[s] is None or regdraw[t] is None:contrasts[s+'-'+t]={'status':'unresolved'};continue
        # All pairwise contrasts on all predeclared diagnostic components, not selected signs.
        contrasts[s+'-'+t]={}
        for k in ['D','P','B','phase','P_B']:
            i=OUTCOMES.index(k); dr=regdraw[s][:,i]-regdraw[t][:,i]
            contrasts[s+'-'+t][k]=dict(estimate=reg[s]['parameters'][k]['estimate']-reg[t]['parameters'][k]['estimate'],**interval(dr),bonferroni_three_pairs={'lo':float(np.quantile(dr,.025/3)),'hi':float(np.quantile(dr,1-.025/3))})
    # QC composition versus measurement: compare exact same events in common eligible cells.
    common=base.merge(qc,on=['cell','year'],suffixes=('','_qc'),validate='one_to_one')
    for k in FEATURES+['H','lat','lon','forest']:
        require(np.allclose(common[k],common[k+'_qc'],atol=1e-10,rtol=0,equal_nan=True),'common key climate mismatch '+k)
    require((common.groupby('cell').H.nunique()==2).all(),'common history support')
    for k in OUTCOMES:common[k+'_delta']=common[k+'_qc']-common[k]
    ys=OUTCOMES+[k+'_qc' for k in OUTCOMES]+[k+'_delta' for k in OUTCOMES]
    comp,cdraw=pair_model(common,ys=ys,multipliers=multiplier)
    if cdraw is not None:
        require(np.max(abs(cdraw[:,22:]-(cdraw[:,11:22]-cdraw[:,:11])))<1e-7,'paired QC draw identity')
    qc_reg={}
    for s,m in SECTORS.items():
        qc_reg[s],_=pair_model(common[m(common)],ys=ys,regional=True,multipliers=multiplier)
    receipt={'schema':'284b.satellite_regional_qc_audit.v1','artifact_sha256':hashlib.sha256(a.artifact.read_bytes()).hexdigest(),'point_audit':{'n_coefficients':ncheck,'max_abs_error':maxerr,'panels':checks},'regions':reg,'regional_contrasts':contrasts,'common_qc':comp,'common_qc_regions':qc_reg,'common_events':len(common),'common_cells':int(common.cell.nunique()),'scope':'outcome-aware diagnostic; no new confirmatory endpoints; intervals conditional on observed blocks; regional contrasts unadjusted for environment, not causal','new_confirmatory_endpoints':0}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'audit.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n');print('AUDIT_JSON',json.dumps(receipt,allow_nan=False),flush=True)
if __name__=='__main__':main()
