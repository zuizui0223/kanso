#!/usr/bin/env python3
"""Fixed satellite drought extension: independent outcome, not a new sealed endpoint."""
import argparse, hashlib, json, pathlib, tempfile, zipfile, warnings
import numpy as np
import pandas as pd
import xarray as xr

LAT=73.75-2.5*np.arange(18); LON=-178.75+2.5*np.arange(144)
YEARS=np.arange(1940,2016)
GPCC_SHA='91135839db294eeee252dd79cd9fcd14cb8d6601d40818b35381881bbae665ff'
FOREST_MD5='6559d55e424d3486d967143bc6e2e52c'
OUTCOMES=['D','P','B','phase','D_B','P_B','D_Q','P_Q','B_Q','post1','post2']

def require(ok,msg):
    if not ok: raise ValueError(msg)

def digest(p,alg='sha256'):
    return hashlib.new(alg,p.read_bytes()).hexdigest()

def unzip_member(path,name,out):
    with zipfile.ZipFile(path) as z:
        m=[i for i in z.infolist() if pathlib.PurePosixPath(i.filename).name==name]
        require(len(m)==1,'missing/duplicate '+name)
        out.write_bytes(z.read(m[0]))
    return out

def axes(ds):
    def get(names):
        v=[k for k in ds.coords if k.lower() in names and ds[k].ndim==1]
        require(len(v)==1,'unrecognized axis '+str(names)+' '+str(list(ds.coords)))
        return v[0]
    return get({'time','year','years'}),get({'latitude','lat'}),get({'longitude','lon'})

def exact_idx(src,dst):
    idx=np.array([np.argmin(abs(src-v)) for v in dst])
    require(np.allclose(src[idx],dst,atol=1e-5,rtol=0),'grid alignment failed')
    require(len(set(idx))==len(idx),'duplicate grid coordinates')
    return idx

def ordered(da,t,la,lo,lat,lon):
    rawlon=(np.asarray(da[lo])+180)%360-180
    return da.transpose(t,la,lo).isel({la:exact_idx(np.asarray(da[la]),lat),lo:exact_idx(rawlon,lon)})

def climate(path):
    require(digest(path)==GPCC_SHA,'GPCC SHA256 mismatch')
    with xr.open_dataset(path,decode_times=True) as ds:
        t,la,lo=axes(ds); da=ordered(ds['precip'],t,la,lo,LAT,LON)
        yy=np.asarray(da[t].dt.year); mm=np.asarray(da[t].dt.month)
        v=np.asarray(da,float); v=np.where(v>=0,v,np.nan)
    lookup={(int(y),int(m)):i for i,(y,m) in enumerate(zip(yy,mm))}
    require(len(lookup)==len(yy),'duplicate monthly time')
    def season(y,months):
        key=[(y+delta,m) for delta,m in months]
        if not all(k in lookup for k in key):return np.full(v.shape[1:],np.nan)
        return v[[lookup[k] for k in key]].sum(axis=0)
    summer=np.stack([season(y,[(0,m) for m in range(5,9)]) for y in YEARS])
    other=np.stack([season(y,[(-1,m) for m in range(9,13)]+[(0,m) for m in range(1,5)]) for y in YEARS])
    sums=np.stack([summer,other])
    # Standardization uses population SD of the fixed reference climatology.
    base=sums[:,:61]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        mean=np.nanmean(base,axis=1); sd=np.nanstd(base,axis=1); q=np.nanquantile(base[0],.1,axis=0)
    good=(np.isfinite(base).sum(axis=1)>=55).all(axis=0)&(sd>0).all(axis=0)
    z=np.divide(sums-mean[:,None],sd[:,None],out=np.full_like(sums,np.nan),where=sd[:,None]>0)
    return sums[0],z,q,good

def forests(outer,tmp):
    zpath=unzip_member(outer,'forest_cover.zip',tmp/'forest.zip')
    require(digest(zpath,'md5')==FOREST_MD5,'forest MD5 mismatch')
    import re
    lats=(LAT[:,None]+np.array([1,.5,0,-.5,-1])[None,:]).ravel()
    lons=(LON[:,None]+np.array([-1,-.5,0,.5,1])[None,:]).ravel()
    with zipfile.ZipFile(zpath) as z:
        names={}
        for member in z.infolist():
            name=pathlib.PurePosixPath(member.filename).name
            if not name.endswith('.nc') or name.startswith('._'):continue
            match=re.fullmatch(r'MODIS-TERRA_C6\.1__MOD44B__ForestCoverFraction__LPDAAC__GLOBAL__0\.5degree__UHAM-ICDC__(20\d{2})03(?:05|06)__fv0\.01\.nc',name)
            require(match is not None,'unrecognized forest annual file '+name)
            year=int(match.group(1));require(year not in names,'duplicate forest year');names[year]=member
        require(sorted(names)==list(range(2000,2022)),'forest annual archive coverage')
        annual=[]; schemas=[]
        for year,member in sorted(names.items()):
            path=tmp/'forest.nc';path.write_bytes(z.read(member))
            with xr.open_dataset(path,decode_times=True) as ds:
                def axis(options):
                    m=[k for k in ds.coords if k.lower() in options and ds[k].ndim==1]
                    require(len(m)==1,'forest axis '+str(options)+' '+str(list(ds.coords)))
                    return m[0]
                la=axis({'latitude','lat'});lo=axis({'longitude','lon'})
                candidates=[k for k,a in ds.data_vars.items() if k=='forestcoverfraction' and la in a.dims and lo in a.dims and all(a.sizes[d]==1 for d in a.dims if d not in (la,lo))]
                require(len(candidates)==1,'ambiguous annual forest variable '+str(candidates))
                a=ds[candidates[0]]
                units=str(a.attrs.get('units','')).strip().lower()
                if units in {'%','percent','percentage','0-100','0 - 100'}:factor=1.
                elif units in {'1','fraction','unitless','dimensionless','0-1','0 - 1'}:factor=100.
                else:raise ValueError('unrecognized forest units '+repr(units)+' '+str(a.attrs))
                for d in list(a.dims):
                    if d in (la,lo):continue
                    if d.lower() in ('time','year','years') and d in a.coords:
                        try:yy=int(a[d].dt.year.item())
                        except (AttributeError,TypeError):yy=int(a[d].item())
                        require(yy==year,'annual forest filename/time mismatch')
                    a=a.isel({d:0},drop=True)
                a=a.transpose(la,lo)
                a=a.isel({la:exact_idx(np.asarray(a[la]),lats),lo:exact_idx((np.asarray(a[lo])+180)%360-180,lons)})
                annual.append(np.asarray(a,float)*factor)
                schemas.append({'year':year,'variable':candidates[0],'units':units,'shape':list(a.shape)})
        v=np.stack(annual)
    print('FOREST_SCHEMA',json.dumps(schemas),flush=True)
    v=np.where((v>=0)&(v<=100),v,np.nan).reshape(22,18,5,144,5).transpose(0,1,3,2,4)
    w=np.cos(np.deg2rad(lats.reshape(18,5)))[None,:,None,:,None]
    def mean(mask):
        den=(mask*w).sum(axis=(-2,-1)); num=np.where(mask,v,0)*w
        return np.divide(num.sum(axis=(-2,-1)),den,out=np.full(v.shape[:3],np.nan),where=(mask.sum(axis=(-2,-1))>=20))
    baseline=mean(np.isfinite(v))[0]
    common=np.isfinite(v[:16]).all(axis=0)
    stablevals=mean(np.broadcast_to(common,v.shape))[:16]
    stable=(stablevals[0]>=40)&((stablevals.max(axis=0)-stablevals.min(axis=0))<=10)
    return baseline,stable

def events(summer,z,q,good,forest,stable):
    rows=[]; quiet={}
    for i,j in np.argwhere(good):
        s=summer[:,i,j]; zz=z[:,:,i,j]
        ext=s<=q[i,j]
        finite=np.isfinite(s)
        # Entire four-year quiet-reference window must lie inside observed NDVI period.
        quiet_y=[t for t in range(1985,2016) if finite[t-1943:t-1939].all() and not ext[t-1943:t-1939].any()]
        if len(quiet_y)<10: continue
        ev=[]
        for t in range(1985,2014):
            k=t-1940; win=np.arange(k-3,k+3)
            if not np.isfinite(zz[:,win]).all():continue
            if not ext[k] or ext[[k-1,k+1,k+2]].any():continue
            h=int(ext[k-3:k-1].any())
            r={'cell':int(i*144+j),'i':int(i),'j':int(j),'lat':float(LAT[i]),'lon':float(LON[j]),'year':t,'H':h,'forest':float(forest[i,j]),'stable':bool(stable[i,j])}
            for k0,prefix in enumerate(('s','c')):
                d3,d2=-zz[k0,k-3:k-1]; m=(d3+d2)/2; o=(d2-d3)/2
                r.update({prefix+'M':m,prefix+'M2':m*m,prefix+'M3':m*m*m,prefix+'O':o,prefix+'A':abs(o)})
                for off,tag in [(-1,'prior1'),(0,'during'),(1,'post1'),(2,'post2')]:r[prefix+tag]=zz[k0,k+off]
                if k0==0:r['both_dry']=bool(d3>0 and d2>0)
            ev.append(r)
        if len({r['H'] for r in ev})!=2:continue
        rows.extend(ev);quiet[int(i*144+j)]=quiet_y
    return pd.DataFrame(rows),quiet

FEATURES=['sM','sM2','sM3','sO','sA','cM','cM2','cM3','cO','cA']+[p+t for p in ['s','c'] for t in ['prior1','during','post1','post2']]

def count(df,block=5):
    return {'cells':int(df.cell.nunique()),'events':len(df),'blocks':len(set(zip(np.floor(df.lat/block),np.floor(df.lon/block))))}

def fit(df,block=5,area=False,balanced=True,regional=False):
    info=count(df,block)
    if info['cells']<(15 if regional else 30) or info['blocks']<(5 if regional else 10):
        return dict(info,status='unresolved_support')
    d=df.sort_values(['cell','year']).reset_index(drop=True)
    if balanced: w=1/(2*d.groupby(['cell','H']).cell.transform('size').to_numpy(float))
    else: w=1/d.groupby('cell').cell.transform('size').to_numpy(float)
    if area:w*=np.cos(np.deg2rad(d.lat.to_numpy(float)))
    require(isinstance(w,np.ndarray) and w.ndim==1 and np.isfinite(w).all() and (w>0).all(),'invalid row weights')
    yr=pd.get_dummies(d.year,dtype=float,drop_first=True).to_numpy()
    X=np.column_stack([d[FEATURES].to_numpy(float),yr]); Y=d[OUTCOMES].to_numpy(float)
    # Within-cell weighted projection; bootstrap weights constant within cells.
    code=pd.factorize(d.cell)[0]; ww=np.bincount(code,weights=w)
    for mat in (X,Y):
        means=np.stack([np.bincount(code,weights=w*mat[:,j])/ww for j in range(mat.shape[1])],axis=1)
        mat-=means[code]
    X*=np.sqrt(w)[:,None];Y*=np.sqrt(w)[:,None]
    # Drop only zero/aliased nuisance dimensions through SVD. Target coefficient must be estimable.
    u,s,vt=np.linalg.svd(X,full_matrices=False); keep=s>s[0]*1e-10
    target=FEATURES.index('sA'); e=np.eye(X.shape[1])[target]
    proj=vt[keep].T@vt[keep]
    if np.linalg.norm(e-proj@e)>1e-7:return dict(info,status='unresolved_target_rank',rank=int(keep.sum()))
    V=vt[keep].T; R=X@V
    # Bootstrap crossproducts per spatial block, common multipliers for all response columns.
    ids=pd.factorize(pd.MultiIndex.from_arrays([np.floor(d.lat/block),np.floor(d.lon/block)]))[0]
    xtx=np.stack([R[ids==b].T@R[ids==b] for b in range(ids.max()+1)])
    xty=np.stack([R[ids==b].T@Y[ids==b] for b in range(ids.max()+1)])
    C=V[target]
    def estimate(a,b):return C@np.linalg.solve(a,b)
    point=estimate(xtx.sum(axis=0),xty.sum(axis=0))
    rng=np.random.default_rng(28420261204)
    draws=[]
    for mult in rng.exponential(size=(1000,len(xtx))):
        draws.append(estimate(np.einsum('b,bij->ij',mult,xtx),np.einsum('b,bij->ij',mult,xty)))
    draws=np.asarray(draws)
    require(np.max(abs(draws[:,3]-(draws[:,1]-draws[:,0])))<1e-7,'phase draw identity failed')
    require(abs(point[3]-(point[1]-point[0]))<1e-7,'phase identity failed')
    require(abs(point[5]-(point[1]-point[2]))<1e-7,'local-reference identity failed')
    return dict(info,status='estimated',rank=int(keep.sum()),parameters={name:{'estimate':float(point[i]),'lo':float(np.quantile(draws[:,i],.025)),'hi':float(np.quantile(draws[:,i],.975))} for i,name in enumerate(OUTCOMES)})

def with_outcomes(rows,quiet,ndvi,detrend=False):
    good=np.isfinite(ndvi).all(axis=0)&(np.mean(ndvi,axis=0)>=.2)
    df=rows[good[rows.i.to_numpy(),rows.j.to_numpy()]].copy()
    if detrend:
        tm=np.arange(34)-16.5
        slope=np.sum(tm[:,None,None]*ndvi,axis=0)/np.sum(tm**2)
        ndvi=ndvi-tm[:,None,None]*slope
    vals=[]
    for r in df.itertuples():
        v=100*ndvi[:,r.i,r.j]; k=r.year-1982
        D=v[k]; p1,p2=v[k+1:k+3]; P=(p1+p2)/2; B=v[k-3:k].mean()
        Q=v[np.array(quiet[r.cell])-1982].mean()
        vals.append([D,P,B,P-D,D-B,P-B,D-Q,P-Q,B-Q,p1,p2])
    df[OUTCOMES]=np.array(vals).reshape(-1,len(OUTCOMES))
    return df

def main():
    p=argparse.ArgumentParser();p.add_argument('--artifacts',type=pathlib.Path,required=True);p.add_argument('--panel',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        tmp=pathlib.Path(tmp)
        gpcc=unzip_member(a.artifacts/'noaa-macro-drought-source.zip','gpcc.nc',tmp/'gpcc.nc')
        summer,z,q,good=climate(gpcc)
        forest,stable=forests(a.artifacts/'mod44b-forest-context.zip',tmp)
    rows,quiet=events(summer,z,q,good,forest,stable)
    rich=rows[rows.forest>=40]
    pre={'all':count(rows),'forest_rich':count(rich),'stable_forest':count(rich[rich.stable]),'forest_valid_grid':int(np.isfinite(forest).sum()),'forest_rich_grid':int((forest>=40).sum()),'forest_stable_grid':int(stable.sum())}
    print('CLIMATE_PREFLIGHT',json.dumps(pre),flush=True)
    (a.out/'climate_preflight.json').write_text(json.dumps(pre,indent=2)+'\n')
    # Independent prior eligibility receipt provides a pre-outcome reproduction checkpoint.
    require((len(rows),rows.cell.nunique(),len(rich),rich.cell.nunique(),pre['forest_valid_grid'],pre['forest_rich_grid'],pre['forest_stable_grid'])==(1493,504,113,39,1316,126,105),'prior eligibility not reproduced; stop before fitting')
    require(pre['all']['blocks']==301 and pre['forest_rich']['blocks']==31 and (pre['stable_forest']['cells'],pre['stable_forest']['events'])==(33,91),'additional prior support differs')
    regions=[count(rich[rich.lon< -30]),count(rich[(rich.lon>= -30)&(rich.lon<60)]),count(rich[rich.lon>=60])]
    print('FOREST_REGIONAL_PREFLIGHT',json.dumps(regions),flush=True)
    require([(p['cells'],p['events'],p['blocks']) for p in regions]==[(21,57,17),(7,23,5),(11,33,9)],'prior regional support differs')
    require(np.array_equal(np.load(a.panel)['years'],np.arange(1982,2016)),'wrong NDVI years')
    panels={}; cohorts={}
    with np.load(a.panel,allow_pickle=False) as f:
        require(np.array_equal(f['lat'],LAT) and np.array_equal(f['lon'],LON),'NDVI grid mismatch')
        for key in ['sums','sums_qc_le1','sums_qc0']:
            ndvi=f[key+'_ndvi']; df=with_outcomes(rows,quiet,ndvi); cohorts[key]=df
            df.to_csv(a.out/(key+'_events.csv'),index=False)
            for name,d in [('forest_rich',df[df.forest>=40]),('all_vegetation',df),('sparse_tree',df[df.forest<=10])]:
                label=key+'_'+name
                panels[label]=fit(d)
                if key=='sums':
                    panels[label+'_area']=fit(d,area=True)
                    panels[label+'_10deg']=fit(d,block=10)
                    for rg,m in [('NA',d.lon< -30),('WE',(d.lon>= -30)&(d.lon<60)),('EA',d.lon>=60)]:
                        panels[label+'_'+rg]=fit(d[m],regional=True)
                    dry=d[d.both_dry]; n=dry.groupby('cell').sA.agg(['size','nunique']);keep=n.index[(n['size']>=2)&(n['nunique']>=2)]
                    panels[label+'_both_dry']=fit(dry[dry.cell.isin(keep)],balanced=False)
            if key=='sums':
                detr=with_outcomes(rows,quiet,ndvi,True)
                panels['forest_rich_detrended']=fit(detr[detr.forest>=40])
                panels['all_vegetation_detrended']=fit(detr)
                sub=df[(df.forest>=40)&df.stable&(df.year>=2003)]
                valid=sub.groupby('cell').H.nunique();sub=sub[sub.cell.isin(valid.index[valid==2])]
                panels['stable_forest_post2000']=fit(sub)
    def negative(p):
        return p['status']=='estimated' and all(p['parameters'][k]['hi']<0 for k in ['P','phase'])
    def negpoint(p):
        return p['status']=='estimated' and all(p['parameters'][k]['estimate']<0 for k in ['P','phase'])
    decision={}
    for name in ['forest_rich','all_vegetation','sparse_tree']:
        prefix='sums_'+name; regional=[panels[prefix+'_'+r] for r in ['NA','WE','EA']]
        evaluated=[p for p in regional if p['status']=='estimated']
        decision[name]={'pooled_negative_intervals':negative(panels[prefix]),'area_negative_points':negpoint(panels[prefix+'_area']),'all_evaluable_regional_negative_points':bool(evaluated) and all(negpoint(p) for p in evaluated),'regions_evaluable':len(evaluated),'all_three_regions_evaluable':len(evaluated)==3}
    result={'schema':'284b.satellite_drought_concentration.v1','climate_preflight':pre,'panels':panels,'decision_components':decision,'new_confirmatory_endpoints':0,'scope':'exploratory independent outcome modality; conditional spatial multiplier intervals'}
    (a.out/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('RESULT_JSON',json.dumps(result,allow_nan=False),flush=True)
if __name__=='__main__':main()
