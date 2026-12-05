#!/usr/bin/env python3
"""Native functional groups, species-cover compensation, and ANPP on fixed complete blocks."""
import hashlib,json,pathlib
import numpy as np
import pandas as pd
import pyreadr
SRC=pathlib.Path("build/source/all_data.RData")
OUT=pathlib.Path("build/functional");OUT.mkdir(parents=True,exist_ok=True)
SHA="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
assert hashlib.sha256(SRC.read_bytes()).hexdigest()==SHA
ref=json.loads(pathlib.Path("results/grassland_species_compensation_v1_20261205.json").read_text())
prior=json.loads(pathlib.Path("results/grassland_group_compensation_v1_20261205.json").read_text())
prev=pd.read_csv("build/species/species_responses.csv")
old=pd.read_csv("build/prior/matched_measurements.csv")
SITES=ref["eligible_sites"]
CN=["ERG","MUR","TAR","URA","XLL","XLS"]
US=["CHY","HYS","KNZ","SGS"]
FIRST={s:2015 if s in CN else 2014 for s in SITES}
assert set(SITES)==set(CN+US) and len(SITES)==10 and ref["complete_blocks"]==70
PH=["early","late","late_minus_early"]
B=5000;rng=np.random.default_rng(20261210)
objs=pyreadr.read_r(str(SRC));d=objs["spe_cover0"].copy();sub=objs["species_cover_group_infor"].copy()
assert len(d)==22236 and len(sub)==86300 and not d.duplicated(["site","year","block","species"]).any()
groups=sub[["site","species","fungroup","dom_nondom"]].drop_duplicates()
assert groups.notna().all().all() and not groups.duplicated(["site","species"]).any()
assert set(groups.dom_nondom)=={"Ordinate","Subordinate"}
d=d.merge(groups,on=["site","species"],how="left",validate="many_to_one")
assert d[["fungroup","dom_nondom"]].notna().all().all()
F=sorted(d.fungroup.astype(str).unique());assert len(F)==5
print("FUNCTIONAL_LABELS",json.dumps(F),flush=True)
code=(SRC.parent/"all.R").read_text(encoding="utf-8",errors="replace")
labels=[x.strip() for x in code.splitlines() if "fungroup" in x][:30]
d=d[d.site.isin(SITES)].copy();d["year"]=(d.year-d.site.map(FIRST)+1).astype(int)
assert set(d.year)=={1,2,3,4}
assert np.isfinite(d[["Control","Drought"]]).all().all() and (d[["Control","Drought"]]>=0).all().all()
keys=["site","species"];assert not prev.duplicated(keys).any() and len(prev)==653
ids={z["site"]:z["blocks"] for z in prior["support"]}
GROUP_MET=["gain","loss","net","control_opportunity","species_count","within_offset"]
SUM_MET=["gain","loss","net","within_offset","between_offset","total_offset","ANPP_log_rr"]
def calc(x,bio,fg,mask):
    # x: ... x block x year x arm x species; denominator always all species control cover.
    v=x.mean(axis=-4);c=v[...,0,:];t=v[...,1,:]
    denom=c.sum(axis=-1);assert (denom>0).all()
    r=(t-c)/denom[...,None]
    e=r[...,:2,:].mean(axis=-2);l=r[...,2:,:].mean(axis=-2)
    z=np.stack([e,l,l-e],axis=-2)
    cs=c/denom[...,None];ce=cs[...,:2,:].mean(axis=-2);cl=cs[...,2:,:].mean(axis=-2)
    opp=np.stack([ce,cl,ce],axis=-2)
    gm=[]
    for f in F:
        take=(fg==f)&mask;w=z[...,take]
        G=np.maximum(w,0).sum(axis=-1);L=np.maximum(-w,0).sum(axis=-1);N=w.sum(axis=-1)
        O=opp[...,take].sum(axis=-1)
        gm.append(np.stack([G,L,N,O,np.full(G.shape,take.sum()),np.minimum(G,L)],axis=-1))
    gm=np.stack(gm,axis=-2)
    G=gm[...,0].sum(axis=-1);L=gm[...,1].sum(axis=-1);N=gm[...,2].sum(axis=-1)
    W=gm[...,5].sum(axis=-1);T=np.minimum(G,L);V=T-W
    gn=gm[...,2];gf=np.maximum(gn,0).sum(axis=-1);lf=np.maximum(-gn,0).sum(axis=-1)
    assert np.max(abs(G-L-N))<1e-9 and np.max(abs(W-(G-gf)))<1e-9 and np.max(abs(W-(L-lf)))<1e-9 and np.min(V)>-1e-9
    m=bio.mean(axis=-3);assert (m>0).all()
    y=np.log(m[...,1]/m[...,0]);a=y[...,:2].mean(axis=-1);b=y[...,2:].mean(axis=-1)
    Y=np.stack([a,b,b-a],axis=-1)
    return gm,np.stack([G,L,N,W,V,T,Y],axis=-1),z
def div(a,b):
    a=np.asarray(a);b=np.asarray(b)
    return np.divide(a,b,out=np.full(np.broadcast_shapes(a.shape,b.shape),np.nan),where=b>1e-15)
def iv(p,b):
    b=np.asarray(b);q=b[np.isfinite(b)]
    return dict(estimate=float(p) if np.isfinite(p) else None,lo=float(np.quantile(q,.025)) if len(q) else None,hi=float(np.quantile(q,.975)) if len(q) else None,valid_draws=len(q))
def pack(p,z,bg,bs):
    # group p: 3 x groups x metric; total z: 3 x metric; bootstrap adds first dim.
    result={}
    for i,ph in enumerate(PH):
        total={k:iv(z[i,j],bs[:,i,j]) for j,k in enumerate(SUM_MET)}
        total["within_fraction"]=iv(div(z[i,3],z[i,5]),div(bs[:,i,3],bs[:,i,5]))
        total["offset_ratio"]=iv(div(z[i,0],z[i,1]),div(bs[:,i,0],bs[:,i,1]))
        gg={}
        for j,f in enumerate(F):
            q=p[i,j];b=bg[:,i,j]
            a={k:iv(q[h],b[:,h]) for h,k in enumerate(GROUP_MET)}
            for k,num,den,nb,db in [
                ("share_of_gains",q[0],z[i,0],b[:,0],bs[:,i,0]),
                ("share_of_losses",q[1],z[i,1],b[:,1],bs[:,i,1]),
                ("gain_per_control_opportunity",q[0],q[3],b[:,0],b[:,3]),
                ("gain_per_site_species",q[0],q[4],b[:,0],b[:,4]),
                ("loss_per_site_species",q[1],q[4],b[:,1],b[:,4])]:
                a[k]=iv(div(num,den),div(nb,db))
            gg[f]=a
        result[ph]={"total":total,"groups":gg}
    result["within_fraction_change"]=iv(div(z[1,3],z[1,5])-div(z[0,3],z[0,5]),div(bs[:,1,3],bs[:,1,5])-div(bs[:,0,3],bs[:,0,5]))
    result["offset_ratio_change"]=iv(div(z[1,0],z[1,1])-div(z[0,0],z[0,1]),div(bs[:,1,0],bs[:,1,1])-div(bs[:,0,0],bs[:,0,1]))
    result["group_changes"]={f:{m:iv(p[1,j,k]-p[0,j,k],bg[:,1,j,k]-bg[:,0,j,k]) for k,m in enumerate(GROUP_MET[:4])} for j,f in enumerate(F)}
    return result
pt={};boot={};half={};held=[];support=[];records=[];maxerr=0.
for s in SITES:
    t=d[d.site==s];sp=sorted(t.species.unique())
    meta=t[["species","fungroup","dom_nondom"]].drop_duplicates().set_index("species").loc[sp]
    fg=meta.fungroup.to_numpy(str);subord=meta.dom_nondom.to_numpy()=="Subordinate"
    blocks=sorted(ids[s]);n=len(blocks)
    idx=pd.MultiIndex.from_product([blocks,range(1,5),sp],names=["block","year","species"])
    t=t.set_index(["block","year","species"]).reindex(idx)
    assert t[["Control","Drought"]].notna().all().all() and n>=4
    x=t[["Control","Drought"]].to_numpy().reshape(n,4,len(sp),2).transpose(0,1,3,2)
    y=old[(old.site==s)&old.block.isin(blocks)].pivot(index="block",columns=["year","trt"],values="biomass").reindex(index=blocks,columns=pd.MultiIndex.from_product([range(1,5),["Control","Drought"]]))
    assert y.notna().all().all()
    y=y.to_numpy().reshape(n,4,2)
    select=rng.integers(n,size=(B,n))
    support.append({"site":s,"blocks":n,"species":len(sp),"groups":{f:{"all":int((fg==f).sum()),"subordinate":int(((fg==f)&subord).sum())} for f in F}})
    pt[s]={};boot[s]={};half[s]={}
    for mode,mask in [("all",np.ones(len(sp),bool)),("subordinate",subord)]:
        g,z,v=calc(x,y,fg,mask)
        bg,bs,_=calc(x[select],y[select],fg,mask)
        pt[s][mode]=(g,z);boot[s][mode]=(bg,bs)
        half[s][mode]=[calc(x[::2],y[::2],fg,mask),calc(x[1::2],y[1::2],fg,mask)]
        if mode=="all":
            q=prev[prev.site==s].set_index("species").loc[sp,PH].to_numpy().T
            err=float(np.max(abs(q-v)));assert err<1e-9;maxerr=max(maxerr,err)
            for j,name in enumerate(sp):
                records.append({"site":s,"species":name,"functional_group":fg[j],"dominance":"subordinate" if subord[j] else "dominant",**{ph:float(v[k,j]) for k,ph in enumerate(PH)}})
        for a in range(2):
            v1=half[s][mode][a][2];v2=half[s][mode][1-a][2]
            for j,ph in enumerate(PH[:2]):
                for f in F:
                    k=(fg==f)&mask&(v1[j]>0)
                    held.append(dict(site=s,mode=mode,half=a,phase=ph,group=f,n_selected=int(k.sum()),heldout_gain_sum=float(v2[j,k].sum()),n_sign_agree=int((v2[j,k]>0).sum())))
assert sum(z["blocks"] for z in support)==70 and sum(z["species"] for z in support)==653
def pool(ss,mode):
    p=np.stack([pt[s][mode][0] for s in ss]).mean(0);z=np.stack([pt[s][mode][1] for s in ss]).mean(0)
    g=np.stack([boot[s][mode][0] for s in ss],axis=1);b=np.stack([boot[s][mode][1] for s in ss],axis=1)
    i=rng.integers(len(ss),size=(B,len(ss)));bg=g[np.arange(B)[:,None],i].mean(1);bs=b[np.arange(B)[:,None],i].mean(1)
    q=pack(p,z,bg,bs)
    for ph,k in zip(PH,range(3)):
        for j,f in enumerate(F):
            q[ph]["groups"][f]["sites_present"]=int(sum(pt[s][mode][0][k,j,4]>0 for s in ss))
            q[ph]["groups"][f]["sites_positive_opportunity"]=int(sum(pt[s][mode][0][k,j,3]>0 for s in ss))
    return q
pools={mode:{g:pool(ss,mode) for g,ss in {"all":SITES,"CN":CN,"US":US}.items()} for mode in ["all","subordinate"]}
site_results={s:{mode:pack(*pt[s][mode],*boot[s][mode]) for mode in ["all","subordinate"]} for s in SITES}
H=pd.DataFrame(held);H.to_csv(OUT/"heldout_group_signs.csv",index=False)
heldsum={}
for mode in ["all","subordinate"]:
    heldsum[mode]={}
    for region,ss in {"all":SITES,"CN":CN,"US":US}.items():
        z=H[(H["mode"]==mode)&H.site.isin(ss)]
        a=z.groupby(["half","phase","group"],observed=True).agg(mean_heldout_gain_sum=("heldout_gain_sum","mean"),selected=("n_selected","sum"),sign_agree=("n_sign_agree","sum")).reset_index()
        a["sign_agreement"]=np.divide(a.sign_agree,a.selected,out=np.full(len(a),np.nan),where=a.selected>0)
        heldsum[mode][region]=[dict(half=int(h),group=str(f),early=float(t.loc[t.phase=="early","mean_heldout_gain_sum"].iloc[0]),late=float(t.loc[t.phase=="late","mean_heldout_gain_sum"].iloc[0]),change=float(t.loc[t.phase=="late","mean_heldout_gain_sum"].iloc[0]-t.loc[t.phase=="early","mean_heldout_gain_sum"].iloc[0])) for (h,f),t in a.groupby(["half","group"])]
countries=np.array(["CN" if s in CN else "US" for s in SITES])
def corr(x,y,c):
    a=np.array([v-x[c==k].mean() for v,k in zip(x,c)]);b=np.array([v-y[c==k].mean() for v,k in zip(y,c)])
    return float(np.corrcoef(a,b)[0,1]) if min(np.std(a),np.std(b))>1e-12 else None
def rel(x,y):
    r=corr(x,y,countries);loo=[corr(np.delete(x,i),np.delete(y,i),np.delete(countries,i)) for i in range(len(x))];loo=[v for v in loo if v is not None]
    return dict(r=r,loo_range=[min(loo),max(loo)] if loo else None)
associations={}
for mode in ["all","subordinate"]:
    a=[]
    for h in range(2):
        g=np.array([half[s][mode][h][0] for s in SITES]);z=np.array([half[s][mode][h][1] for s in SITES])
        g2=np.array([half[s][mode][1-h][0] for s in SITES]);z2=np.array([half[s][mode][1-h][1] for s in SITES])
        y=z2[:,1,6]
        bm={f+"_net":rel(g[:,1,i,2],y) for i,f in enumerate(F)}
        bm.update({k:rel(z[:,1,i],y) for k,i in [("within_offset",3),("between_offset",4),("gross_losses",1),("gross_gains",0),("net",2)]})
        early={f:{"late_group_net":rel(g[:,0,i,3],g2[:,1,i,2]),"late_total_offset":rel(g[:,0,i,3],z2[:,1,5])} for i,f in enumerate(F)}
        a.append(dict(half=h,late_ANPP=bm,early_opportunity=early))
    associations[mode]=a
summary={"schema":"kanso.grassland_functional_group_compensation.v1","source_sha256":SHA,"sites":len(SITES),"blocks":70,"site_species":653,"native_groups":F,"source_code_group_lines":labels,"support":support,"species_response_max_error":maxerr,"pools":pools,"heldout_group_gains":heldsum,"associations":associations,"scope":"cover accounting on same species-complete 10 sites; functional category is not interchangeable function; no species biomass or post-drought recovery","new_confirmatory_endpoints":0}
pd.DataFrame(records).to_csv(OUT/"functional_species_responses.csv",index=False)
(OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
(OUT/"site_summary.json").write_text(json.dumps(site_results,indent=2,allow_nan=False)+"\n")
print("FUNCTIONAL_JSON",json.dumps(summary,allow_nan=False),flush=True)
