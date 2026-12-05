#!/usr/bin/env python3
"""Biomass loss and community composition, frozen 12-site experiment."""
import hashlib,json,pathlib,re
import numpy as np
import pandas as pd
import pyreadr
from scipy.stats import spearmanr

SRC=pathlib.Path("build/grassland_schema/all_data.RData")
OUT=pathlib.Path("build/grassland_biomass_composition")
OUT.mkdir(parents=True,exist_ok=True)
SHA="b6b7834a3474f5788b578f934f4fc116b26d93eb8f9d34c46df8a45e3792585b"
SITES={"CN":["ERG","MUR","TAR","URA","XLL","XLS"],"US":["CHY","HYS","KNZ","SBK","SBL","SGS"]}
NAMES=SITES["CN"]+SITES["US"]
COUNTRY=np.array(["CN"]*6+["US"]*6)
KEYS=["country","site","block","year","trt"]
PHASE=["early","late","late_minus_early"]
B=5000
rng=np.random.default_rng(20261207)
def req(ok,msg):
    if not ok:raise ValueError(msg)
req(hashlib.sha256(SRC.read_bytes()).hexdigest()==SHA,"source hash")
objs=pyreadr.read_r(str(SRC))

def frame(key,n,value,group=False):
    d=objs[key].copy()
    req(len(d)==n and value in d,"schema "+key)
    d["year"]=pd.to_numeric(d.year.astype(str).replace({"1st":"1","2nd":"2","3rd":"3","4th":"4"}))
    d["trt"]=d.trt.astype(str).replace({"CON":"Control","CHR":"Drought"})
    fields=KEYS+(["dom_nondom"] if group else [])
    req(not d[fields].isna().any().any() and not d.duplicated(fields).any(),"identity "+key)
    req(set(d.year)=={1,2,3,4} and set(d.trt)=={"Control","Drought"},"year or treatment "+key)
    req(set(d.site)==set(NAMES) and all(set(d.loc[d.site==s,"country"])=={g} for g,ss in SITES.items() for s in ss),"site country "+key)
    req(np.isfinite(d[value]).all() and (d[value]>=0).all(),"nonnegative finite "+key)
    return d[fields+[value]]

def group_frame(key,val,prefix):
    d=frame(key,1516,val,True)
    labels=sorted(d.dom_nondom.astype(str).unique())
    print("GROUP_LABELS",key,labels,flush=True)
    req(labels==['Ordinate','Subordinate'],'native dominance labels changed')
    mp={}
    for x in labels:
        t=re.sub("[^a-z]","",x.lower())
        if t in {"dom","dominant","dominants","dominantspecies","domspecies","ordinate"}:mp[x]="dominant"
        elif t in {"sub","subordinate","subordinates","subordinatespecies","subspecies","nondom","nondominant","nondominants","nondominantspecies","nondomspecies","non dominant"}:mp[x]="subordinate"
        else:raise ValueError("unrecognized source dominance label "+repr(x))
    req(set(mp.values())=={"dominant","subordinate"} and len(mp)==2,"dominance groups ambiguous")
    d["group"]=d.dom_nondom.astype(str).map(mp)
    w=d.pivot(index=KEYS,columns="group",values=val).reset_index()
    w=w.rename(columns={g:prefix+"_"+g for g in ["dominant","subordinate"]})
    return w,mp

def arrays(d,values):
    out={};support=[]
    for s in NAMES:
        t=d[d.site==s]
        w=t.pivot(index="block",columns=["year","trt"],values=values)
        w=w.reindex(columns=pd.MultiIndex.from_product([values,range(1,5),["Control","Drought"]]))
        f=w.dropna()
        support.append({"site":s,"country":t.country.iloc[0],"complete":int(len(f)),"observed":int(len(w)),"excluded":[float(i) for i in w.index.difference(f.index)]})
        if len(f)>=4:
            out[s]=f.to_numpy(float).reshape(-1,len(values),4,2).transpose(0,2,3,1)
    return out,support

MET_A=["control_ANPP","drought_ANPP","absolute_deficit","proportional_loss","log_rr"]
MET_B=["ANPP_log_rr","cover_log_rr","richness_log_rr","cover_dominant","cover_subordinate","cover_group_total","rich_dominant","rich_subordinate","rich_group_total"]

def phases(v):
    e=v[...,:2,:].mean(axis=-2);l=v[...,2:,:].mean(axis=-2)
    return np.stack([e,l,l-e],axis=-2)
def calcA(a):
    m=a.mean(axis=-4)[...,0]
    c=m[...,0];d=m[...,1]
    req((c>0).all() and (d>0).all(),"nonpositive biomass arm mean")
    return phases(np.stack([c,d,c-d,1-d/c,np.log(d/c)],axis=-1))
def calcB(a):
    m=a.mean(axis=-4);c=m[...,0,:];d=m[...,1,:]
    req((c[...,:3]>0).all() and (d[...,:3]>0).all(),"nonpositive total arm mean")
    r=np.log(d[...,:3]/c[...,:3])
    cv=c[...,3:5].sum(axis=-1);ri=c[...,5:7].sum(axis=-1)
    req((cv>0).all() and (ri>0).all(),"zero group control sum")
    cg=(d[...,3:5]-c[...,3:5])/cv[...,None]
    rg=(d[...,5:7]-c[...,5:7])/ri[...,None]
    ct=(d[...,3:5].sum(axis=-1)-cv)/cv;rt=(d[...,5:7].sum(axis=-1)-ri)/ri
    req(np.max(abs(cg.sum(axis=-1)-ct))<1e-10 and np.max(abs(rg.sum(axis=-1)-rt))<1e-10,"group response identity")
    return phases(np.concatenate([r,cg,ct[...,None],rg,rt[...,None]],axis=-1))
def pack(p,b,metrics):
    return {k:{ph:dict(estimate=float(p[i,j]),lo=float(np.quantile(b[:,i,j],.025)),hi=float(np.quantile(b[:,i,j],.975))) for i,ph in enumerate(PHASE)} for j,k in enumerate(metrics)}
def corr(x,y):
    if len(x)<3 or np.std(x)<1e-12 or np.std(y)<1e-12:return {"pearson":None,"spearman":None}
    return {"pearson":float(np.corrcoef(x,y)[0,1]),"spearman":float(spearmanr(x,y).statistic)}
def demean(x,c):
    return np.array([v-x[c==k].mean() for v,k in zip(x,c)])
def relationship(x,y):
    d=corr(demean(x,COUNTRY),demean(y,COUNTRY))
    loo=[]
    for i in range(len(x)):
        k=np.arange(len(x))!=i
        a=corr(demean(x[k],COUNTRY[k]),demean(y[k],COUNTRY[k]))["pearson"]
        if a is not None:loo.append(a)
    return {"pooled":corr(x,y),"within_country":d,"loo_within_country_range":[float(min(loo)),float(max(loo))] if loo else None}

def evaluate(a,support,calc,metrics,mode):
    if len(a)!=12:return {"status":"unresolved_support","support":support,"eligible_sites":len(a)}
    pt={};dr={};half={};rows=[]
    for s in NAMES:
        x=a[s];p=calc(x);d=calc(x[rng.integers(len(x),size=(B,len(x)))])
        pt[s]=p;dr[s]=d;half[s]=[calc(x[::2]),calc(x[1::2])]
        rows.append({"site":s,"country":next(g for g,ss in SITES.items() if s in ss),"blocks":len(x),"effects":pack(p,d,metrics)})
    pools={}
    for g,ss in {**SITES,"all":NAMES}.items():
        p=np.stack([pt[s] for s in ss]).mean(0);b=np.stack([dr[s] for s in ss],axis=1)
        ix=rng.integers(len(ss),size=(B,len(ss)));b=b[np.arange(B)[:,None],ix].mean(1)
        pools[g]={"n_sites":len(ss),"effects":pack(p,b,metrics),"negative_shift_sites":{k:int(sum(pt[s][2,j]<0 for s in ss)) for j,k in enumerate(metrics)}}
    if mode=="A":
        pairs=[("early_control_log_ANPP",q) for q in ["late_absolute_deficit","late_log_rr","log_rr_worsening"]]
        def vector(p,k):
            return {"early_control_log_ANPP":np.log(p[0,0]),"late_absolute_deficit":p[1,2],"late_log_rr":p[1,4],"log_rr_worsening":p[2,4]}[k]
    else:
        pairs=[(k+"_worsening","ANPP_log_rr_worsening") for k in ["richness_log_rr","cover_dominant","cover_subordinate","rich_dominant","rich_subordinate"]]
        def vector(p,k):return p[2,metrics.index(k.removesuffix("_worsening"))]
    rel={}
    for u,v in pairs:
        rel[u+"__"+v]={"same_blocks":relationship(np.array([vector(pt[s],u) for s in NAMES]),np.array([vector(pt[s],v) for s in NAMES])),
          "independent_halves":[relationship(np.array([vector(half[s][i],u) for s in NAMES]),np.array([vector(half[s][1-i],v) for s in NAMES])) for i in range(2)]}
    return {"status":"estimated","complete_blocks":sum(len(a[s]) for s in NAMES),"support":support,"sites":rows,"pools":pools,"relationships":rel}

bio=frame("com_biomass",764,"biomass")
a,support=arrays(bio,["biomass"])
req(len(a)==12 and sum(len(x) for x in a.values())==92,"frozen biomass panel does not reproduce")
A=evaluate(a,support,calcA,MET_A,"A")
cover=frame("com_cover",758,"comcover")
rich=frame("com_rich",758,"rich")
# If source semantics are not resolvable, preserve biomass panel and fail closed for composition.
try:
    rank=objs["species_rank"].copy()
    req(set(["dom","Frequency","Relative_cover"]).issubset(rank.columns),"species rank schema")
    audit={}
    for g,z in rank.groupby("dom",observed=True):
        audit[str(g)]={"n":len(z),"frequency_median":float(z.Frequency.median()),"relative_cover_median":float(z.Relative_cover.median())}
    code=(SRC.parent/"all.R").read_text(encoding="utf-8",errors="replace")
    req(hashlib.sha256((SRC.parent/"all.R").read_bytes()).hexdigest()=="1aaa4d90182aff087ea2496880899f2084b49b297d2845ae1f7015878af4eb8a","source R hash")
    label_lines=[line.strip() for line in code.splitlines() if "Ordinate" in line or "Subordinate" in line]
    req(label_lines,"source R label references missing")
    print("NATIVE_DOMINANCE_AUDIT",json.dumps({"rank_groups":audit,"source_label_lines":label_lines[:20]},allow_nan=False),flush=True)
    gc,gcl=group_frame("dom_sub_species_cover","cover","cover")
    gr,grl=group_frame("dom_sub_species_rich","rich","rich")
    m=bio
    join=[]
    for t in [cover,rich,gc,gr]:
        m=m.merge(t,on=KEYS,how="outer",validate="one_to_one",indicator=True)
        join.append({str(k):int(v) for k,v in m._merge.value_counts().items()})
        m=m.drop(columns="_merge")
    values=["biomass","comcover","rich","cover_dominant","cover_subordinate","rich_dominant","rich_subordinate"]
    b,support=arrays(m,values)
    d=m.dropna(subset=values)
    dif={}
    for total,prefix in [("comcover","cover"),("rich","rich")]:
        er=d[prefix+"_dominant"]+d[prefix+"_subordinate"]-d[total]
        dif[prefix]={"n":len(er),"max_abs":float(abs(er).max()),"mean":float(er.mean()),"n_equal_1e_8":int((abs(er)<1e-8).sum())}
    C=evaluate(b,support,calcB,MET_B,"B")
    C.update({"join_counts":join,"group_labels":{"cover":gcl,"richness":grl},"group_vs_total_discrepancies":dif,"rank_label_audit":audit,"source_label_lines":label_lines[:20]})
    m.to_csv(OUT/"matched_measurements.csv",index=False)
except ValueError as e:
    C={"status":"unresolved_source_or_support","reason":str(e)}
summary={"schema":"kanso.grassland_biomass_composition.v1","source_sha256":SHA,"biomass_panel":A,"composition_panel":C,"scope":"source-defined aboveground ANPP, sustained drought; disjoint blocks within same sites; not pretreatment productivity, causal effect or species biomass","new_confirmatory_endpoints":0}
(OUT/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("BIOMASS_COMPOSITION_JSON",json.dumps(summary,allow_nan=False),flush=True)
