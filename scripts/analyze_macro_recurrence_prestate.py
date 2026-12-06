#!/usr/bin/env python3
"""New macro descriptive endpoint: growth state just before a distinct recurrent drought."""
import hashlib,io,json,pathlib,sys,zipfile
import numpy as np
import pandas as pd
ROOT=pathlib.Path("results")
OUT=pathlib.Path("build/macro_recurrence");OUT.mkdir(parents=True,exist_ok=True)
B=2000
rng=np.random.default_rng(20261207)
PANELS=["all_north","northamerica","europe","asia"]
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def iv(p,b):
    b=np.asarray(b);q=b[np.isfinite(b)]
    return dict(estimate=float(p) if np.isfinite(p) else None,lo=float(np.quantile(q,.025)) if len(q) else None,hi=float(np.quantile(q,.975)) if len(q) else None,valid_draws=len(q))
def div(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.divide(a,b,out=np.full(np.broadcast_shapes(a.shape,b.shape),np.nan),where=b>0)
def support(d):
    return dict(events=len(d),series=int(d.series.nunique()),cells=int(d.cell.nunique()),blocks=int(d.block.nunique()),cell_onsets=int(d[["cell","onset"]].drop_duplicates().shape[0]))
def universe(d):
    bs=sorted(d.block.unique());ix=rng.integers(len(bs),size=(B,len(bs)))
    w=np.zeros((B+1,len(bs)),float);w[0]=1
    for i in range(B):w[i+1]=np.bincount(ix[i],minlength=len(bs))
    return bs,w
def summarize(d,cols,u,min_cells=1,min_blocks=1):
    su=support(d)
    if su["cells"]<min_cells or su["blocks"]<min_blocks:return dict(status="unresolved_support",support=su)
    assert d[cols].notna().all().all()
    v=d.groupby(["block","cell","series"],sort=True)[cols].mean().groupby(level=[0,1]).mean()
    bs,w=u
    z=v.groupby(level=0).sum().reindex(bs,fill_value=0).to_numpy()
    n=v.groupby(level=0).size().reindex(bs,fill_value=0).to_numpy()
    d0=w@n
    p=np.divide(w@z,d0[:,None],out=np.full((B+1,len(cols)),np.nan),where=d0[:,None]>0)
    return dict(status="estimated",support=su,effects={k:iv(p[0,j],p[1:,j]) for j,k in enumerate(cols)}),p,v
def state_values(y,b,L):
    a=np.asarray(y)-b;c=np.cumsum(a)
    assert L>=1 and L<len(a)
    f=(a[L:]>=0);g=(c[L:]>=0)
    n=a[-1]>=0;m=c[-1]>=0
    return dict(annual=float(a[-1]),cumulative=float(c[-1]),first_run=float(c[L-1]),initial=float(a[0]),annual_nonnegative=float(n),cumulative_negative=float(not m),annual_nonnegative_cumulative_negative=float(n and not m),both_negative=float(not n and not m),annual_negative_cumulative_nonnegative=float(not n and m),both_nonnegative=float(n and m),annual_crossed_gap=float(f.any()),cumulative_crossed_gap=float(g.any()),annual_cross_lost=float(f.any() and not n),cumulative_cross_lost=float(g.any() and not m),first_run_negative=float(c[L-1]<0))
MET=list(state_values([0.,1.],1.,1))
def pack_states(d,u,minimum=(1,1)):
    z=summarize(d,MET,u,*minimum)
    if isinstance(z,dict):return z
    s,p,v=z
    i=MET.index("annual_nonnegative_cumulative_negative");j=MET.index("annual_nonnegative")
    ratio=div(p[:,i],p[:,j])
    s["effects"]["cumulative_negative_given_annual_nonnegative"]=iv(ratio[0],ratio[1:])
    assert np.nanmax(abs(sum(p[:,MET.index(k)] for k in ["annual_nonnegative_cumulative_negative","both_negative","annual_negative_cumulative_nonnegative","both_nonnegative"])-1))<1e-10
    s["raw_counts"]={k:int(d[k].sum()) for k in MET[4:]}
    return s
def panels(d,regions,minimum=(1,1)):
    out={}
    for reg in regions:
        p=d if reg in ["all_north","all"] else d[d.region==reg]
        if not len(p):
            out[reg]={"status":"unresolved_support","support":support(p)};continue
        u=universe(p)
        q={"all":pack_states(p,u,minimum),"first_run_deficit":pack_states(p[p.first_run<0],u,minimum)}
        q["onset_interval"]={str(k):pack_states(p[p.k==k],u,minimum) for k in range(2,6)}
        q["gap"]={name:pack_states(p[mask],u,minimum) for name,mask in [("1",p.gap==1),("2",p.gap==2),("3plus",p.gap>=3)]}
        q["duration"]={name:pack_states(p[mask],u,minimum) for name,mask in [("1",p.length==1),("2plus",p.length>1)]}
        a=p[(p.length==1)&(p.gap==1)];b=p[(p.length==1)&(p.gap>=3)]
        sa=summarize(a,MET,u,*minimum);sb=summarize(b,MET,u,*minimum)
        q["single_year_gap1_vs_3plus"]={"short_support":support(a),"long_support":support(b),"status":"unresolved_support"}
        if not isinstance(sa,dict) and not isinstance(sb,dict):
            diff=sa[1]-sb[1]
            q["single_year_gap1_vs_3plus"].update(status="estimated",effects={k:iv(diff[0,j],diff[1:,j]) for j,k in enumerate(MET)})
        common=set(a.cell)&set(b.cell)
        aa=a[a.cell.isin(common)];bb=b[b.cell.isin(common)]
        q["common_cell_gap1_vs_3plus"]={"short_support":support(aa),"long_support":support(bb),"status":"unresolved_support"}
        sa=summarize(aa,MET,u,30,15);sb=summarize(bb,MET,u,30,15)
        if not isinstance(sa,dict) and not isinstance(sb,dict):
            diff=sa[1]-sb[1]
            q["common_cell_gap1_vs_3plus"].update(status="estimated",effects={k:iv(diff[0,j],diff[1:,j]) for j,k in enumerate(MET)})
        r=p.dropna(subset=["recur_delta","recur_minus_initial"])
        a=summarize(r,["recur_delta","recur_minus_initial"],u,*minimum)
        q["at_recurrence"]=a if isinstance(a,dict) else a[0]
        out[reg]=q
    return out
def noaa():
    stem="noaa_northern_trajectory_20261206"
    f=ROOT/(stem+"_eventlag.csv.gz");a=ROOT/(stem+"_annual.csv.gz");s=ROOT/"noaa_northern_states_20261206_events.csv.gz"
    assert hashfile(f)=="c9572e4a0fe9d18e596813c9998627bcedd08dd163511745539a3f8b445059c3"
    assert hashfile(a)=="84db0df2f2bad2a28a33a2c9a1ceab48a59e9c6837c1171356e7ac95f8b5107b"
    assert hashfile(s)=="4f2593415e678550e99506ebcae2af753c8a7adf81d2ab99ec12e346e44bac2f"
    e=pd.read_csv(f,float_precision="round_trip");annual=pd.read_csv(a,float_precision="round_trip");st=pd.read_csv(s,float_precision="round_trip")
    assert len(e)==56898 and len(annual)==121695 and len(st)==9483
    assert not e.duplicated(["event_id","lag"]).any() and not st.event_id.duplicated().any()
    assert st.chronology.nunique()==1995 and st.clim_cell.nunique()==455
    assert set(e.event_id)==set(st.event_id)
    z=st[st.first_recurrence_year_by_lag5.notna()].copy()
    ep={i:d.sort_values("lag") for i,d in e[e.event_id.isin(z.event_id)].groupby("event_id")}
    rec={"B":[],"Q":[]};missing=[];flow=[]
    for x in z.itertuples(index=False):
        k=int(x.first_recurrence_year_by_lag5-x.onset_year);L=int(x.first_nondry_year_by_lag5-x.onset_year)
        assert 2<=k<=5 and 1<=L<k
        d=ep[x.event_id]
        assert d.lag.tolist()==list(range(6))
        u=d.iloc[:k]
        assert u.drought.iloc[:L].eq(True).all() and u.drought.iloc[L:].eq(False).all() and bool(d.iloc[k].drought)
        meta=dict(event_id=x.event_id,series=x.chronology,region=x.region,cell=x.clim_cell,block=x.block5_cell,onset=int(x.onset_year),k=k,length=L,gap=k-L,lat=x.lat,lon=x.lon)
        flow.append({**meta,"observed_pre_recurrence":bool(u.continuous_path.all()),"observed_at_recurrence":bool(d.iloc[k].continuous_path)})
        if not u.continuous_path.all():
            missing.append(meta);continue
        for key,b in [("B",float(u.base_B.iloc[0])),("Q",float(u.quiet_Q.iloc[0]))]:
            y=u.RWI.to_numpy(float);assert np.isfinite(y).all()
            v=state_values(y,b,L)
            assert abs(v["annual"]-float(u.iloc[-1]["delta_"+key]))<1e-10 and abs(v["cumulative"]-float(u.iloc[-1]["cumulative_"+key]))<1e-10
            nxt=float(d.iloc[k]["delta_"+key]) if d.iloc[k].continuous_path else np.nan
            rec[key].append({**meta,**v,"recur_delta":nxt,"recur_minus_initial":nxt-v["initial"]})
    flow=pd.DataFrame(flow);flow.to_csv(OUT/"noaa_recurrence_support.csv",index=False)
    result={}
    for key,rr in rec.items():
        d=pd.DataFrame(rr);d.to_csv(OUT/("noaa_prestate_"+key+".csv"),index=False)
        result[key]=panels(d,PANELS)
    return dict(entry=support(st.rename(columns={"chronology":"series","clim_cell":"cell","block5_cell":"block","onset_year":"onset"})),observed_recurrence=support(flow),pre_recurrence_observed=support(flow[flow.observed_pre_recurrence]),at_recurrence_observed=support(flow[flow.observed_at_recurrence]),excluded_pre_path=len(missing),unknown_climate_with_observed_recurrence=int((z.climate_state=="climate_path_unknown").sum()),references=result)
def gpp():
    import requests
    audit=json.loads((ROOT/"flux247_support_audit_20261206.json").read_text())
    url="https://api.figshare.com/v2/articles/28826543/versions/3"
    r=requests.get(url,timeout=40);r.raise_for_status()
    files=r.json()["files"]
    f=[x for x in files if x["name"]=="code_direct_indirect_sub3.zip"]
    assert len(f)==1
    q=requests.get(f[0].get("downloadUrl") or f[0].get("download_url"),timeout=90);q.raise_for_status()
    assert hashlib.sha256(q.content).hexdigest()==audit["source"]["sha256"]
    (OUT/"flux_source.zip").write_bytes(q.content)
    with zipfile.ZipFile(io.BytesIO(q.content)) as z:
        names=list(audit["source"]["source_files"])
        def load(n):
            hit=[p for p in z.namelist() if p==n or p.endswith("/"+n)]
            assert len(hit)==1,(n,hit)
            b=z.read(hit[0]);assert hashlib.sha256(b).hexdigest()==audit["source"]["source_files"][n]["sha256"]
            return pd.read_csv(io.BytesIO(b))
        d=load("data/combsite_all_247_RF_split_q953_disturb_predtt.csv");th=load("data/Combine_flux_all_255_q95.csv")
    assert len(d)==1913
    # Resolve only literal shared site keys from known exact metadata support.
    cand=[c for c in d if c in th and d[c].nunique()==247 and th[c].nunique()==255 and set(d[c].dropna()).issubset(set(th[c].dropna())) and d[c].astype(str).str.match(r"^[A-Z]{2}-").all()]
    assert len(cand)==1,(cand,d.columns.tolist(),th.columns.tolist())
    sid=cand[0]
    assert not d.duplicated([sid,"TIMESTAMP"]).any()
    assert "cwd.qt" in th and th[sid].is_unique
    assert len(d[sid].unique())==247
    ig=[c for c in d if c.lower() in ["igbp","land.cover","land_cover","landcover","igbp_class"]]
    # Land-cover field can be in source threshold table; prefer native IGBP codes only.
    codes={"ENF","EBF","DNF","DBF","MF","GRA","CSH","OSH","SAV","WSA","CRO","WET","CNV","BAR","URB","SNOW","WAT","CVM"}
    candig=[c for c in d if 2<=d[c].nunique()<=20 and set(d[c].dropna().astype(str)).issubset(codes)]
    if len(candig)!=1:
        candig2=[c for c in th if 2<=th[c].nunique()<=20 and set(th[c].dropna().astype(str)).issubset(codes)]
        assert len(candig2)==1,(candig,candig2,d.columns.tolist(),th.columns.tolist())
        d=d.merge(th[[sid,candig2[0]]].rename(columns={candig2[0]:"native_igbp"}),on=sid,validate="many_to_one")
        igbp="native_igbp"
    else:igbp=candig[0]
    d=d.merge(th[[sid,"cwd.qt"]].rename(columns={"cwd.qt":"source_cwd_threshold"}),on=sid,validate="many_to_one")
    assert len(d)==1913 and d.source_cwd_threshold.notna().all()
    d=d.rename(columns={sid:"series","TIMESTAMP":"year"})
    d["year"]=d.year.astype(int)
    assert set(d.year).issubset(set(range(1991,2022)))
    d["forest"]=d[igbp].isin({"ENF","EBF","DNF","DBF","MF"})
    d["region"]=np.where(d.forest,"forest","nonforest")
    d["cell"]=d.series
    d["block"]=(np.floor((d.LOCATION_LAT+90)/5).astype(int)).astype(str)+"|"+(np.floor((d.LOCATION_LONG+180)/5).astype(int)).astype(str)
    assert d.groupby("series").region.nunique().eq(1).all() and d.groupby("series").block.nunique().eq(1).all()
    assert np.isfinite(d.pdsi).all() and np.isfinite(d.cwd).all()
    ret={"source_columns":{"site":sid,"igbp":igbp},"source_sites":247,"source_site_years":1913,"metrics":{}}
    for metric,mask in [("PDSI",d.pdsi<-3),("CWD",d.cwd>d.source_cwd_threshold)]:
        d["dry"]=mask
        trajectories={"pre3":[],"prior_nondry":[]};rec={"pre3":[],"prior_nondry":[]};allentry=[];flow=[]
        for site,t in d.groupby("series"):
            t=t.sort_values("year").reset_index(drop=True);years=t.year.to_numpy()
            assert np.all(np.diff(years)==1)
            y=t.GPP_Avg.to_numpy(float);dr=t.dry.to_numpy(bool)
            for i in range(3,len(t)):
                if not (dr[i] and not dr[i-1] and np.isfinite(y[i-3:i+1]).all()):continue
                m=t.iloc[i];meta=dict(series=site,cell=site,region=m.region,block=m.block,onset=int(years[i]),event_id=f"{site}::{years[i]}")
                allentry.append(meta)
                bases={"pre3":float(y[i-3:i].mean())}
                p=y[:i][(~dr[:i])&np.isfinite(y[:i])]
                if len(p)>=3:bases["prior_nondry"]=float(p.mean())
                end=i
                while end+1<len(t) and dr[end+1]:end+=1
                k=None
                for j in range(end+2,min(i+6,len(t))):
                    if dr[j] and not dr[j-1]:k=j-i;break
                if k is not None:flow.append({**meta,"k":k,"length":end-i+1,"gap":k-(end-i+1),"pre_observed":bool(np.isfinite(y[i:i+k]).all())})
                for name,b in bases.items():
                    for lag in range(6):
                        if i+lag>=len(t) or not np.isfinite(y[i:i+lag+1]).all():break
                        delta=y[i:i+lag+1]-b
                        trajectories[name].append({**meta,"lag":lag,"annual":float(delta[-1]),"cumulative":float(delta.sum())})
                    if k is not None and np.isfinite(y[i:i+k]).all():
                        L=end-i+1;v=state_values(y[i:i+k],b,L);nxt=y[i+k]-b if np.isfinite(y[i+k]) else np.nan
                        rec[name].append({**meta,"k":k,"length":L,"gap":k-L,**v,"recur_delta":nxt,"recur_minus_initial":nxt-v["initial"]})
        tt=pd.DataFrame(allentry)
        r={"entry":support(tt),"reference":{},"observed_recurrence":len(flow)}
        for name,rows in trajectories.items():
            t=pd.DataFrame(rows);t.to_csv(OUT/f"gpp_{metric}_{name}_trajectory.csv",index=False)
            rr=pd.DataFrame(rec[name]);rr.to_csv(OUT/f"gpp_{metric}_{name}_recurrence.csv",index=False)
            zz={}
            for reg in ["all","forest","nonforest"]:
                x=t if reg=="all" else t[t.region==reg]
                if not len(x):continue
                u=universe(x)
                zz[reg]={}
                for lag in range(6):
                    p=summarize(x[x.lag==lag],["annual","cumulative"],u,10,8)
                    zz[reg][str(lag)]=p if isinstance(p,dict) else p[0]
            r["reference"][name]={"curves":zz,"recurrence":panels(rr,["all","forest","nonforest"],(10,8)) if len(rr) else {"status":"no_complete_recurrence"},"recurrence_count":len(rr)}
        ret["metrics"][metric]=r
    return ret
if __name__=="__main__":
    import traceback
    result={"schema":"kanso.macro_recurrence_prestate.v1","protocol":"docs/MACRO_RECURRENCE_PRESTATE_PROTOCOL_20261207.md","noaa":noaa(),"new_sealed_endpoints":0}
    # Write RWI result before independent-source access.
    (OUT/"noaa_summary.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    try:
        result["gpp"]=gpp()
    except Exception as e:
        result["gpp"]={"status":"unresolved_source_or_schema","error":str(e)}
        traceback.print_exc()
    (OUT/"summary.json").write_text(json.dumps(result,allow_nan=False,indent=2)+"\n")
    # Keep logs small: full per-stratum tables remain downloadable artifact.
    slim={"schema":result["schema"],"noaa":{k:v for k,v in result["noaa"].items() if k!="references"}}
    slim["noaa"]["references"]={}
    for ref,rr in result["noaa"]["references"].items():
        slim["noaa"]["references"][ref]={}
        for reg,v in rr.items():
            slim["noaa"]["references"][ref][reg]={k:v[k] for k in ["all","first_run_deficit","gap","single_year_gap1_vs_3plus","common_cell_gap1_vs_3plus","at_recurrence"]}
    slim["gpp"]=result["gpp"]
    # Full machine-readable result written; compress log output to only key estimates for GPP.
    if "metrics" in slim["gpp"]:
        for m,r in slim["gpp"]["metrics"].items():
            for k,v in r["reference"].items():
                if isinstance(v["recurrence"],dict) and "all" in v["recurrence"]:
                    v["recurrence"]={g:{"all":a.get("all")} for g,a in v["recurrence"].items()}
    print("MACRO_RECURRENCE_JSON",json.dumps(slim,allow_nan=False),flush=True)
