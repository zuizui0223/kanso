"""Exact original species drought-tolerance join and fixed adult panel interaction model."""
import hashlib,io,json,re,traceback
from pathlib import Path
import numpy as np
import pandas as pd
from analyze_macro_size_structure import fixed,adult,one,wt,support,enough,quant,stats
from analyze_macro_adult_tree_pathways import write
O=Path("build/trait_analysis");O.mkdir(parents=True,exist_ok=True)
STATES=set("AL KY ME MI MO NC NY OH PA SC WI".split())
FIELDS=["N","S","R","M"]
MODS=["logstock","large_fraction","mean_tolerance","size_tolerance_difference"]
MIN_IQR=np.array([.05,.02,.05,.05])
def norm(v):
    return " ".join(str(v).strip().casefold().split())
def name(v):
    v=norm(v)
    return v if re.fullmatch(r"[a-z][a-z-]* [a-z][a-z-]*",v) and v.split()[1] not in {"sp","spp","species","unknown"} else None
def source():
    p=one("build/trait_source","appendix-A.htm");raw=p.read_bytes()
    assert hashlib.md5(raw).hexdigest()=="eb69d0ae4d60e743e56ba4e828d422cc"
    assert hashlib.sha256(raw).hexdigest()=="e91b256ec92c7879ad7bb85d86157660760ce30dd7f4bfed763244d2c7968d1f"
    tables=pd.read_html(io.BytesIO(raw),flavor="lxml")
    assert len(tables)==1
    t=tables[0];assert t.shape==(807,9) and list(t.iloc[0,[0,1,7]])==["Species","Aggregate species","Drought tolerance"]
    t=t.iloc[1:].copy()
    t["name"]=t[0].map(name)
    t["aggregate"]=t[1].map(norm).ne("n")
    def score(v):
        s="".join(str(v).split())
        z=re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)(?:±[0-9]+(?:\.[0-9]+)?)?",s)
        return float(z.group(1)) if z else np.nan
    t["score"]=t[7].map(score)
    valid=t.name.notna()&~t["aggregate"]&t.score.between(1,5)
    u=t.loc[valid,["name","score"]]
    counts=u.groupby("name").score.nunique()
    ambiguous=counts[counts>1].index
    u=u[~u.name.isin(ambiguous)].drop_duplicates("name")
    ref=one("build/trait_source","ref_species.csv")
    d=pd.read_csv(ref,dtype={"SPCD":str})
    assert len(d)==2697 and {"SPCD","GENUS","SPECIES"}<=set(d)
    d["name"]=(d.GENUS.fillna("")+" "+d.SPECIES.fillna("")).map(name)
    d=d[d.name.notna()&d.SPCD.str.fullmatch(r"\d+").fillna(False)].copy()
    g=d.groupby("SPCD").name.nunique();bad=g[g>1].index
    d=d[~d.SPCD.isin(bad)].drop_duplicates("SPCD")
    d=d.merge(u,on="name",how="left",validate="many_to_one")
    d.to_csv(O/"species_crosswalk.csv",index=False)
    audit={"original_rows":len(t),"not_exact_binomial":int(t.name.isna().sum()),"aggregate_entries":int(t["aggregate"].sum()),"unparsed_scores":int(t.score.isna().sum()),"outside_1_5":int((t.score.notna()&~t.score.between(1,5)).sum()),"out_of_range_examples":t.loc[t.score.notna()&~t.score.between(1,5),[0,7]].head(12).to_numpy().tolist(),"eligible_unique_species":len(u),"ambiguous_trait_names":list(ambiguous),"eligible_reference_codes":len(d),"ambiguous_reference_codes":list(bad),"matched_reference_codes":int(d.score.notna().sum()),"reference_csv_sha256":hashlib.sha256(ref.read_bytes()).hexdigest()}
    return d,audit
def get_data():
    a=fixed();old=adult()
    audits=[];parts=[]
    for p in sorted(Path("build/composition").rglob("audit.json")):
        j=json.loads(p.read_text());audits.append(j)
        if j["status"]!="completed":continue
        s=pd.read_csv(p.parent/"composition.csv",dtype={"pair":str,"spcd":str,"size":str,"interval":str})
        assert s.pair.nunique()==j["pairs"]==int(old.state.eq(j["state"]).sum())
        assert set(s.pair)==set(old.loc[old.state.eq(j["state"]),"pair"])
        assert not s.duplicated(["pair","interval","spcd","size"]).any()
        s["state"]=j["state"];parts.append(s)
    assert len({j["state"] for j in audits})==len(audits)
    assert parts,"no completed states"
    z=pd.concat(parts,ignore_index=True)
    assert set(z["size"])=={"small","large"} and set(z.interval)=={"early","late"}
    assert np.isfinite(z[["starting_biomass","dead_starting_biomass","duration"]]).all().all()
    assert z.starting_biomass.ge(0).all() and z.dead_starting_biomass.ge(0).all() and (z.dead_starting_biomass<=z.starting_biomass+1e-8).all() and z.duration.gt(0).all()
    d=old[old.pair.isin(z.pair)].copy()
    d=d.merge(a[["pair","date0","early_fraction"]],on="pair",validate="one_to_one")
    assert len(d)==z.pair.nunique()
    for label,i in [("early",0),("late",1)]:
        q=z[z.interval.eq(label)].copy();q["rate"]=q.dead_starting_biomass/q.duration
        b=q.groupby("pair").starting_biomass.sum()
        assert len(b)==len(d) and np.allclose(b.loc[d.pair],d[f"B{i}"],atol=1e-7,rtol=0)
        for size in ["large","small"]:
            b=q[q["size"].eq(size)].groupby("pair").rate.sum().reindex(d.pair,fill_value=0)
            assert np.allclose(b,d[f"M_{size}_{label}"],atol=1e-7,rtol=0)
    return z,d,audits
def composition(z,d,ref):
    z=z.merge(ref[["SPCD","name","score"]],left_on="spcd",right_on="SPCD",how="left",validate="many_to_one")
    z["covered"]=np.where(z.score.notna(),z.starting_biomass,0.)
    z["score_mass"]=z.starting_biomass*z.score.fillna(0.)
    z["low_mass"]=np.where(z.score.lt(3),z.starting_biomass,0.)
    early=z[z.interval.eq("early")]
    p=early.groupby(["pair","size"])[["starting_biomass","covered","score_mass","low_mass"]].sum().unstack(fill_value=0)
    p.columns=["_".join(x) for x in p.columns]
    p=p.reset_index()
    k=d.merge(p,on="pair",validate="one_to_one")
    assert np.allclose(k.starting_biomass_large+k.starting_biomass_small,k.B0,atol=1e-7,rtol=0)
    k["large_fraction"]=k.starting_biomass_large/k.B0
    k["coverage"]=(k.covered_large+k.covered_small)/k.B0
    for size in ["large","small"]:
        k["coverage_"+size]=k["covered_"+size]/k["starting_biomass_"+size]
        k["tolerance_"+size]=k["score_mass_"+size]/k["covered_"+size]
    k["mean_tolerance"]=(k.score_mass_large+k.score_mass_small)/(k.covered_large+k.covered_small)
    k["size_tolerance_difference"]=k.tolerance_large-k.tolerance_small
    k["low_large_share_min"]=k.low_mass_large/k.B0
    k["low_large_share_max"]=(k.low_mass_large+k.starting_biomass_large-k.covered_large)/k.B0
    k["logstock"]=np.log1p(k.B0)
    k["eligible"]=k.coverage.ge(.8)&k.coverage_large.ge(.8)&k.coverage_small.ge(.8)&k.starting_biomass_large.gt(1e-8)&k.starting_biomass_small.gt(1e-8)&np.isfinite(k[MODS]).all(axis=1)
    return z,k
def summary(k):
    if not len(k):return {}
    w=wt(k)
    keys=["coverage","large_fraction","low_large_share_min","low_large_share_max"]
    for c in ["coverage_large","coverage_small","tolerance_large","tolerance_small","mean_tolerance","size_tolerance_difference"]:
        if np.isfinite(k[c]).all():keys.append(c)
    res={c:float(np.average(k[c],weights=w)) for c in keys}
    res["ratio_covered_total_mass"]=float(np.average(k.covered_large+k.covered_small,weights=w)/np.average(k.B0,weights=w))
    for size in ["large","small"]:
        res["ratio_covered_mass_"+size]=float(np.average(k["covered_"+size],weights=w)/np.average(k["starting_biomass_"+size],weights=w))
    return res
def model(d):
    cells=sorted(d.cell.unique());ix={c:i for i,c in enumerate(cells)}
    rng=np.random.default_rng(28420261209)
    draws=rng.multinomial(len(cells),np.ones(len(cells))/len(cells),size=1000) if cells else np.empty((1000,0))
    ret={};points=[];boots=[];used=set()
    labels=["exposure_at_medians"]+MODS
    indices=[1,6,7,8,9]
    def solve(A,H):
        if np.linalg.matrix_rank(A)<A.shape[0]:return None
        return np.linalg.solve(A,H)[indices]
    for code,p in d.groupby("province"):
        s=support(p);s["status"]="insufficient_support";ret[str(code)]=s
        if not enough(s):continue
        if p.groupby("pltID").cell.nunique().max()!=1:s["status"]="ambiguous_plot_cells";continue
        q=np.quantile(p[MODS].to_numpy(float),[.25,.5,.75],axis=0);iqr=q[2]-q[0]
        s["modifier_IQR"]={c:float(v) for c,v in zip(MODS,iqr)}
        if (iqr<MIN_IQR).any():s["status"]="insufficient_modifier_variation";continue
        m=(p[MODS].to_numpy(float)-q[1])/iqr;x=p.x.to_numpy(float)
        X=np.column_stack([np.ones(len(p)),x,m,x[:,None]*m,p.early_fraction/.2,(p.date0-2010)/10,p.duration,p.midgap])
        y=p[FIELDS].to_numpy(float);w=wt(p)
        assert np.allclose(y[:,0],y[:,1]+y[:,2]-y[:,3],atol=1e-7,rtol=0)
        n=X.shape[1];local=sorted(p.cell.unique());ii=[ix[c] for c in local]
        A=np.zeros((len(local),n,n));H=np.zeros((len(local),n,len(FIELDS)))
        for j,c in enumerate(local):
            v=p.cell.to_numpy()==c;A[j]=X[v].T@(X[v]*w[v,None]);H[j]=X[v].T@(y[v]*w[v,None])
        pt=solve(A.sum(0),H.sum(0))
        if pt is None:s["status"]="rank_failure";continue
        chk=np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w[:,None]),rcond=None)[0][indices]
        assert np.allclose(pt,chk,atol=1e-6,rtol=1e-6)
        BA=np.einsum("ri,ijk->rjk",draws[:,ii],A);BH=np.einsum("ri,ijk->rjk",draws[:,ii],H)
        b=np.full((1000,len(labels),len(FIELDS)),np.nan)
        for j in range(1000):
            v=solve(BA[j],BH[j])
            if v is not None:b[j]=v
        good=np.isfinite(b).all(axis=(1,2));s["valid_draws"]=int(good.sum())
        if good.sum()<900:s["status"]="bootstrap_support_failure";continue
        assert np.allclose(pt[:,0],pt[:,1]+pt[:,2]-pt[:,3],atol=1e-6,rtol=0)
        assert np.allclose(b[good,:,0],b[good,:,1]+b[good,:,2]-b[good,:,3],atol=1e-5,rtol=0)
        s["status"]="estimated"
        s["coefficients"]={label:{f:stats(pt[i,j],b[:,i,j]) for j,f in enumerate(FIELDS)} for i,label in enumerate(labels)}
        points.append(pt);boots.append(b);used.update(local)
    overall={"status":"insufficient_support","provinces":len(points),"unique_cells":len(used)}
    if len(points)>=4 and len(used)>=30:
        p=np.stack(points);b=np.stack(boots);v=np.isfinite(b).all(axis=(0,2,3));overall["valid_draws"]=int(v.sum())
        if v.sum()>=900:
            pt=p.mean(0);bb=b[:,v].mean(0);loo=(p.sum(0)-p)/(len(p)-1)
            overall.update(status="estimated",coefficients={label:{f:stats(pt[i,j],bb[:,i,j])|{"leave_one_province_out_point_range":[float(loo[:,i,j].min()),float(loo[:,i,j].max())]} for j,f in enumerate(FIELDS)} for i,label in enumerate(labels)})
    return {"provinces":ret,"equal_province_summary":overall}
def main():
    ref,audit=source();z,d,states=get_data();z,k=composition(z,d,ref)
    good=k[k.eligible].copy()
    out={"schema":"kanso.species_size_tolerance_interaction.v1","status":"exploratory","source":audit,"state_audits":states,"missing_states":sorted(STATES-{a["state"] for a in states if a["status"]=="completed"}),"available":support(k),"eligible":support(good),"composition_rows":len(z),"observed_species_codes":int(z.spcd.nunique()),"observed_matched_codes":int(z.loc[z.score.notna(),"spcd"].nunique()),"unmatched_codes":sorted(z.loc[z.score.isna(),"spcd"].unique().tolist()),"coverage_all":summary(k),"eligible_composition":summary(good),"coverage_by_province":{},"new_confirmatory_endpoints":0}
    for code,p in k.groupby("province"):
        g=p[p.eligible];out["coverage_by_province"][str(code)]={"available":support(p),"eligible":support(g),"coverage":summary(p),"composition":summary(g)}
    k[["pair","pltID","state","province","cell","eligible"]+MODS+["coverage","coverage_large","coverage_small","low_large_share_min","low_large_share_max"]].to_csv(O/"pair_trait_coverage.csv",index=False)
    write(O/"coverage_before_model.json",out)
    if len(good):out.update(model(good))
    else:out["status"]="insufficient_coverage"
    write(O/"summary.json",out);print("TRAIT_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
