"""Recompute PPIC cutoff search, SRPS archive validation and RMST bounds."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import csv, io, json, pickle, re, tarfile, zipfile
from urllib.request import Request, urlopen

import numpy as np
from scipy import stats
from numpy._core.multiarray import _reconstruct

SOURCE = json.loads(Path(__file__).with_name("sources.json").read_text())
PLOT = [[(48, 53, ".00422"), (40, 61, ".02090")],
        [(34, 125, ".02908"), (139, 20, ".05260")]]
ENDPOINTS = (("OS", "status"), ("DFS", "recurrence"))
B = 10_000

class ArchiveData(pickle.Unpickler):
    """The frozen pickle's only three referenced constructors are from NumPy."""
    def find_class(self, module, name):
        return {("numpy.core.multiarray", "_reconstruct"):_reconstruct,
                ("numpy","dtype"):np.dtype,
                ("numpy","ndarray"):np.ndarray}[(module,name)]
    def persistent_load(self, pid):
        raise ValueError("Archive contains an unexpected persistent object")

def load_inputs(path):
    out={}
    for name, info in SOURCE["frozen"].items():
        if path:
            raw=(path/name).read_bytes()
        else:
            req=Request(info["url"],headers={"User-Agent":"published-survival-statistics-audit/1.0"})
            with urlopen(req,timeout=90) as f:
                raw=f.read()
        if sha256(raw).hexdigest()!=info["sha256"]:
            raise ValueError(f"Frozen source changed: {name}")
        out[name]=raw
    return out

def logrank_group(t,e,Z):
    """Risk-set statistic for a multi-group log-rank test, df=number of groups-1."""
    ix=np.argsort(t,kind="stable")
    _,starts,inv=np.unique(t[ix],return_index=True,return_inverse=True)
    n=len(t)-starts
    de=np.bincount(inv,weights=e[ix])
    risk=np.cumsum(Z[ix][::-1],axis=0)[::-1][starts]
    q=np.divide(de*(n-de),n*n*(n-1),where=n>1,out=np.zeros_like(de))
    E=(risk*(de/n)[:,None]).sum(axis=0)
    V=np.diag((risk*(q*n)[:,None]).sum(axis=0)) - (risk.T*q)@risk
    U=(Z*e[:,None]).sum(axis=0)-E
    z=U[:-1]@np.linalg.pinv(V[:-1,:-1])@U[:-1]
    return float(stats.chi2.sf(z,Z.shape[1]-1))

def prep_binary(t,e):
    """Vectorized same risk-set statistic for fixed candidate 2-group memberships."""
    order=np.argsort(t,kind="stable")
    _,starts,g=np.unique(t[order],return_index=True,return_inverse=True)
    deaths=np.bincount(g,weights=e[order])
    n=len(t)-starts
    v=np.divide(deaths*(n-deaths),n*n*(n-1),where=n>1,out=np.zeros_like(deaths))
    event=e.astype(bool)
    def calc(Z):
        one=np.cumsum(Z[order][::-1],axis=0)[::-1][starts]
        obs=Z[event].sum(axis=0)
        exp=(one*(deaths/n)[:,None]).sum(axis=0)
        var=(one*(n[:,None]-one)*v[:,None]).sum(axis=0)
        chi=np.divide((obs-exp)**2,var,where=var>0,out=np.zeros_like(var))
        return stats.chi2.sf(chi,1)
    return calc

def finite_p_interval(k, b):
    I=stats.binomtest(int(k),b).proportion_ci(.95,method="exact")
    return [float(I.low),float(I.high)]

def ppic(cohorts,which):
    result={}
    used={}
    for ia,x in enumerate(cohorts):
        name=x["label"]
        vals=x["data"][:,x["protes"].index(which)]
        s=np.sort(vals);n=len(vals)
        cut=np.arange(int(.1*n),int(.9*n))
        Z=(vals[:,None]>s[cut][None,:]).astype(float)
        endpoints=[prep_binary(x[t],x[e]) for t,e in ENDPOINTS]
        ps=np.asarray([f(Z) for f in endpoints])
        minima=ps.min(axis=1)
        vals_perm=np.zeros((B,2))
        rng=np.random.RandomState(310520+ia)
        for i in range(B):
            perm=Z[rng.permutation(n)]
            vals_perm[i]=[f(perm).min() for f in endpoints]
        rec={}
        for i,(ep,ev) in enumerate(ENDPOINTS):
            j=int(ps[i].argmin()); z=Z[:,j]
            med=vals>np.median(vals)
            low=int(np.sum(z==0)); hi=int(np.sum(z==1))
            assert (low,hi,f"{ps[i,j]:.5f}".lstrip("0"))==PLOT[ia][i]
            assert abs(logrank_group(x[ep],x[ev],np.column_stack([1-z,z]))-ps[i,j])<1e-12
            min_count=int((vals_perm[:,i]<=ps[i,j]).sum())
            both_count=int((vals_perm.min(axis=1)<=ps[i,j]).sum())
            rec[ep]={"published_low_high_n":[low,hi],"candidate_index_zero_based":int(cut[j]),
                     "raw_minimum_p":float(ps[i,j]),"n_events":int(sum(x[ev])),
                     "median_split_n":[int((~med).sum()),int(med.sum())],
                     "fixed_median_raw_p":float(endpoints[i](med[:,None])[0]),
                     "same_cut_grid_exceedances":min_count,"same_cut_grid_add_one_p":(min_count+1)/(B+1),
                     "same_grid_mc_binomial_interval":finite_p_interval(min_count,B),
                     "same_cut_grid_and_two_endpoints_exceedances":both_count,
                     "same_cut_grid_and_two_endpoints_add_one_p":(both_count+1)/(B+1)}
            if ia==0:
                used[ep]=low/n
            else:
                target=int(np.floor(used[ep]*n+.5))
                zz=vals>s[target-1]
                rec[ep]["jiang_low_fraction_then_frozen_in_gao"]={
                    "jiang_low_fraction":used[ep],"gao_low_high":[int((~zz).sum()),int(zz.sum())],
                    "gao_p":float(endpoints[i](zz[:,None])[0])}
        result[name]={"n":n,"grid_requested_positions":len(cut),
                      "distinct_cutpoint_partitions":len(set(s[cut])),"endpoints":rec}
    return result

def fold_membership(raw, cohorts):
    groups=defaultdict(dict)
    reported={}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:") as T:
        for m in T.getmembers():
            match=re.fullmatch(r"data/model_explaination/models/seed(\d+)/([^/]+)/(?:fold-(\d+)\.csv|(results\.csv))",m.name)
            if not match:
                continue
            seed,meth,fold,agg=match.groups()
            if meth.startswith("SRPS_"): model="SRPS"
            elif meth.startswith("SourceOnly_"): model="DNN"
            else:continue
            key=(model,int(seed))
            parsed=list(csv.DictReader(io.StringIO(T.extractfile(m).read().decode())))
            if fold is not None:
                groups[key][int(fold)]=parsed
            else:
                assert len(parsed)==1
                reported[key]=parsed[0]

    expected={}
    for seed in range(5):
        rng=np.random.RandomState(seed)
        for j,cohort in enumerate(cohorts):
            ids=np.arange(len(cohort["patients"])); labels=np.zeros(len(ids),int)
            for k in range(4):
                remaining=ids[labels==0]
                pick=rng.choice(remaining,int(len(remaining)/(5-k)),replace=False)
                labels[pick]=k+1
            for fold in range(5):
                expected[seed,fold,j]={str(one) for one,f in zip(cohort["patients"],labels) if f==fold}

    diffs=[]; matched=0
    for (name,seed),folds in groups.items():
        assert len(folds)==5
        for fold,parsed in folds.items():
            for j in range(2):
                keys=[r["patients"] for r in parsed if int(float(r["cohort"]))==j]
                assert len(keys)==len(set(keys)) and set(keys)==expected[seed,fold,j]
            matched+=1
        if (name,seed) in reported:
            for j, cohort in enumerate(cohorts):
                allr=[r for group in folds.values() for r in group if int(float(r["cohort"]))==j]
                a=np.array([int(r["assignment"]) for r in allr])
                Z=(a[:,None]==np.unique(a)).astype(float)
                for time,event in ENDPOINTS:
                    t=np.array([float(r[time]) for r in allr]);e=np.array([float(r[event]) for r in allr])
                    p=logrank_group(t,e,Z); col=cohort["label"]+"_"+time+"_Log-rank score"
                    diffs.append(abs(-np.log10(p)-float(reported[name,seed][col])))
    assert matched==50 and len(diffs)==20 and max(diffs)<1e-10
    return {"seed_fold_method_files_matching_public_split":matched,
            "matched_archived_logrank_scores":len(diffs),"largest_abs_logrank_score_difference":float(max(diffs))}

def author_rmst(t,e,tau=60):
    times=np.unique(t); y=1.;a=0.;start=0.
    for u in times:
        if u<=tau:
            a+=y*(u-start)
        y*=1-e[t==u].sum()/(t>=u).sum()
        start=u
    if t.max()<tau:
        a+=y*(tau-start)
    return float(a)

def correct_rmst(t,e,tau=60):
    """Kaplan–Meier integral, independent clipped-to-tau step representation."""
    times=np.unique(t[e==1]);times=times[times<tau]
    start=0.; area=0.;y=1.
    for u in times:
        area+=y*(u-start)
        y*=1-(e[t==u].sum()/(t>=u).sum())
        start=u
    return float(area+y*(tau-start))

def horizon(D, code):
    programs={"utils":code["data_utils.py"],"trainer":code["train_models.py"],
              "figure":code["viz_utils.py"]}
    u=programs["utils"];t=programs["trainer"];v=programs["figure"]
    assert "if end_time <= clip_time:" in u and "if np.amax(times) < clip_time:" in u
    assert "return  np.diff(rmst_list[::-1])" in u and "r = np.amin(delta_rmst)/10." in u
    assert "r = (data_utils.get_reward(OS, status, a_sample, args.subtype_num)" in t
    assert "if valid_best_r < valid_mean_r and epoch > start_save_ep" in t
    assert "range(int(0.1 * len(data)), int(0.9 * len(data)))" in v
    assert "assignments[data > thresh] = 1" in v
    fixture=((np.array([62.,70.]),np.array([0,0])),
             (np.array([20.,45.]),np.array([1,0])),
             (np.array([10.,30.]),np.array([1,0])))
    rel=[author_rmst(t,e) for t,e in fixture]; ref=[correct_rmst(t,e) for t,e in fixture]
    assert rel==[0.,40.,35.] and ref==[60.,40.,35.]
    small=(np.array([20.,59.]),np.array([1,0]))
    assert author_rmst(*small)==correct_rmst(*small)==40
    base={}
    for label,V in D.items():
        s={}
        for x in V:
            s[x["label"]]={T:{"n":len(x[T]),"over_60":int((x[T]>60).sum()),
                             "exact_60_observed_events":int(((x[T]==60)&(x[E]==1)).sum()),
                             "whole_cohort_rmst_error_at_tau_60":abs(author_rmst(x[T],x[E])-correct_rmst(x[T],x[E]))}
                          for T,E in ENDPOINTS}
        base[label]=s
    return {"synthetic_code_rmst":rel,"synthetic_exact_rmst":ref,
            "synthetic_code_reward":float(min(np.diff(rel[::-1]))/10),
            "synthetic_exact_reward":float(min(np.diff(ref[::-1]))/10),
            "true_cutoff_60_audit":base,
            "control_followup_all_within_tau_rmst":40.}

def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    raw=load_inputs(a.source_dir)
    with tarfile.open(fileobj=io.BytesIO(raw["author-data-download"]),mode="r:") as z:
        cohort,z1,z2=ArchiveData(io.BytesIO(z.extractfile("data/all_datasets_linux.p").read())).load()
    with zipfile.ZipFile(io.BytesIO(raw["code.zip"])) as z:
        rev=SOURCE["author_commit"]
        s={n:z.read(f"SRPS-{rev}/scripts_py/{n}").decode()
           for n in ("data_utils.py","train_models.py","viz_utils.py")}
    out={"reproduced_ppic_fig5d":ppic(cohort["HCC-Jiang2Gao"],z1["PPIC"]),
         "fold_and_against_archived_metrics":fold_membership(raw["author-data-download"],cohort["HCC-Jiang2Gao"]),
         "rmst_implementation_range":horizon(cohort,s)}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
