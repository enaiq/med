#!/usr/bin/env python3
"""Sensitivity checks on missingness, subfamilies and statistic rescaling (NumPy/SciPy)."""
import argparse
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.special import fdtrc, stdtr
import verify

N = 156
DF_SEARCH = np.arange(1,N)
ATOL = 1e-11

def calibrate_correlations(rows):
    r=np.asarray([float(x["statistic"]) for x in rows])[None,:]
    p=np.asarray([float(x["p_raw"]) for x in rows])
    df=DF_SEARCH[:,None]
    t=np.abs(r)*np.sqrt(df/(1-r*r))
    ee=np.max(np.abs(2*stdtr(df,-t)-p[None,:]),axis=1)
    ii=np.nonzero(ee<=ATOL)[0]
    assert len(ii)==1
    d=int(DF_SEARCH[ii[0]])
    return dict(df=d,max_abs_p_error=float(ee[ii[0]]),implied_n_with_four_effective_adjustors=d+4+2,
                all_integer_df_tested=[1,N-1],tolerance=ATOL)

def calibrate_f(rows):
    f=[float(x["statistic"]) for x in rows]
    p=np.asarray([float(x["p_raw"]) for x in rows])
    ndf,ddf=np.meshgrid(DF_SEARCH,DF_SEARCH)
    mask=(ndf+ddf)<=N-1
    ndf,ddf=ndf[mask],ddf[mask]
    ok=np.abs(fdtrc(ndf,ddf,f[0])-p[0])<=ATOL
    ndf,ddf=ndf[ok],ddf[ok]
    ee=np.max(np.abs(fdtrc(ndf[:,None],ddf[:,None],np.asarray(f)[None,:])-p[None,:]),axis=1)
    ii=np.nonzero(ee<=ATOL)[0]
    assert len(ii)==1
    j=ii[0]
    return dict(df_num=int(ndf[j]),df_resid=int(ddf[j]),max_abs_p_error=float(ee[j]),
                all_integer_df_pair_constraints="df_num >= 1, df_resid >= 1, sum <= 155",
                tolerance=ATOL)

def hemisphere(name):
    if name.startswith(("L.","L_")) or name.endswith("_L"):return "L"
    if name.startswith(("R.","R_")) or name.endswith("_R"):return "R"
    raise ValueError(name)

def cerebellum_label(name):
    return name.startswith("Cerebelum_")

def subgroup(rows, grp, is_correlation):
    groups=defaultdict(list)
    for line in rows: groups[grp(line["region"])].append(line)
    pair=inv=0
    for g in groups.values():
        n,bad=verify.comparisons(g,is_correlation)
        pair+=n;inv+=len(bad)
    return dict(region_counts={str(k):len(v) for k,v in groups.items()},compared=pair,inversions=inv)

def quote_rescaling(f_braak):
    # Constructive possibility, not a fitted or proposed reconstruction of the paper.
    a,b=[next(x for x in f_braak if x["xlsx_row"]==i) for i in (167,162)]
    assert a["statistic"]<b["statistic"]
    mu=Decimal("1")
    sg_a,sg_b=Decimal(".5"),Decimal("1")
    z0=(a["statistic"]-mu)/sg_a
    z1=(b["statistic"]-mu)/sg_b
    maxima=[Decimal(1)]*922+[Decimal(2)]*27+[Decimal(4)]*51
    p0=Decimal(sum(x>z0 for x in maxima))/len(maxima)
    p1=Decimal(sum(x>z1 for x in maxima))/len(maxima)
    assert z0>z1 and [p0,p1]==[Decimal(".051"),Decimal(".078")]
    return dict(scope="Illustration only; synthetic maximum values and arbitrary region-specific scales.",
                first_row=a["xlsx_row"],second_row=b["xlsx_row"],same_offset=mu,regional_scales=[sg_a,sg_b],
                displayed_F=[a["statistic"],b["statistic"]],latent_scores=[z0,z1],
                synthetic_maxima_frequency={"1":922,"2":27,"4":51},resulting_tail_p_values=[p0,p1])

def run(src_dir):
    groups={key:verify.extract(key,verify.load(key,src_dir)) for key in ("S4","S5")}
    out={}
    for k, fams in groups.items():
        c=k=="S4"
        fn=calibrate_correlations if c else calibrate_f
        report={}
        for v,rr in fams.items():
            alternative=sorted(rr,key=lambda a:a["p_raw"],reverse=True)
            expected=sorted(rr,key=lambda a:verify.cf(a,c))
            assert alternative==expected
            report[v]=dict(
                raw_formula=fn(rr),same_order_for_negative_log_p_raw=(alternative==expected),
                hemisphere=subgroup(rr,hemisphere,c), cerebellum_prefix=subgroup(rr,cerebellum_label,c),
                side_and_prefix=subgroup(rr,lambda n:(hemisphere(n),cerebellum_label(n)),c))
        total={
            n:{a:sum(x[n][a] for x in report.values()) for a in ("compared","inversions")}
            for n in ("hemisphere","cerebellum_prefix","side_and_prefix")
        }
        out[k]=dict(families=report,subgroup_totals=total)
    ddfs={x["raw_formula"]["df_resid"] for x in out["S5"]["families"].values()}
    assert ddfs=={116}
    f_total=sum(x["raw_formula"]["df_num"] for x in out["S5"]["families"].values())
    inferred_linear_model_n=next(iter(ddfs))+f_total+1
    assert inferred_linear_model_n==156
    assert out["S4"]["subgroup_totals"]["hemisphere"]["inversions"]==149
    assert out["S5"]["subgroup_totals"]["hemisphere"]["inversions"]==1210
    return dict(doi="10.1186/s40035-026-00603-y",paper_n=N,
                raw_correlation_effective_covariates=4,note="Degrees of freedom constrain published conventional parametric P values, not the identities of participants or the permutation pipeline.",
                observations_inferred_if_full_rank_anova_with_intercept=inferred_linear_model_n,
                anova_predictor_df_sum=f_total,analyses=out,arbitrary_studentization_example=quote_rescaling(groups["S5"]["Braak"]))

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--source-dir",type=Path)
    a.add_argument("--output",type=Path)
    args=a.parse_args()
    s=json.dumps(run(args.source_dir),ensure_ascii=False,indent=2,default=str)
    if args.output: args.output.write_text(s+"\n")
    else: print(s)
