#!/usr/bin/env python3
"""Recalculate the published CTC aggregate tables. Python 3 + SciPy + NumPy.

By default no network, no individual data, no raw image redistribution.
"""
from collections import Counter
from decimal import Decimal as D
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm, spearmanr, t


def clean(v):
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (tuple, list)):
        return [clean(x) for x in v]
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return round(float(v), 9)
    return v


def exact_group(rows):
    a, b, c, d = map(sum, zip(*rows))
    return {
        "studies": len(rows),
        "count": [a, b, c, d],
        "participant_weighted_sensitivity": a / (a + c),
        "participant_weighted_specificity": d / (b + d),
        "study_equal_sensitivity": np.mean([a/(a+c) for a,b,c,d in rows]),
        "study_equal_specificity": np.mean([d/(b+d) for a,b,c,d in rows]),
        "logit_DL_sensitivity": random_effects([(a, c) for a,b,c,d in rows]),
        "logit_DL_specificity": random_effects([(d, b) for a,b,c,d in rows]),
    }


def random_effects(cells):
    # Separate outcome-specific logit pooling. 0.5 added to each cell
    # only when one of those two cells is zero. Not the published GLMM.
    counts = [(a+.5,b+.5) if min(a,b)==0 else (a,b) for a,b in cells]
    y = np.array([log(a/b) for a,b in counts])
    v = np.array([1/a+1/b for a,b in counts])
    w = 1/v
    q = np.sum(w*(y-np.average(y,weights=w))**2)
    tau2 = max(0, (q-len(y)+1)/(sum(w)-sum(w*w)/sum(w)))
    w = 1/(v+tau2)
    center = np.average(y,weights=w)
    delta = norm.ppf(.975)/sqrt(sum(w))
    return {"summary_and_normal_CI":[1/(1+exp(-z)) for z in
                                     (center,center-delta,center+delta)],
            "between_study_variance_logit":float(tau2)}


def spearman(rows):
    a,b,c,d = np.asarray(rows).T
    r,p = spearmanr(a/(a+c), d/(b+d))
    return {"r":r,"p_two_sided":p}


def deeks(rows, correction):
    records = np.asarray(rows, dtype=float)
    ess = np.array([4*(a+c)*(b+d)/(a+b+c+d) for a,b,c,d in records])
    if correction=="only_zero_studies":
        records[np.any(records==0,axis=1)] += .5
    elif correction=="all_studies":
        records += .5
    a,b,c,d = records.T
    y = np.log(a*d/(b*c))
    x = np.column_stack((np.ones(len(y)),ess**-.5))
    cross = x.T @ (ess[:,None]*x)
    coef = np.linalg.solve(cross,x.T @ (ess*y))
    residual = y-x@coef
    df = len(y)-2
    var = (sum(ess*residual**2)/df)*np.linalg.inv(cross)
    se = sqrt(var[1,1])
    delta = t.ppf(.975,df)*se
    return {"slope":coef[1],"p_two_sided":2*t.sf(abs(coef[1])/se,df),
            "slope_CI":[coef[1]-delta,coef[1]+delta]}


def yu_audit(raw):
    data = raw["yu_table1_table2"]
    reports = {}
    for idx,key in [(3,"six_mm"),(4,"ten_mm")]:
        rows = [r[idx] for r in data["rows"] if r[idx] is not None]
        a,b,c,d=map(sum,zip(*rows))
        printed=data["printed_totals"][key]
        tags=data["rows"]
        remain=[r for r in tags if r[idx] is not None]
        det={
            "printed_total":printed,
            "sum_of_study_rows":[a,b,c,d],
            "sum_minus_printed":[n-p for n,p in zip([a,b,c,d],printed)],
            "n":a+b+c+d,
            "printed_total_sensitivity":printed[0]/(printed[0]+printed[2]),
            "printed_total_specificity":printed[3]/(printed[3]+printed[1]),
            "participant_weighted_sensitivity":a/(a+c),
            "participant_weighted_specificity":d/(b+d),
            "printed_spearman_r":data["printed_spearman"][key],
            "recomputed_spearman":spearman(rows),
            "deeks_log_DOR":{x:deeks(rows,x) for x in ("only_zero_studies","all_studies")},
        }
        scopes = {
            "printed_footnote_partial_as_yes": lambda name,mark: mark!="no",
            "pineau_iodinated_fluid_reclassified": lambda name,mark: mark!="no" or name=="Pineau 2003",
        }
        for k,fn in scopes.items():
            yy=[r[idx] for r in remain if fn(r[0],r[2])]
            nn=[r[idx] for r in remain if not fn(r[0],r[2])]
            sy, sn = exact_group(yy), exact_group(nn)
            det[k]={"tagged":sy, "untagged":sn, "tagged_minus_untagged":{
                "participant_weighted_sensitivity":sy["participant_weighted_sensitivity"]-sn["participant_weighted_sensitivity"],
                "study_equal_sensitivity":sy["study_equal_sensitivity"]-sn["study_equal_sensitivity"],
                "logit_DL_sensitivity":sy["logit_DL_sensitivity"]["summary_and_normal_CI"][0]-sn["logit_DL_sensitivity"]["summary_and_normal_CI"][0],
            }}
        if key=="ten_mm":
            excluded={r[0]:deeks(rows[:i]+rows[i+1:],"only_zero_studies")["p_two_sided"]
                      for i,r in enumerate(remain)}
            det["deeks_only_zero_leave_one_study_out"]={
                "p_range":[min(excluded.values()),max(excluded.values())],
                "p_below_0_05_count":sum(p<.05 for p in excluded.values()),
                "p_by_excluded_study":excluded}
            det["single_row_four_FP_to_FN_spearman_to_0_33"]=[]
            for i,r in enumerate(remain):
                A,B,C,G=r[idx]
                if B>=4:
                    changed=list(rows)
                    changed[i]=[A,B-4,C+4,G]
                    trial=spearman(changed)
                    if round(trial["r"],2)==.33:
                        det["single_row_four_FP_to_FN_spearman_to_0_33"].append(
                            {"study":r[0],"conditional_cell_change":[A,B-4,C+4,G],**trial})
        reports[key]=det
    reports["table1_study_sample_n"]=sum(r[1] for r in data["rows"])
    reports["table1_tag_label_counts"]=dict(Counter(r[2] for r in data["rows"]))
    reports["Iannaccone_table7_reader2_matches_both"]=all(
        next(r for r in data["rows"] if r[0]=="Iannaccone 2004")[i]
        ==raw["iannaccone_source_table7_reader2"][k]
        for i,k in ((3,"six_mm"),(4,"ten_mm")))
    reports["Pineau_table3_patient_counts_match_both"]=all(
        next(r for r in data["rows"] if r[0]=="Pineau 2003")[i]
        ==raw["pineau_source_table3"][k] for i,k in ((3,"six_mm"),(4,"ten_mm")))
    reports["auc_points_and_intervals"]=raw["yu_auc_intervals"]
    return reports


def lp_stratified_fold_precision(acc,rec,P,N):
    # Relax finite repeated-fold frequencies to any distribution across
    # integer confusion counts for a fold with P positives and N negatives.
    # Rows 1 and 2 constrain 4-digit rounded mean accuracy/recall.
    # For the zero-predicted-positive cell, precision is set to 0.
    cells=[(a,b) for a in range(P+1) for b in range(N+1)]
    a=np.array([(t+N-f)/(P+N) for t,f in cells])
    r=np.array([t/P for t,f in cells])
    p=np.array([t/(t+f) if t+f else 0 for t,f in cells])
    half=.00005
    inequalities=np.stack([a,-a,r,-r])
    ub=[acc+half,-acc+half,rec+half,-rec+half]
    kw=dict(A_ub=inequalities,b_ub=ub,A_eq=[np.ones_like(a)],b_eq=[1],method="highs")
    lo=linprog(p, **kw)
    hi=linprog(-p, **kw)
    assert lo.success and hi.success
    return lo.fun,-hi.fun


def matches(x, value):
    value = D(value)
    half = D(10)**value.as_tuple().exponent/2
    return value-half<=x<=value+half


def xie_balanced_max_additional_check(acc,rec,precision):
    # Lower bound on fraction of TP=0 test folds with a positive
    # prediction (undefined precision never occurs), or including
    # undefined precision set to 0. Each cell is an allowed fold type.
    res={}
    for allow_empty in (True,False):
        cells=[(a,b) for a in range(19) for b in range(19) if a+b or allow_empty]
        a=np.array([(tp+18-fp)/36 for tp,fp in cells])
        r=np.array([tp/18 for tp,fp in cells])
        p=np.array([tp/(tp+fp) if tp+fp else 0 for tp,fp in cells])
        zero=[int(tp==0) for tp,fp in cells]
        ub=np.asarray([acc,-acc,rec,-rec,precision,-precision])+.00005
        lp=linprog(zero,A_ub=[a,-a,r,-r,p,-p],b_ub=ub,
                   A_eq=[np.ones_like(a)],b_eq=[1],method="highs")
        assert lp.success
        res["allowing_no_positive_prediction_precision_zero" if allow_empty else
            "require_at_least_one_positive_prediction_per_fold"]=lp.fun
    witness=[(0,1,8),(12,4,1),(18,0,1),(18,1,12),(18,2,68),(18,4,10)]
    n=sum(m for a,b,m in witness)
    rates=[sum(m*f(a,b) for a,b,m in witness)/n for f in
           (lambda a,b:(a+18-b)/36,lambda a,b:a/18,lambda a,b:a/(a+b))]
    assert n==100 and all(abs(v-w)<=.00005 for v,w in zip(rates,[acc,rec,precision]))
    return {"lower_bound_on_fraction_zero_TP_folds":res,
            "witness_100_balanced_folds_TP_FP_frequency":witness,
            "witness_accuracy_recall_precision":rates}


def xie_audit(raw):
    x=raw["xie"]
    pos=x["positive_images"]
    neg=x["negative_images"]
    npeople=sum(x["positive_people_by_max_size"])
    folds=x["folds"]
    result={
        "positive_people":npeople,
        "maximum_two_pose_full_volume_scans":npeople*x["stated_scans_per_positive_case"],
        "stated_positive_images":pos,
        "image_count_minus_two_pose_full_volume_bound":pos-npeople*x["stated_scans_per_positive_case"],
        "conditional_fold_pair_null": {
            "folds":folds,
            "mean_pairs_in_different_folds_uniform_independent_assignments":npeople*(folds-1)/folds,
            "log10_probability_of_no_crossed_pair_uniform_independent_assignments":-npeople*log(folds,10),
            "mean_pairs_in_different_folds_fixed_36_of_360_unstratified":npeople*(pos+neg-(pos+neg)//folds)/(pos+neg-1)
        },
        "models":{}
    }
    for name,acc,rec,p,auc in x["table1"]:
        pooled=[]
        for a in range(pos+1):
            if not matches(D(a)/pos,rec):
                continue
            for d in range(neg+1):
                if matches(D(a+d)/(pos+neg),acc):
                    b,c=neg-d,pos-a
                    implied=D(a)/(a+b)
                    pooled.append({"cells":[a,b,c,d],"precision":float(implied),
                                   "printed_precision_compatible":matches(implied,p)})
        lo,hi=lp_stratified_fold_precision(float(acc),float(rec),pos//folds,neg//folds)
        result["models"][name]={
            "reported":[float(v) for v in (acc,rec,p,auc)],
            "one_pooled_micro_confusion_candidates":pooled,
            "relaxed_mean_fold_precision_range_balanced_18_18_zero_defined_as_zero":[lo,hi],
            "reported_precision_within_relaxed_range":float(p)+.00005>=lo and float(p)-.00005<=hi,
        }
    result["max_model_macro_counterexample"]=xie_balanced_max_additional_check(.9028,.9167,.8250)
    return result


def wang_audit(raw):
    raw=raw["hydramamba_table10"]
    a,p,s=map(lambda k:list(map(D,raw[k])),("all_exams","prone_only","supine_only"))
    gap=[max(D(0),min(p[i],s[i])-a[i]-D(".001")) for i in range(3)]
    return {
        "table10_means":{k:list(map(float,v)) for k,v in raw.items() if k!="columns"},
        "smallest_gap_below_any_common_micro_union_after_rounding":{
            k:float(v) for k,v in zip(raw["columns"][1:],gap)},
    }


def main():
    raw=json.loads(Path(__file__).with_name("figure-transcription.json").read_text())
    out={"yu":yu_audit(raw),"xie":xie_audit(raw),"hydramamba":wang_audit(raw),
         "acrin_published_aggregate":raw["acrin"]}
    print(json.dumps(clean(out),ensure_ascii=False,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
