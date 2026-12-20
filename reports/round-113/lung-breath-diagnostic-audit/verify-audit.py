#!/usr/bin/env python3
"""R113: deterministic analysis of published aggregates; Python stdlib only."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import comb, erfc, sqrt
from pathlib import Path


def counts(n, value, places):
    value, margin = Q(value), Q(1,2*10**places)
    lo,hi=(value-margin)*n/100,(value+margin)*n/100
    a,b=max(0,-((-lo.numerator)//lo.denominator)),min(n,hi.numerator//hi.denominator)
    return list(range(a,b+1))


def percentage(k,n):
    return round(100*k/n,9)


def pair_states(n,a,b):
    return [(n-a-b+i,b-i,a-i,i) for i in range(max(0,a+b-n),min(a,b)+1)]


def paired_min_p(n,a,b):
    tables=[]
    for both in range(max(0,a+b-n),min(a,b)+1):
        x,y=a-both,b-both
        nt=x+y
        p=min(Q(1),Q(2*sum(comb(nt,i) for i in range(min(x,y)+1)),2**nt))
        tables.append(p)
    return round(float(min(tables)),9),round(float(max(tables)),9)


def chi(a,b,c,d):
    n=a+b+c+d
    v=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return round(v,9),round(erfc(sqrt(v/2)),9)


def sun(x):
    m,b=x["n_malignant"],x["n_benign"]
    de={}
    for k,v in x["roc"].items():
        tp,=counts(m,v["se_pct"],2)
        tn,=counts(b,v["sp_pct"],2)
        de[k]={"tp":tp,"fn":m-tp,"tn":tn,"fp":b-tn,
               "binary_score_auc":round((tp/m+tn/b)/2,10)}
    v,c,u=(de[k] for k in ("voc","ct","combined"))
    states_pos=pair_states(m,v["tp"],c["tp"])
    states_neg=pair_states(b,v["fp"],c["fp"])
    # Only admissible aggregate totals, indexed by a generic Boolean truth table.
    sums=lambda state,i: sum(x for j,x in enumerate(state) if (i>>j)&1)
    or_pos=sorted(set(sums(s,14) for s in states_pos))
    or_neg=sorted(set(sums(s,14) for s in states_neg))
    matches=[]
    for rule in range(16):
        if u["tp"] in {sums(s,rule) for s in states_pos} and u["fp"] in {sums(s,rule) for s in states_neg}:
            matches.append(rule)
    out={}
    for k,d in (("voc",v),("ct",c)):
        out[k]={}
        for name,a,a0,n in (("sensitivity",u["tp"],d["tp"],m),("specificity",u["tn"],d["tn"],b)):
            out[k][name]={"two_sided_exact_paired_p_range":paired_min_p(n,a,a0),"independent_pearson_p":chi(a,n-a,a0,n-a0)[1]}
    checks=[(name,*chi(a,m-a,z,b-z)) for name,a,z,*_ in x["table1_voc"]]
    p0=[]
    for name,a,z,cstat,prob in x["table1_voc"]:
        s,p=chi(a,m-a,z,b-z)
        p0.append({"compound":name,"computed_X2":s,"computed_p":p,
                   "rounded_X2_matches":abs(s-float(cstat))<=0.0005,
                   "rounded_p_matches":abs(p-float(prob))<=0.0005})
    assert u["tp"] in or_pos and u["fp"] not in or_neg and not matches
    return {"confusions":de,"or_bounds":{"true_positives":[min(or_pos),max(or_pos)],
            "false_positives":[min(or_neg),max(or_neg)],"specificity_pct":[percentage(b-max(or_neg),b),percentage(b-min(or_neg),b)],
            "joint_reported_specificity_minus_upper_pp":round(float(x["roc"]["combined"]["sp_pct"])-percentage(b-min(or_neg),b),9),
            "needed_positive_intersections":[v["tp"]+c["tp"]-u["tp"],v["fp"]+c["fp"]-u["fp"]],
            "conditional_binary_auc_range":[round((u["tp"]/m+(b-max(or_neg))/b)/2,10),
                                            round((u["tp"]/m+(b-min(or_neg))/b)/2,10)],
            "number_of_16_fixed_boolean_fusion_rules_reproducing_both_counts":len(matches)},
            "improvement_comparison_p":out,"table1_recomputed_pearson":p0,
            "table1_bonferroni_p_at_min_pearson":round(min(1,len(checks)*min(x[-1] for x in checks)),9)}


def bmi_envelope(g):
    h,sh=g["height"]
    b,sb=g["bmi"]
    e=.005
    n=g["n"]
    upper_cov_term=2*(h+e)*(sh+e)*(sb+e)
    lo=(b-e)*(h-e)**2-upper_cov_term
    # A conservative finite-sample cap under the more permissive population SD.
    max_b=(b+e)+(sb+e)*sqrt(n-1)
    hi=(b+e)*(h+e)**2+upper_cov_term+max_b*(sh+e)**2
    w=g["weight"][0]
    return {"printed_weight_mean_rounding_range":[round(w-e,9),round(w+e,9)],
            "necessary_weight_mean_bounds_from_height_and_BMI":[round(lo,9),round(hi,9)],
            "compatible":max(lo,w-e)<=min(hi,w+e),
            "lower_minus_printed_weight_upper":round(lo-(w+e),9)}


def lu(x):
    gm=x["cohort_moments"]
    den={}
    for group,z in (("healthy",x["table1_healthy_pct"]),("lung",x["table1_lung_pct"])):
        n0=gm[group]["n"]
        entries=[{"n":n,"integer_numerators":{k:counts(n,v,2)[0] for k,v in z.items()}}
                 for n in range(1,x["features"]["n_screening_all"]+1) if all(counts(n,v,2) for v in z.values())]
        den[group]={"printed_n":n0,"printed_denominator_count_solutions":{k:counts(n0,v,2) for k,v in z.items()},
                    "common_denominator_search_limit":x["features"]["n_screening_all"],"common_denominator_solutions":entries}
    mom=[]
    for row in x["table_moments"]:
        for k in ("median","mean"):
            gap=Q(row[k])-Q(row["max"])-Q("0.001")
            if gap>0:
                mom.append({"table":row["table"],"row":row["row"],"higher_summary":k,
                            "min_difference_at_three_decimal_rounding":float(gap)})
    f=x["features"]
    e=.005
    delta=gm["lung"]["age"][0]-gm["healthy"]["age"][0]-2*e
    vmax=sum((gm[k]["age"][1]+e)**2 for k in ("lung","healthy"))
    age_auc_floor=delta*delta/(delta*delta+vmax)  # Cantelli on uniform independent empirical pairs.
    fit=bmi_envelope(gm["breast"])
    assert not fit["compatible"] and all(bmi_envelope(gm[k])["compatible"] for k in ("healthy","lung"))
    assert gm["breast"]["age"]==gm["breast"]["weight"] and len(mom)==2
    assert [r["n"] for r in den["healthy"]["common_denominator_solutions"]]==[135,270]
    assert [r["n"] for r in den["lung"]["common_denominator_solutions"]]==[179,358]
    return {"table1_weight_invariance":{k:bmi_envelope(v) for k,v in gm.items()},
            "age_only_auc_conservative_lower_for_same_pooled_lung_vs_healthy":round(age_auc_floor,10),
            "age_mean_gap_lower_at_two_decimal_rounding_years":round(delta,9),
            "breast_age_and_weight_exact_numeric_reuse":True,"table1_percentages":den,
            "lung_two_sex_percentages_sum":float(sum(map(Q,x["table1_lung_sex_pct"]))),
            "table_order_statistic_violations":mom,"CAS_name_code_mismatches":
                [[z["table"],z["row"]] for z in x["cas_checks"] if z["printed_id"]!=z["authority_id_for_printed_name"]],
            "q2_equals_prose_accuracy_times_100_panels":
                [i for i,q,p in x["q2_as_accuracy"] if Q(q)*100==Q(p)],
            "holdout_310_if_exact_60_40":[f["n_lung_and_healthy"]*f["train_pct"]//100,f["n_lung_and_healthy"]*f["test_pct"]//100],
            "six_part_single_holdout_sizes_if_balanced_canonical_kfold":
                sorted(set([f["n_lung_and_healthy"]//6,-(-f["n_lung_and_healthy"]//6)]))}


def chest(x):
    ex=x["external"]
    d=x["department"]
    p,n=ex["lung"],ex["benign"]
    tp,=counts(p,ex["se_pct"],1)
    tn,=counts(n,ex["sp_pct"],1)
    fn,fp=p-tp,n-tn
    assert tn in counts(tn+fn,ex["npv_pct"],1) and tp in counts(tp+fp,ex["ppv_pct"],1)
    pr,=counts(d["pulmonary_n"],d["pulmonary_prev_pct"],1)
    du=d["pulmonary_n"]-pr
    ath=d["thoracic_n"]
    sr=[]
    N=d["pulmonary_n"]
    for pt in range(1,N):
        for t,k in product(counts(pt,d["pulmonary_se_pct"],1),counts(N-pt,d["pulmonary_sp_pct"],1)):
            sr.append({"p":pt,"tp":t,"tn":k,"npv_pct":percentage(k,k+pt-t)})
    out={}
    for tab,rows in x["ci_checks"].items():
        cs=[]
        for key,k,ng,ok,err in rows:
            should=[1-Q(ok[1]),1-Q(ok[0])]
            cs.append({"subgroup":key,"n":ng,"error_count":k,
                       "error_ci_published":list(map(float,map(Q,err))),
                       "error_ci_from_published_correct_pct_ci":[float(a) for a in should],
                       "error_ci_exact_complement":[Q(a) for a in err]==should})
        out[tab]={"match":sum(r["error_ci_exact_complement"] for r in cs),"total":len(cs),
                  "mismatching":[r for r in cs if not r["error_ci_exact_complement"]],
                  "all_benign":next(r for r in cs if r["subgroup"]=="all_benign")}
    assert [out[k]["match"] for k in ("eTable3","eTable5")]==[12,13]
    assert d["thoracic_n"]+d["pulmonary_n"]==ex["n"]
    assert not counts(ath,d["thoracic_prev_pct"],1)
    # Bayes with the group's printed Se, Sp and prevalence (not pooled Table 4 input).
    se,sp,prev=(Q(d[k])/100 for k in ("pulmonary_se_pct","pulmonary_sp_pct","pulmonary_prev_pct"))
    npv_rounded_pct=100*sp*(1-prev)/(sp*(1-prev)+(1-se)*prev)
    return {"external_at_locked_threshold":{"tp":tp,"tn":tn,"fp":fp,"fn":fn,
                "se":percentage(tp,p),"sp":percentage(tn,n),"ppv":percentage(tp,tp+fp),"npv":percentage(tn,tn+fn)},
            "department":{"pulmonary_lung_from_printed_prevalence":pr,"pulmonary_benign":du,
                "thoracic_lung_by_complement":p-pr,"thoracic_prevalence_pct_by_complement":percentage(p-pr,ath),
                "thoracic_lung_candidate_counts_at_printed_prevalence":counts(ath,d["thoracic_prev_pct"],1),
                "pulmonary_sensitivity_candidate_counts_with_prevalence":counts(pr,d["pulmonary_se_pct"],1),
                "pulmonary_specificity_candidate_counts_with_prevalence":counts(du,d["pulmonary_sp_pct"],1),
                "pulmonary_feasible_se_sp_if_prevalence_ignored":sr,
                "pulmonary_npv_pct_via_bayes_from_three_rounded_printed_rates":round(float(npv_rounded_pct),9)},
            "confidence_interval_complement":out}


def phillips(pr):
    a,b=pr["lancet_1999"],pr["chest_2003"]
    u,v=b["healthy_negative"],b["bronchoscopy_negative"]
    return {"1999_true_count_candidates":[counts(a["p"],a["se_pct"],1),counts(a["n"],a["sp_pct"],1)],
            "2003_healthy_vs_bronchoscopy_specificity_pct":[percentage(*u),percentage(*v)],
            "2003_healthy_minus_bronchoscopy_specificity_pp":round(percentage(*u)-percentage(*v),9),
            "2003_healthy_jackknife_pct":percentage(*b["cv_healthy_negative"])}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input",nargs="?",type=Path,default=Path(__file__).with_name("aggregate-inputs.json"))
    cos=json.loads(ap.parse_args().input.read_text(encoding="utf-8"))
    out={"sun":sun(cos["sun"]),"lu":lu(cos["lu"]),"chest":chest(cos["chest"]), "historical_control":phillips(cos["phillips_control"])}
    print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))


if __name__=="__main__":
    main()
