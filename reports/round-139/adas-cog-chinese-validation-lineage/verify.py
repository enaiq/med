#!/usr/bin/env python3
"""Offline reconstruction from published aggregates; standard library only."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

def window(s):
    d=len(s.partition(".")[2])
    u=F(1,2*10**d)
    return F(s)-u,F(s)+u

def closed_grid(a,b):
    return range(math.ceil(a),math.floor(b)+1)

def proportion_counts(p,n,scale=1):
    l,h=window(p)
    return tuple(k for k in closed_grid(l*n/scale,h*n/scale) if 0<=k<=n)

def find_denoms(pcts, limit):
    out=[]
    for n in range(1,limit+1):
        hit=[proportion_counts(p,n,100) for p in pcts]
        if all(hit):
            out.append((n,[z[0] for z in hit]))
    return out

def pearson_3_by_2(rows):
    n_all=sum(sum(r) for r in rows)
    cols=[sum(r[j] for r in rows) for j in range(2)]
    stat=F(0)
    for r in rows:
        for j,value in enumerate(r):
            expected=F(sum(r)*cols[j],n_all)
            stat+=F(value-expected)**2/expected
    # df = (3−1)(2−1) = 2; exact analytic survival function.
    return {"X2":round(float(stat),9),"df":2,"P":math.exp(-float(stat)/2),
            "observation_total":n_all,"theoretical_X2_upper_bound_for_3x2":n_all}

def main():
    x=json.loads(Path(__file__).with_name("inputs.json").read_text())
    a=x["li_luo_2020"]; g=x["yang2019"]; j=x["jiang2020"]
    n=a["cohort_n"]; have=a["complete"]
    pc=[proportion_counts(v,n,100) for v in a["print_completion_pct"]]
    assert pc[1]==() and pc[2]==(893,)
    # Also find nominal denominators for the printed 790 numerator, without
    # needing a scanner: inversion of the inclusive rate window.
    pl,ph=window(a["print_completion_pct"][1])
    with790=list(closed_grid(F(100*have[1])/ph,F(100*have[1])/pl))
    cr=[round(100*k/n,8) for k in have]
    abl=[proportion_counts(v,k,100) for k,v in zip(have,a["print_abnormal_pct"])]
    assert abl==[(190,),(229,),(569,)]
    cdr_zh=find_denoms(a["cdr_cn_levels_pct"],n)
    cdr_en=find_denoms(a["cdr_en_levels_pct"],n)
    first_large_en=find_denoms(a["cdr_en_levels_pct"],2100)[0]
    assert cdr_zh==[(892,[441,95,25,8])] and cdr_en==[] and first_large_en[0]==2003
    assert sum(cdr_zh[0][1])==abl[2][0]
    completion=pearson_3_by_2([(k,n-k) for k in have])
    screen=pearson_3_by_2([(v[0],k-v[0]) for k,v in zip(have,abl)])
    completion["printed"]=float(a["print_Pearson_chisq"][0])
    screen["printed"]=float(a["print_Pearson_chisq"][1])
    assert screen["observation_total"]<screen["printed"]
    
    psd=a["table1_psd_group_counts"]
    psci=a["clinical_any_psci"]
    pos=sum(psd[:3])
    assert sum(psd)==n
    mmse_psci=[proportion_counts(v,z) for v,z in zip(a["mmse_psci_at_raw_optimal"],[psci,n-psci])]
    assert mmse_psci==[(477,),()]
    tp,fp,fn,tn=a["downstream_mmse_counts"]
    assert tp+fn==psci and fp+tn==n-psci
    tn_ratio=F(tn,tn+fp)
    assert math.floor(1000*tn_ratio)==852 and round(float(tn_ratio),3)==.853
    mmse_psd_balanced_auc=sum(map(F,a["mmse_psd_at_binary"]))/2
    assert mmse_psd_balanced_auc==F(a["table2_psd_mmse_binary_auc"])
    
    # Conditional bridge: same set for both ADAS thresholds and its binary AUC,
    # grades in one direction, original PSCI reference; no case-level inputs.
    an=have[1]; high_screen_count=abl[1][0]
    sensitivity,specificity=a["adas_cog_psci_at_optimal"]
    auc_lo,auc_hi=window(a["table2_psci_adas_binary_auc"])
    feasible=set()
    assert F(a["adas_cog_psci_optimal_raw_cutoff"])<F(a["adas_cog_older_binary_cutoff"])
    for p in range(max(1,an-(n-psci)),min(an-1,psci)+1):
        q=an-p
        for low_tp in proportion_counts(sensitivity,p):
            for low_tn in proportion_counts(specificity,q):
                for high_tp in range(max(0,high_screen_count-q),min(p,high_screen_count)+1):
                    high_tn=q-(high_screen_count-high_tp)
                    if high_tp>low_tp or high_tn<low_tn:
                        continue
                    auc=(F(high_tp,p)+F(high_tn,q))/2
                    if auc_lo<=auc<=auc_hi:
                        feasible.add(p)
    assert sorted(feasible)==[384,390,394,401,405]
    assert n-an==193 and psci-max(feasible)==171

    v=g["group_counts"]; da=[proportion_counts(y,d,100) for y,d in zip(g["classifier_in_group_accuracy_pct"],v)]
    assert da==[(513,),(332,),(54,)]
    right=sum(d[0] for d in da)
    assert right in proportion_counts(g["classifier_overall_pct"],sum(v),100)
    control_check={
      "three_class_correct_num_and_n":[right,sum(v)],
      "three_class_correct_by_group":[[h[0],d] for h,d in zip(da,v)],
      "candidate_ordinary_MCI_sensitivity_with_published_n":proportion_counts(g["MCI_roc"]["Se_pct"],v[1],100),
      "candidate_ordinary_MCI_specificity_if_only_controls":proportion_counts(g["MCI_roc"]["Sp_pct"],v[0],100),
      "candidate_ordinary_AD_sensitivity_with_published_n":proportion_counts(g["AD_roc"]["Se_pct"],v[2],100),
      "candidate_ordinary_AD_specificity_if_only_controls":proportion_counts(g["AD_roc"]["Sp_pct"],v[0],100),
      "candidate_ordinary_AD_specificity_if_NC_and_MCI_controls":proportion_counts(g["AD_roc"]["Sp_pct"],sum(v[:2]),100)
    }
    def magnitude_change(pair):
        old,new=[F(t) for t in pair]
        return round(float(abs(new)-abs(old)),6)

    assert sum(v)==j["reported_total"]
    out={
      "acute_stroke":{"completion_pct_using_published_N":cr,
       "completion_n_candidates_using_print_rates_and_N":pc,
       "integer_denominators_compatible_with_790_and_83_37_pct":with790,
       "abnormal_counts_for_test_specific_completed_n":[k[0] for k in abl],
       "Pearson_completion":completion,"Pearson_abnormal_among_each_completed_group":screen,
       "possible_cn_cdr_denominator_n_le_983":cdr_zh,
       "possible_en_cdr_denominator_n_le_983":cdr_en,
       "first_en_cdr_denominator_if_n_allowed_above_983":first_large_en[0],
       "PSD_cases_table_count_and_pct":[pos,round(100*pos/n,8)],
       "PSD_controls_table_count_and_pct":[psd[3],round(100*psd[3]/n,8)],
       "MMSE_psci_at_reported_raw_optimal":{"ordinary_rounded_candidates":mmse_psci,
         "denominators":[psci,n-psci],"later_published_true_negative_ratio":round(float(tn_ratio),8),
         "later_published_true_negative_ratio_rounds_or_truncates_to":[round(float(tn_ratio),3),math.floor(1000*tn_ratio)/1000]},
       "case_reference_publication_labels":a["case_standard_labels"],
       "MMSE_psd_binary_auc_positive_control":float(mmse_psd_balanced_auc),
       "conditional_adas_same_790_PSCI_n":sorted(feasible),
       "conditional_min_psci_absent_in_complete_adas":psci-max(feasible)},
      "yang2019_wuxi_positive_controls":control_check,
      "jiang2020_wuxi":{"CDR_change_in_reported_r_magnitude":magnitude_change(j["CDR_r_full_then_excluding_mci"]),
                       "MMSE_change_in_reported_r_magnitude":magnitude_change(j["MMSE_r_full_then_excluding_mci"]),
                       "shared_authors":sorted(set(g["author_names"])&set(j["author_names"]))}
    }
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
