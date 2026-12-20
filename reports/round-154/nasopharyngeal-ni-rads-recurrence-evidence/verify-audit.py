#!/usr/bin/env python3
"""Publishable aggregate-only rechecks of nasopharyngeal MRI papers."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys

def pval(x):
    return round(float(x), 13)

def within(x, printed):
    step=Fraction(1,10**len(printed.partition(".")[2]))
    mid=Fraction(printed)
    return mid-step/2 <= x < mid+step/2

def count(n,pct):
    k, = (i for i in range(n+1) if within(100*Fraction(i,n),pct))
    return k

def ratio_row(row, printed):
    tp,fn,tn,fp=row
    frac=[Fraction(tp,tp+fn),Fraction(tn,tn+fp),Fraction(tp,tp+fp),Fraction(tn,tn+fn)]
    quality={}
    for k,x,orig in zip(["Se","Sp","PPV","NPV"],frac,printed[:4]):
        # Several source fractions round down systematically in the last
        # digit. Accept either ordinary nearest or truncation of displayed precision.
        step=Fraction(1,10**len(orig.partition(".")[2]))
        q=Fraction(orig)
        quality[k]={"printed":orig,"recomputed":pval(x),"agreement_by_nearest_or_truncation":within(x,orig) or q<=x<q+step}
    a=(frac[0]+frac[1])/2
    return {"input_TP_FN_TN_FP":row,"metrics":quality,"predicted_pos_neg":[tp+fp,tn+fn],
            "binary_AUC":pval(a),"published_AUC":printed[4]}

def exact_two_sided(up,down):
    m=up+down
    return min(Fraction(1),Fraction(2*sum(math.comb(m,j) for j in range(min(up,down)+1)),2**m))

def report(a):
    d=a["wang2018"]
    summary={}
    for k in ["local_table2","clivus_table3"]:
        x=d[k]
        summary[k]={m:ratio_row(x[m],x["published"][m]) for m in ["routine","dwi"]}
    L=d["local_table2"]
    tp,fn,tn,fp=L["routine"]
    tp1,fn1,tn1,fp1=L["dwi"]
    wrong=Fraction(tn,tp+fp)
    correct=Fraction(tn,tn+fn)
    dwi=Fraction(tn1,tn1+fn1)
    assert within(wrong,L["published"]["routine"][3])
    assert not within(correct,L["published"]["routine"][3])
    summary["local_original_value_source_fingerprint"]={
       "tn_over_predicted_positive":[tn,tp+fp],"tn_over_predicted_negative":[tn,tn+fn],
       "printed_delta_dwi_minus_routine_pp":pval(100*(Fraction(L["published"]["dwi"][3])-Fraction(L["published"]["routine"][3]))),
       "count_based_delta_dwi_minus_routine_pp":pval(100*(dwi-correct)),
       "count_based_DWI_NPV_fraction":[tn1,tn1+fn1]}
    assert sum(L["routine"])+sum(d["clivus_table3"]["routine"])==d["retrospective_total"]
    assert all(summary[k]["routine"]["metrics"]["NPV"]["agreement_by_nearest_or_truncation"] for k in ["clivus_table3"])
    F=a["wang2024"]
    n=F["post_treatment_mucosal"];m=F["analysed_mucosal_recurrence"]
    base=F["published_base_sens_spec_auc"];alt=F["published_DWI_sens_spec_auc"]
    p0,p1=(count(m,x[0]) for x in [base,alt])
    u0,u1=(count(n,x[1]) for x in [base,alt])
    g=F["negative_changes_2a_to_1"]
    assert p0==p1==m and u1-u0==g and m+n-g==F["other_classification_unchanged"]
    A=[(Fraction(p,m)+Fraction(q,n))/2 for p,q in ((p0,u0),(p1,u1))]
    assert all(within(q,x[2]) for q,x in zip(A,(base,alt)))
    # Each unchanged negative has zero difference in rank placements;
    # g true-negative conversions increase its placement by half. There
    # is an identical placement change in each of the positives, hence zero positive variance.
    shift=Fraction(g,n)
    delta=A[1]-A[0]
    standard_error=.5*math.sqrt(float(shift*(1-shift)/(n-1)))
    z=float(delta)/standard_error
    cp=math.erfc(z/math.sqrt(2))
    assert format(z,".3f")==F["published_delong_z_p"][0]
    assert Fraction(format(cp,".3f"))==Fraction(F["published_delong_z_p"][1])
    neg=F["reference_negative"]
    assert sum(neg.values())==n
    excluded=F["excluded_DWI_unavailable"]+F["excluded_DWI_artifacts"]
    assert excluded+m==F["eligible_mucosal_recurrence"]
    poly={
       "n_positive_negative":[m,n],
       "negative_pathology_and_followup_only_counts":[n-neg["mri_clinical_followup_only"],neg["mri_clinical_followup_only"]],
       "among_seven_reclassifications_followup_only_reference_count_bounds":[max(0,g-(n-neg["mri_clinical_followup_only"])),min(g,neg["mri_clinical_followup_only"])],
       "base_then_dwi_TP_FN_TN_FP":[[p0,m-p0,u0,n-u0],[p1,m-p1,u1,n-u1]],
       "binary_AUCs":list(map(pval,A)),
       "paired_binary_DeLong_SE_change_Z_two_sided_P":list(map(pval,[standard_error,z,cp])),
       "paired_classification_exact_McNemar_P_among_reference_negative":pval(exact_two_sided(g,0)),
       "selected_sample_PPV":[pval(Fraction(m,m+n-u0)),pval(Fraction(m,m+n-u1))],
       "selection_who_completed_DWI_eligible_mucosal_recurrence":[m,m+excluded],
       "if_excluded_treated_as_no_dwi_diagnosis_successful_exam_yield":pval(Fraction(m,m+excluded)),
       "positive_n_Clopper_Pearson_lower_with_all_successes":pval(.025**(1/m)),
       "negative_NPV_lower_with_all_successes":[pval(.025**(1/q)) for q in [u0,u1]]}
    A3=a["wang2023_abstract"]
    m3,n3=A3["extra_cavity"],A3["post_treatment"]
    v3={}
    for k in ["base","with_dwi"]:
        x=A3[k]
        p,q=count(m3,x["sensitivity_pct"]),count(n3,x["specificity_pct"])
        v3[k]={"discrete_threshold_TP_FN_TN_FP":[p,m3-p,q,n3-q],"published_ROC_AUC":x["auc"],
               "AUC_if_only_this_threshold":pval((Fraction(p,m3)+Fraction(q,n3))/2)}
    K=a["krieger2017"];nall=K["primary_site_category2_n"];e=K["primary_site_category2_tumour_events"]
    N2=K["category2a_only_n"]
    assert N2+K["category2b_only_n"]+K["category2c_only_n"]==nall
    possible=[max(0,e-(nall-N2)),min(e,N2)]
    kg={"category_all_n_events":[nall,e],"category_all_rate_pct":pval(Fraction(100*e,nall)),
        "category_2a_n":N2,
        "2a_possible_event_count_min_max":possible,"2a_possible_rate_pct_min_max":[pval(Fraction(100*k,N2)) for k in possible],
        "2a_event_counts_matching_printed_18_4_pct":[j for j in range(possible[0],possible[1]+1) if within(Fraction(j*100,N2),K["published_all_primary_category2_rate_pct"])]}
    return {"Wang2018":summary,"Wang2024":poly,"Wang2023_public_abstract":v3,"Krieger2017":kg}

if __name__=='__main__':
    if sys.argv[1:]==['--stdin']:
        v=json.load(sys.stdin)
    elif not sys.argv[1:]:
        v=json.loads(Path(__file__).with_name('aggregate-inputs.json').read_text(encoding='utf-8'))
    else:
        raise SystemExit('Usage: python3 -I verify-audit.py [--stdin]')
    print(json.dumps(report(v),ensure_ascii=False,indent=2,sort_keys=True))
