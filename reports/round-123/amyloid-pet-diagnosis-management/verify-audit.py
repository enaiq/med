"""Recompute the published aggregate comparisons, with Python 3 standard library only."""
import json
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
def p1(chi2):
    return erfc(sqrt(float(chi2)/2))

def pct(k, n):
    return round(100*k/n, 9)

def inside(number, printed):
    places = len(printed.partition(".")[2])
    unit = Fraction(1, 10**places)
    return abs(number-Fraction(printed)) < unit/2

def stats(a, c, n1, n2):
    n, k = n1+n2, a+c
    det = abs(a*n2-c*n1)
    denom = n1*n2*k*(n-k)
    chi2 = Fraction(n*det*det, denom)
    yates = n*max(Fraction(det)-Fraction(n, 2), 0)**2 / denom
    observed = comb(n1, a)*comb(n2, c)
    probs = [comb(n1, u)*comb(n2, k-u) for u in range(max(0,k-n2), min(k,n1)+1)]
    fisher = Fraction(sum(p for p in probs if p<=observed), comb(n, k))
    return chi2, yates, fisher

def published_comparison(data, base):
    a,c = data["events_by_pre_diagnosis"]
    n1,n2 = base
    x,y,f = stats(a,c,n1,n2)
    p = p1(x)
    result = {
        "two_by_two_events_and_complement": [[a,n1-a],[c,n2-c]],
        "reference_group_event_pct": [pct(a,n1),pct(c,n2)],
        "pearson_chi2": round(float(x),12), "pearson_p":round(p,12),
        "yates_chi2":round(float(y),12), "yates_p":round(p1(y),12),
        "fisher_two_sided_p":round(float(f),12),
        "printed_chi2":data["printed_chi2"],"printed_p":data["printed_p"],
        "pearson_rounded_match":inside(x,data["printed_chi2"]) and inside(p,data["printed_p"]),
    }
    if data["printed_chi2"] in ("5.334","0.539"):
        k=a+c
        candidates=[]
        for v in range(max(0,k-n2),min(n1,k)+1):
            x1=stats(v,k-v,n1,n2)[0]
            if inside(x1,data["printed_chi2"]):
                candidates.append({"event_counts":[v,k-v],"pearson_chi2":round(float(x1),12),"pearson_p":round(p1(x1),12)})
        result["fixed_margins_tables_rounding_to_printed_chi2"] = candidates
    return result

def matsuda():
    m=d["matsuda"]
    n1,n2=(m["pre_diagnosis_n"][key] for key in ("AD","other"))
    z={k:published_comparison(v,(n1,n2)) for k,v in m["comparisons"].items()}
    rg = [v for k,v in z.items() if k not in {"diagnosis_change","visual_positive"}]
    assert len(rg)==5 and all(v["pearson_rounded_match"] for v in rg)
    for k in ("diagnosis_change","visual_positive"):
        assert not z[k]["pearson_rounded_match"]
    assert z["diagnosis_change"]["fixed_margins_tables_rounding_to_printed_chi2"]==[]
    assert [t["event_counts"] for t in z["visual_positive"]["fixed_margins_tables_rounding_to_printed_chi2"]]==[[28,20]]
    change1,change2=m["comparisons"]["diagnosis_change"]["events_by_pre_diagnosis"]
    a,c=m["comparisons"]["visual_positive"]["events_by_pre_diagnosis"]
    pos,neg=a+c,n1+n2-a-c
    assert m["post_ad_by_visual_pet"]["negative"]==0
    assert m["post_ad_by_visual_pet"]["positive"]==n1-change1+change2
    neg_changes=n1-a
    pos_changes=change1+change2-neg_changes
    return {"comparisons": z,"management_table4_pearson_rows_matching": len(rg),
            "diagnosis_change_pct":pct(change1+change2,n1+n2),
            "diagnosis_change_pct_by_visual_pet":{"positive":pct(pos_changes,pos),"negative":pct(neg_changes,neg)},
            "management_change_pct":pct(23+19,n1+n2)}

def within_reported_rounding(n, t):
    return [i for i in range(n+1) if (2*t-1)*n<=2000*i<(2*t+1)*n]

def ideas():
    i=d["ideas"]
    pos,neg = (sum(g[k] for g in i["table1_scans_by_impairment"].values()) for k in ("positive","negative"))
    u = i["uninterpretable_scans"]
    pre=i["concordance_counts"]
    adpos,adneg=pre["pre_AD_and_pet_positive"],neg-pre["pre_other_and_pet_negative"]
    adu=pre["pre_AD"]-adpos-adneg
    outward,inward=i["diagnosis_AD_to_other"],i["diagnosis_other_to_AD"]
    post=pre["pre_AD"]-outward+inward
    r=tuple(i["post_AD_by_visual_pet_printed_tenth_pct"][k] for k in ("positive","negative"))
    p_opts,n_opts=within_reported_rounding(pos,r[0]),within_reported_rounding(neg,r[1])
    tables=[]
    for j in p_opts:
        for k in n_opts:
            u_post=post-j-k
            if not 0<=u_post<=u:
                continue
            for x_u in range(adu+1):
                y_u=x_u+u_post-adu
                if not 0<=y_u<=u-adu:
                    continue
                for x in range(outward-x_u+1):
                    # x,y: positive-stratum AD->other, other->AD.
                    y=x+j-adpos
                    v,w=outward-x_u-x,inward-y_u-y
                    if 0<=x<=adpos and 0<=y<=pos-adpos and 0<=v<=adneg and 0<=w<=neg-adneg:
                        assert w-v==k-adneg
                        tables.append((x+y,v+w))
    assert pos+neg+u==i["analyzed"] and len(tables)==9084
    switch = {key:[min(row[c] for row in tables),max(row[c] for row in tables)]
              for key,c in (("positive",0),("negative",1))}
    assert switch=={"positive":[1059,1343],"negative":[2715,3002]}
    matrix_rates={key:[pct(k,n) for k in switch[key]] for key,n in (("positive",pos),("negative",neg))}
    return {"conditioned_aggregate_tables":len(tables),"post_AD_all":post,
            "scan_counts":{"positive":pos,"negative":neg,"uninterpretable":u},
            "switch_count_ranges":switch,"switch_pct_ranges":matrix_rates,
            "overall_diagnosis_change_pct":pct(outward+inward,i["analyzed"]),
            "composite_management_pct":{"MCI":pct(*i["mci"]),"dementia":pct(*i["dementia"])},
            "outward_count_difference_Matsuda_discussion_minus_IDEAS":d["matsuda"]["discussion_ideas_AD_to_other"]-outward}

def clark():
    z={}
    for window,r in d["clark"].items():
        z[window]={"n":sum(r[c] for c in ("TP","FN","TN","FP")),
                   "sensitivity_pct":pct(r["TP"],r["TP"]+r["FN"]),
                   "specificity_pct":pct(r["TN"],r["TN"]+r["FP"]),
                   "published_sensitivity_ci_pct":r["published_sensitivity_ci_pct"],
                   "published_specificity_ci_pct":r["published_specificity_ci_pct"]}
    return z

th=d["therriault"]
A,T,n=th["amyloid_positive_tau_negative"],th["amyloid_and_tau_positive"],th["enrolled_cognitively_unimpaired"]
assert (A,T,n)==(28,13,166)
y=d["yu_table2"]["cn_to_prodromal_5y_cumulative_pct"]
assert y["A+T+N-"]==44.4 and y["A+T+N+"]==100
a=d["abide"]
am=d["amypad_dpms"]["at_three_months_high_confidence_by_early_or_delayed"]
assert a["diagnosis_changed"]==sum(x[0] for x in a["changed_by_visual_pet"].values())
output={
  "therriault": {"amyloid_positive_count_in_two_printed_classes":A+T,"dual_positive_count":T,
                 "dual_positive_pct_of_enrolled":pct(T,n), "amyloid_positive_pct_of_enrolled":pct(A+T,n),
                 "amyloid_positive_pct_using_printed_class_sum":pct(A+T,th["sum_of_printed_four_profiles"]),
                 "amyloid_count_ratio_single_to_dual":round((A+T)/T,9)},
  "yu": {"cn_to_prodromal_5y_cumulative_pct":y,
         "A_positive_T_positive_N_positive_minus_N_negative_pp":round(y["A+T+N+"]-y["A+T+N-"],1)},
  "clark":clark(), "matsuda":matsuda(), "IDEAS":ideas(), "New_IDEAS":d["new_ideas"],
  "ABIDE":{"overall_diagnosis_change_pct":pct(a["diagnosis_changed"],a["analyzed"]),
           "diagnosis_change_pct_by_visual_pet":{k:pct(*v) for k,v in a["changed_by_visual_pet"].items()}},
  "AMYPAD_DPMS":{"very_high_diagnostic_confidence_pct":{k:pct(*v) for k,v in am.items()},
         "relative_risk_early_over_delayed":round(float(Fraction(*am["early"])/Fraction(*am["delayed"])),9),
         "difference_pp":round(float((Fraction(*am["early"])-Fraction(*am["delayed"]))*100),9)}
}
print(json.dumps(output,ensure_ascii=False,indent=2,sort_keys=True))
