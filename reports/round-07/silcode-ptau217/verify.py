#!/usr/bin/env python3
"""Verify three SILCODE papers' displayed statistical claims from public inputs."""
from fractions import Fraction as F
import json
from math import erfc, sqrt
from pathlib import Path

DIR=Path(__file__).parent
TABLES=json.loads((DIR/"supplement-cells.json").read_text(encoding="utf-8"))["tables"]
GR=("Overall","CU","CI")


def interval(string):
    if string.startswith("<"):
        return F(0),F(string[1:])
    p=F(string)
    d=len(string.partition(".")[2])
    h=F(1,2*10**d)
    return max(F(0),p-h),min(F(1),p+h)


def bh(vals):
    sorted_indices=sorted(range(len(vals)),key=lambda j:vals[j])
    q=[0]*len(vals)
    best=F(1)
    for r in range(len(vals)-1,-1,-1):
        idx=sorted_indices[r]
        best=min(best,vals[idx]*len(vals)/(r+1))
        q[idx]=best
    return q


def percent(x):
    return round(float(x)*100,6)


def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])


def fourcells_sensitivity(table):
    """Verify 95 Aβ+ and 190 Aβ− and derive fractions using half last digit."""
    def estimate(n,p):
        lo,hi=interval(p)
        ks=[k for k in range(n+1) if lo<=F(k,n)<=hi]
        assert len(ks)==1
        return ks[0]
    records=[]
    pos, neg=95,190
    for row in table:
        tp,tn=estimate(pos,row["sensitivity"]),estimate(neg,row["specificity"])
        fn,fp=pos-tp,neg-tn
        tests=[("ppv",F(tp,tp+fp)),("npv",F(tn,tn+fn)),("youden",F(tp,pos)+F(tn,neg)-1)]
        assert all(interval(row[name])[0]<=val<=interval(row[name])[1] for name,val in tests)
        records.append({"cutoff":row["cutoff"],"confusion_counts":[tp,fn,fp,tn],
                        "derived_youden":round(float(tests[-1][1]),9)})
    return records


def yates(a,b,c,d):
    n=a+b+c+d
    X2=n*max(0,abs(a*d-b*c)-n/2)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return erfc(sqrt(X2/2))


def main():
    out={"BH_checks":[],"fig_2B_crosscheck":[]}
    bad=[]
    for key in ("S1","S2","S3","S5","S6"):
        tab=TABLES[key]
        for g in GR:
            b=[interval(x[g]["p"]) for x in tab]
            lows=bh([z[0] for z in b])
            highs=bh([z[1] for z in b])
            for i,row in enumerate(tab):
                formatted=row[g]
                qrange=(lows[i],highs[i])
                qinterval=interval(formatted["q"])
                record={"table":key,"group":g,"outcome":row["outcome"],
                        "printed_p":formatted["p"],"printed_q":formatted["q"],
                        "bh_q_allowed_min_max":[round(float(x),8) for x in qrange],
                        "fits_own_BH_interval":overlap(qrange,qinterval),
                        "q_always_less_than_p_after_rounding":qinterval[1]<b[i][0]}
                out["BH_checks"].append(record)
                if not record["fits_own_BH_interval"]:bad.append((key,g,row["outcome"]))
    assert bad==[("S2","Overall","ΔBNT"),("S2","Overall","ΔVFT"),
                 ("S2","CU","ΔBNT"),("S2","CU","ΔVFT")],bad
    details=json.loads((DIR/"public-figure-counts.json").read_text(encoding="utf-8"))
    for g in GR:
        swapped={"ΔBNT":"ΔVFT","ΔVFT":"ΔBNT"}
        for k,v in swapped.items():
            row=next(x for x in TABLES["S2"] if x["outcome"]==k)
            counterpart=next(x for x in TABLES["S2"] if x["outcome"]==v)
            p=next(x for x in out["BH_checks"] if (x["table"],x["group"],x["outcome"])==("S2",g,k))
            q_lower,q_upper=map(lambda x:F(str(x)),p["bh_q_allowed_min_max"])
            assert overlap((q_lower,q_upper),interval(counterpart[g]["q"]))
            val=details["figure2B"][g][k]
            assert F(val["beta"])==F(counterpart[g]["beta"])
            out["fig_2B_crosscheck"].append({
                "group":g,"outcome":k,"table_row":row[g],"figure_row":val,
                "figure_beta_comes_from_other_table_row":v,
                "other_table_q_restores_BH_interval":True})
    assert TABLES["S1"][7]["CU"]==TABLES["S1"][8]["CU"]
    out["S1_CU_duplicated_raw_cells"]=[{x["outcome"]:x["CU"]}for x in TABLES["S1"][7:9]]
    out["summary_BH"]={"tested_entries":len(out["BH_checks"]),"outside_BH_rounding_bounds":len(bad),
                       "irreducibly_below_own_p":sum(x["q_always_less_than_p_after_rounding"] for x in out["BH_checks"])}
    out["S4_threshold_ROC_negative_control"]=fourcells_sensitivity(TABLES["S4"])
    def count_in_rounding_interval(n, proportion):
        lo,hi=interval(proportion)
        a=[k for k in range(1,n+1) if lo<=F(k,n)<=hi]
        assert len(a)==1
        return a[0]

    fig={}
    for k,v in (("4A",details["figure4A"]),*details["figureS6"].items()):
        fig[k]={"cutoff":v["cutoff"],"TP":count_in_rounding_interval(v["ABpos_n"],v["sensitivity"]),
                "TN":count_in_rounding_interval(v["ABneg_n"],v["specificity"])}
    all_pet=fig["4A"]
    extreme=fig["A_CI_positive_vs_CU_negative"]
    within_cu=fig["B_within_CU"]
    within_ci=fig["C_within_CI"]
    previous,next_after=[v["confusion_counts"] for v in out["S4_threshold_ROC_negative_control"]
                         if v["cutoff"] in ("0.52718669","0.54718669")]
    a_lo,a_hi=interval(all_pet["cutoff"])
    e_lo,e_hi=interval(extreme["cutoff"])
    assert F("0.52718669") < min(a_lo,e_lo)
    assert max(a_hi,e_hi) < F("0.54718669")
    assert interval(within_ci["cutoff"])[1] < a_lo
    # No TP can change between the lower grid cut and the main cut.
    assert previous[0]==all_pet["TP"]
    assert within_ci["TP"]==extreme["TP"]==41
    # At a larger extreme cut the main CI count is >=41, and at the lower
    # within-CI cut it is <=41. At a smaller extreme cut it is unchanged
    # from the main cut by the observed overall TP plateau.
    cu_tp=all_pet["TP"]-extreme["TP"]
    max_total_TN_delta=next_after[-1]-previous[-1]
    cu_tn_high=extreme["TN"]
    cu_tn_low=cu_tn_high-max_total_TN_delta
    assert cu_tp==29 and cu_tn_low==159 and cu_tn_high==160
    out["reconstructed_ROC_counts"]={
        "printed_panels":fig,
        "at_main_threshold_by_monotonicity":{
            "CU_TP":cu_tp,"CU_FN":48-cu_tp,"CU_sensitivity_pct":percent(F(cu_tp,48)),
            "CI_TP":extreme["TP"],"CI_FN":47-extreme["TP"],
            "CI_sensitivity_pct":percent(F(extreme["TP"],47)),
            "CU_TN_range_allowing_distinct_unrounded_cutoffs":[cu_tn_low,cu_tn_high],
            "CI_TN_range_allowing_distinct_unrounded_cutoffs":[all_pet["TN"]-cu_tn_high,all_pet["TN"]-cu_tn_low]
        }
    }
    d26=details["other_printed_inputs"]["p26_table1"]
    d25=details["other_printed_inputs"]["p25_table1"]
    # At two/three decimal % reporting, the allowed fraction widths are
    # 0.00005 / 0.000005 respectively, one hundredth the printed % widths.
    def percent_denoms(count, pct, upper):
        a,b=interval(pct) if F(pct)<=1 else (
            F(pct)-F(1,2*10**len(pct.partition(".")[2])),
            F(pct)+F(1,2*10**len(pct.partition(".")[2]))
        )
        return [n for n in range(count,upper+1) if a/100<=F(count,n)<=b/100]
    cu_nc=d26["CU_female_n"]
    ci_nc=d26["CI_female_n"]
    cu_n=d26["CU_n"]
    ci_n=d26["CI_n"]
    ppm=F(d26["CI_printed_female_pct"])
    ci_candidates=[k for k in range(ci_n+1) if abs(F(100*k,ci_n)-ppm)<=F(1,200)]
    assert ci_candidates==[70]
    out["table1_checks"]={
        "p26_CI_percent_from_79_of_139":percent(F(ci_nc,ci_n)),
        "p26_CI_count_implied_by_50_36_percent":ci_candidates[0],
        "p26_Yates_from_stated_counts":round(yates(cu_nc,cu_n-cu_nc,ci_nc,ci_n-ci_nc),9),
        "p26_Yates_if_CI_count_were_70":round(yates(cu_nc,cu_n-cu_nc,ci_candidates[0],ci_n-ci_candidates[0]),9),
        "p25_APOE_sum_of_subgroups":sum(d25["APOE_e4_counts"]),
        "p25_denominators_implied_by_subgroup_counts_and_percentages":[
            percent_denoms(k,p,n) for k,p,n in zip(d25["APOE_e4_counts"],d25["APOE_e4_percents"],d25["cohort_counts"])
        ],
        "p25_denominator_implied_by_overall_129_28_667pct":percent_denoms(
            d25["printed_overall_APOE_e4_count"],d25["printed_overall_APOE_e4_pct"],sum(d25["cohort_counts"])
        ),
        "p26_APOE_denominators_negative_control":[
            percent_denoms(k,p,n)for k,p,n in zip(d26["APOE_e4_count_total_CU_CI"],
            d26["APOE_e4_pct_total_CU_CI"],[d26["total_n"],cu_n,ci_n])
        ]
    }
    # Exact observed probability of a positive score exceeding a negative score is
    # the weighted sum of the four pairwise AUCs (with half-credit for ties).
    weights=[48*166,47*24,47*166,48*24]
    print_auc=[891,819,944,977]
    total,cu,ci,ext=map(lambda p:F(p,1000),print_auc)
    miss=(total*sum(weights)-sum(w*p for w,p in zip(weights,[cu,ci,ext])))/weights[-1]
    wmax=F(sum(weights)+sum(weights[:-1]),weights[-1])*F(1,2000)
    out["unpublished_cross_group_AUC_inferred"]={
        "pair":"amyloid+ CU vs amyloid− CI", "known_pair_sample_products":weights,
        "estimate_from_printed_values":round(float(miss),7),
        "conservative_bounds_allowing_reported_AUC_rounding":[round(float(miss-wmax),7),round(float(miss+wmax),7)]}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
