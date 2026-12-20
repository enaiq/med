#!/usr/bin/env python3
"""Recompute printed participant aggregates and basic statistics, offline."""
from datetime import date
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

here = Path(__file__).resolve().parent
d = json.loads((here / "aggregate-inputs.json").read_text(encoding="utf-8"))


def val(x):
    return round(float(x), 9)


def pct(n, den):
    return val(F(100*n, den))


def in_precision(n, den, s):
    places = len(s.split(".")[-1]) if "." in s else 0
    return abs(F(n,den)-F(s)) <= F(1,2*10**places)


def metrics(c):
    tp, fn, fp, tn = c
    return {
        "sensitivity": (100*tp, tp+fn),
        "specificity": (100*tn, tn+fp),
        "accuracy": (100*(tp+tn), sum(c)),
        "PPV": (100*tp, tp+fp),
        "NPV": (100*tn, tn+fn)
    }


def percentages(c):
    return {a:val(F(*b)) for a,b in metrics(c).items()}


def two_sided_fisher(t):
    a,b,c,e = t
    n0,n1,k = a+b,c+e,a+c
    numer = comb(n0,a)*comb(n1,k-a)
    den = comb(n0+n1,k)
    ans = sum(w for j in range(max(0,k-n1),min(n0,k)+1)
              if (w:=comb(n0,j)*comb(n1,k-j)) <= numer)
    return F(ans,den)


def mcnemar(a,b):
    return min(F(1), F(2*sum(comb(a+b,j) for j in range(min(a,b)+1)), 2**(a+b)))


g = d["guo2014"]
gt, gn = g["disease_test_positive"],g["disease"]
gp, gd = g["published_specificity_numerator"],g["published_specificity_denominator"]
sn = sum(x[0] for x in g["nonbladder_strata"].values())
sd = sum(x[1] for x in g["nonbladder_strata"].values())
assert sd == gd
assert sn-gp == g["nonbladder_strata"]["other_cancer_current_or_history"][0]
assert gp == sum(g["nonbladder_strata"][j][0] for j in ("benign_urinary","healthy"))
guoc = [gt,gn-gt,gd-gp,gp]
guos = [gt,gn-gt,sd-sn,sn]
g_nh = [sum(g["nonbladder_strata"][j][i] for j in ("benign_urinary","other_cancer_current_or_history")) for i in (0,1)]
guo_res = {
    "reported_total_negative_reference": gd, "sum_of_strata_negative_reference": sd,
    "printed_total_and_stratum_sum_true_negative": [gp,sn],
    "difference_in_true_negatives_equals_entire_middle_stratum_true_negatives": sn-gp,
    "reported_numerator_and_denominator_or_stratum_sum_confusions_tp_fn_fp_tn": [guoc,guos],
    "reported_numerator_or_stratum_sum_percent_metrics": [percentages(guoc),percentages(guos)],
    "specificity_difference_pct_points": pct(sn-gp,gd),
    "clinical_nonbladder_groups_excluding_healthy_true_negative_total_percent": [*g_nh,pct(*g_nh)],
    "published_strata_specificity_pct":{k:pct(*v) for k,v in g["nonbladder_strata"].items()},
    "stage_or_grade_annotated_and_remainder": {}
}
for k in ("stage","grade"):
    subs = list(g[k].values())
    p,n = map(sum,zip(*subs))
    guo_res["stage_or_grade_annotated_and_remainder"][k] = {
        "annotated_positive_n_pct":[p,n,pct(p,n)],
        "remainder_positive_n_pct":[gt-p,gn-n,pct(gt-p,gn-n)]
    }

x=d["xia2020"]
xc=x["confusions_tp_fn_fp_tn"]
xperf = {}
for k,row in xc.items():
    counts=row["counts"]
    mm=metrics(counts)
    cells=[in_precision(*a,s) for a,s in zip(mm.values(),row["printed_pct"])]
    xperf[k]={"n":sum(counts),"metric_percent":percentages(counts),"compatible_cells":sum(cells)}
assert sum(r["compatible_cells"] for r in xperf.values())==25
p0=xc["table3_nmp22_primary_all"]["counts"]
p1=xc["table3_nmp22_primary_paired"]["counts"]
p2=[a-b for a,b in zip(p0,p1)]
assert x["primary_uc"]+x["benign"]==sum(p0)
t=[p1[2],p1[3],p2[2],p2[3]]
xm={k:{"exact_p":val(mcnemar(*v["counts"])),"compatible":in_precision(mcnemar(*v["counts"]).numerator,mcnemar(*v["counts"]).denominator,v["printed"])}
    for k,v in x["table5_mcnemar_discordants"].items()}
assert all(z["compatible"] for z in xm.values())
xia_res={
    "printed_table1_star_n":x["table1_star_printed"],
    "methods_primary_plus_benign":x["primary_uc"]+x["benign"],
    "all_table3_and_6_percentages_compatible":25,
    "four_cell_row_checks":xperf,
    "mcnemar_exact_two_sided_checks":xm,
    "paired_benign_false_positives_n_pct":[t[0],t[0]+t[1],pct(t[0],t[0]+t[1])],
    "remaining_benign_false_positives_n_pct":[t[2],t[2]+t[3],pct(t[2],t[2]+t[3])],
    "fisher_exact_two_sided_p_for_false_positive_composition":val(two_sided_fisher(t)),
    "paired_vs_remaining_false_positivity_odds_ratio":val(F(t[0]*t[3],t[1]*t[2])),
    "paired_vs_remaining_false_positivity_ratio":val(F(t[0]*(t[2]+t[3]), t[2]*(t[0]+t[1]))),
    "remaining_primary_sensitivity_fingerprint":[p2[0],p2[0]+p2[1],pct(p2[0],p2[0]+p2[1])]
}

f=d["fda_and_sarosdy"]
p=f["pma_hematuria_initial"]
initial=percentages(p["confusion_tp_fn_fp_tn"])
recur=percentages(f["pma_recurrence"]["confusion_tp_fn_fp_tn"])
uv, cy, n=map(sum,zip(*(v for k,v in p["by_stage_uv_tp_cytology_tp_total"].items() if k!="TaG1")))
assert [uv,n]==f["sarosdy2006"]["printed_non_TaG1_fish"][:2]
assert [cy,n]==f["sarosdy2006"]["printed_non_TaG1_cytology"][:2]
fishres={
    "days_between_historical_actions": (date.fromisoformat(p["date"])-date.fromisoformat(f["clearance_recurrence"]["date"])).days,
    "fda_primary_informative_percent_of_eligible":pct(p["dual_informative"],p["eligible"]),
    "fda_primary_performance":initial,
    "fda_recurrence_performance":recur,
    "fda_non_TaG1_percent_by_summing_stage_rows_fish_and_cytology":[pct(uv,n),pct(cy,n)],
    "article_printed_fish_integer_pct_compatible":in_precision(100*uv,n,f["sarosdy2006"]["printed_non_TaG1_fish"][2]),
    "article_printed_cytology_integer_pct_compatible":in_precision(100*cy,n,f["sarosdy2006"]["printed_non_TaG1_cytology"][2]),
    "consensus_ref_27_fish_positive_only_uc_ppv_pct":pct(f["liu2017_fish_positive_only"][0],sum(f["liu2017_fish_positive_only"]))
}
q=d["screening_and_jama"]
l=q["lotan2009"]
h=q["lotan_followup"]
tp=l["cancers_in_screen_positive_evaluation"]
left=l["positive"]-l["positive_with_cystoscopy"]
known=l["screened"]
possible_n=[n for n in range(1,known+1) if in_precision(100*l["positive"],n,l["ame_table2_printed_positive_percent"])]
j0,j1=q["grossman_initial_2005"],q["grossman_recurrence_2006"]
may,mess=q["mayfield1998"],q["messing2006"]
screenres={
    "lotan_all_1502_positive_pct":pct(l["positive"],known),
    "lotan_verified_among_positive_pct":pct(l["positive_with_cystoscopy"],l["positive"]),
    "lotan_positive_unverified_count":left,
    "lotan_screen_detected_yield_pct_among_all":pct(tp,known),
    "lotan_verified_positive_cancer_fraction_pct":pct(tp,l["positive_with_cystoscopy"]),
    "lotan_full_positive_cohort_cancer_fraction_pct_bounds_if_verified_status_fixed": [pct(tp,l["positive"]),pct(tp+left,l["positive"])],
    "ame_table_implied_denominators_if_same_positive_count":[min(possible_n),max(possible_n)],
    "ame_table_pct_compatible_with_1502":in_precision(100*l["positive"],known,l["ame_table2_printed_positive_percent"]),
    "ame_prose_pct_compatible_with_1502":in_precision(100*l["positive"],known,l["ame_prose_positive_percent"]),
    "lotan_single_site_followup_initial_positive_pct":pct(h["initial_positive"],h["single_site_participants"]),
    "lotan_remaining_initial_positive_pct_if_exact_nesting":pct(l["positive"]-h["initial_positive"],l["screened"]-h["single_site_participants"]),
    "mayfield_cancer_yield_pct_all_positive_further_evaluated":[pct(may["cases_after_pathology_review"],may[k]) for k in ("original_screened","dipstick_positive","further_evaluated")],
    "messing_stage_invasive_pct_screen_detected_registry":[pct(n,mess[k]) for n,k in zip(mess["invasive_cases"],("screen_detected_cancers","registry_cases"))],
    "messing_cancer_death_pct_screen_detected_registry":[pct(n,mess[k]) for n,k in zip(mess["cancer_deaths"],("screen_detected_cancers","registry_cases"))],
    "jama_initial_nmp22_sensitivity_pct":pct(j0["nmp22_true_positive"],j0["disease"]),
    "jama_surveillance_nmp22_sensitivity_pct":pct(j1["nmp22_true_positive"],j1["disease"]),
    "jama_surveillance_cystoscopy_only_and_combined_pct":[pct(j1[z],j1["disease"]) for z in ("cystoscopy_detected","combined_detected")]
}
assert not fishres["article_printed_fish_integer_pct_compatible"]
assert not screenres["ame_table_pct_compatible_with_1502"] and screenres["ame_prose_pct_compatible_with_1502"]
print(json.dumps({"guo2014":guo_res,"xia2020":xia_res,"fda_and_sarosdy":fishres,"screening_and_jama":screenres},indent=2,sort_keys=True))
