"""Reproduce only numerical checks on the published aggregate inputs, offline."""
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path

q = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def interval(t):
    t = str(t)
    half = F(1, 2 * 10 ** len(t.partition(".")[2]))
    return (F(t) - half, F(t) + half)

def counts(rate, n, max_unit, scale=1):
    lo, hi = interval(rate)
    lo = max(0, math.ceil(lo * n / scale))
    hi = min(n * max_unit, math.floor(hi * n / scale))
    return list(range(lo, hi + 1))

def r(x):
    return round(float(x), 10)

def pmoment(m, p, d):
    ml, mh = interval(m)
    pl, ph = interval(p)
    lo, hi = ml * 100 / d, mh * 100 / d
    return {
        "source_rate_printed": float(p),
        "at_fixed_item_denominator": r(F(m) * 100 / d),
        "rate_from_count_closed_rounding_interval": [r(lo), r(hi)],
        "reported_minus_fixed_percentage_points": r(F(p) - F(m) * 100 / d),
        "interval_overlap": lo <= ph and hi >= pl,
        "rate_is_below_minimum_with_at_most_m_items": ph < lo,
    }

def ordinary_anova(ns, means, sd):
    n = sum(ns)
    df1, df2 = len(ns)-1, n-len(ns)
    mean = sum(x*m for x,m in zip(ns,means))/n
    between = sum(x*(m-mean)**2 for x,m in zip(ns,means))
    within = sum((x-1)*s*s for x,s in zip(ns,sd))
    statistic = (between/df1) / (within/df2)
    # F(3,even) CDF via finite beta sum, assuming ordinary independent ANOVA.
    assert df2 % 2 == 0
    a, b = df1/2, df2//2
    z = df1*statistic/(df1*statistic+df2)
    term, s = 1.0, 1.0
    for j in range(1,b):
        term *= (a+j-1)*(1-z)/j
        s += term
    return {"df":[df1,df2],"F":r(statistic),"p":r(1-z**a*s)}

w = q["wasserman_author_manuscript"]
d1, d2 = w["table1_rates_denominators"]
rows = []
for group,nt,nm,total,trad,ob,non,p1,p2,sd_ob,sd_non,psd1,psd2 in w["table1"]:
    assert d1 + d2 == 60
    values = [total,trad,ob,non]
    maxima = [60,30,d1,d2]
    fits = {}
    for n in range(1,nt+1):
        options = [counts(a,n,b) for a,b in zip(values,maxima)]
        if all(options):
            fits[n] = [[s,t,o,u] for s,t,o,u in itertools.product(*options)
                       if s == o+u and 2*t <= s <= 30*n+t]
    compatible = {str(n): s for n,s in fits.items() if s}
    rows.append({
        "group":group, "table1_printed_n":nt, "abstract_and_methods_n":nm,
        "integer_compatible_means_at_table1_n":[bool(counts(a,nt,b)) for a,b in zip(values,maxima)],
        "common_n_through_table1_n_for_four_means_with_additivity_and_scoring_bounds":compatible,
        "common_n_through_table1_n_for_four_means_alone":[*fits],
        "mean_as_rate_checks":[pmoment(ob,p1,d1),pmoment(non,p2,d2)],
        "SD_as_rate_checks":[pmoment(sd_ob,psd1,d1),pmoment(sd_non,psd2,d2)],
        "counts_for_published_rates_alone_with_fixed_n_from_abstract": [counts(p1,nm,d1,100),counts(p2,nm,d2,100)],
        "counts_for_published_rates_alone_with_fixed_n_from_table1": [counts(p1,nt,d1,100),counts(p2,nt,d2,100)]
    })
assert [x["common_n_through_table1_n_for_four_means_alone"] for x in rows] == [[39],[15],[28],[30]]
all_rate_checks=[a for x in rows for a in x["mean_as_rate_checks"]]
all_rate_sd_checks=[a for x in rows for a in x["SD_as_rate_checks"]]
assert sum(not x["interval_overlap"] for x in all_rate_checks)==8
assert sum(not x["interval_overlap"] for x in all_rate_sd_checks)==8
assert sum(x["rate_is_below_minimum_with_at_most_m_items"] for x in all_rate_checks)==2
assert sum(sum(x["integer_compatible_means_at_table1_n"]) for x in rows)==11
ans={
 "Wasserman_author_manuscript":{
     "table1_printed_group_sum":sum(x["table1_printed_n"] for x in rows),
     "abstract_group_sum":sum(w["ordinary_published_abstract_sizes"]),
     "Table1_group_checks":rows,
     "different_rate_mean_display_intervals_count":sum(not x["interval_overlap"] for x in all_rate_checks),
     "different_rate_SD_display_intervals_count":sum(not x["interval_overlap"] for x in all_rate_sd_checks),
     "rate_means_below_bound_with_maximum_per_person_item_denominator":sum(x["rate_is_below_minimum_with_at_most_m_items"] for x in all_rate_checks),
     "ordinary_unadjusted_omnibus_anova_total_correct_from_printed_summaries_only":{},
     "printed_pairwise_p_and_results_text":[w["table1_total_correct_line_plabel"],w["results_total_correct_line_statement"]],
 }
}
for lab,ns in [("abstract_sizes", w["ordinary_published_abstract_sizes"]),("table1_sizes",[x["table1_printed_n"] for x in rows])]:
    means = [float(x[3]) for x in w["table1"]]
    sds = [float(x[0]) for x in w["table1_raw_row_SDs"]]
    ans["Wasserman_author_manuscript"]["ordinary_unadjusted_omnibus_anova_total_correct_from_printed_summaries_only"][lab]=ordinary_anova(ns,means,sds)

c = q["CN_NORM_stage1"]
m, sd, median, cv, iqr, *_ = c["JLO_table2"]
L,H = interval(sd)
moments=[]
for n in range(2,c["responders"]+1):
    for s in counts(m,n,c["priority_scale_integer_range"][1]):
        d={}
        for label,df in (("sample",n-1),("population",n)):
            qlo, qhi=F(s*s,n)+df*L*L,F(s*s,n)+df*H*H
            d[label]={"Q_range":[r(qlo),r(qhi)],"integer_Q_same_parity_as_S":[
                x for x in range(math.ceil(qlo),math.floor(qhi)+1) if x%2==s%2]}
        moments.append({"N":n,"S":s,"SD_convention":d})
ans["CN_NORM_expert_survey"]={
    "mean_and_SD_integer_moments_at_n_up_to_31":moments,
    "CV_point_percent":r(F(sd)*100/F(m)),
    "published_CV_percent":float(cv),
    "published_median_IQR":[median,iqr],
    "survey_thresholds":c["consensus_screen_thresholds"],
    "final_panel_included_JLO":c["table3_JLO_included"],
    "VOSP_silhouettes_is_separate_table3_tool":c["table3_VOSP_silhouettes_distinct"],
}
t=q["chen_Tianjin_publisher_public_abstract"]
d=t["LBD_CU"]
n1,n2=(t["counts"][t["roles"].index(a)] for a in ("LBD","CU"))
ans["Tianjin_public_abstract_positive_control"]={
    "all_groups_total":sum(t["counts"]),
    "LBD_CU_n":[n1,n2],
    "integer_numerators_for_printed_sensitivity_and_specificity":[
        counts(d["sensitivity_percent"],n1,1,100),counts(d["specificity_percent"],n2,1,100)],
    "possible_half_tied_rank_sum_from_rounded_AUC":[r(F(z,2)) for z in counts(d["AUC"],2*n1*n2,1)],
    "cutoff_separate_role": d["cutoff"],
}
ans["prior_Peven_scoring_roles"]=q["peven_prior_scoring"]
ans["external_DOI_edges"]=q["qualification_edges"]
print(json.dumps(ans, indent=2, sort_keys=True, ensure_ascii=False))
