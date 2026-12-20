#!/usr/bin/env python3
"""Offline check using only printed clinical aggregates. Python standard library."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import combinations
from math import comb, erfc, exp, log, sqrt
import json

def approx(x):
    return round(float(x), 12)

def pstr(x, places):
    d = Decimal(x.numerator) / Decimal(x.denominator)
    return format(d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP), "f")

def exact_fisher(cases1, n1, cases2, n2):
    total = cases1 + cases2
    mass = [comb(n1, j) * comb(n2, total-j)
            for j in range(max(0, total-n2), min(n1, total)+1)]
    obs = comb(n1, cases1) * comb(n2, cases2)
    assert sum(mass) == comb(n1+n2, total)
    return Fraction(sum(p for p in mass if p <= obs), sum(mass))

def pearson(cases1, n1, cases2, n2):
    a, b, c, d = cases1, n1-cases1, cases2, n2-cases2
    statistic = Fraction((a+b+c+d)*(a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
    return {"input_cases_and_totals": [a, n1, c, n2],
            "chi_squared": approx(statistic), "p": approx(erfc(sqrt(statistic/2))),
            "fisher_p": approx(exact_fisher(a,n1,c,n2))}

def chen_outcomes(groups, target, print_p):
    assert all(sum(row[i] for row in groups.values()) > 0 for i in (0,1))
    def eval_set(compare):
        cols = [target, *compare]
        a,b = groups[target]
        n1,n2 = [sum(groups[k][i] for k in cols) for i in (0,1)]
        p = exact_fisher(a,n1,b,n2)
        return {"comparisons": list(compare), "cases_and_totals": [a,n1,b,n2],
                "p": approx(p), "p_at_table_precision": pstr(p,3), "p_exact": str(p)}
    others = [x for x in groups if x != target]
    all_options = [eval_set(comp) for n in range(1,len(others)+1)
                   for comp in combinations(others,n)]
    return {"printed_p": print_p,
            "entire_groups": eval_set(others),
            "complete_outcomes": eval_set([x for x in others if x != "loss"]),
            "target_versus_remission": eval_set(["remission"]),
            "all_matching_comparator_subsets_at_table_precision":
                [{k:opt[k] for k in ("comparisons","cases_and_totals","p")}
                 for opt in all_options if opt["p_at_table_precision"] == print_p]}

def check():
    n_odd,n_even = 37,54
    s_odd=Fraction(2*36-1,2)
    s_even=Fraction(2*24-1,2)
    total_min=(n_odd//2+1)*s_odd+(n_even//2+1)*s_even
    max_min=Fraction(2*132-1,2)
    n=n_odd+n_even
    b,se,hr=12.27,100.78,316.12
    assert n==91 and total_min == Fraction(2665,2)
    assert total_min/n > Fraction(25,2)
    i=dict(bone=93, renal=16, mixed=84, other=41)
    assert sum(i.values())==234
    pp={k:pstr(Fraction(v*100,234),2) for k,v in i.items()}
    m=[j for j in range(235) if pstr(Fraction(j*100,234),2)=="34.62"]
    assert m==[81] and pp==dict(bone="39.74", renal="6.84", mixed="35.90", other="17.52")
    w={"table_i":{"recurrence_sizes":[n_odd,n_even],"medians_months":[36,24],
                  "text_mean_months":12,"text_max_months":132,
                  "median_lower_bounds_months":[float(s_odd),float(s_even)],
                  "mean_lower_bound_months":approx(total_min/n),
                  "mean_lower_bound_if_same_132_month_max":approx((total_min+max_min-s_odd)/n),
                  "reported_clinical_group_counts":i,
                  "recalculated_clinical_group_percentages":pp,
                  "mixed_printed_percentage":"34.62",
                  "integer_numerators_at_mixed_percentage":m},
       "tables_ii_iv":{
           "ii_recurrence_control":pearson(54,87,37,128),
           "iii_disease_specific_death":pearson(9,87,16,128),
           "iv_recurrent_group_death_control":pearson(11,65,14,26),
           "iii_printed_pearson_chi_squared":0.23, "iii_printed_p":0.885,
           "reported_separate_logrank_chi_squared":0.021, "reported_separate_logrank_p":0.885},
       "table_v_distant_metastasis_survival":{
          "printed_beta":b,"printed_se":se,"printed_hr":hr,"printed_wald":0.02,
          "printed_p":0.90,"printed_ci_upper":325.28,
          "exp_beta":approx(exp(b)),"exp_beta_rounded_interval":[approx(exp(b-.005)),approx(exp(b+.005))],
          "log_printed_hr":approx(log(hr)),"ordinary_wald_chi_squared":approx((b/se)**2),
          "ordinary_wald_p":approx(erfc(abs(b/se)/sqrt(2))),
          "nominal_wald_ci_upper":format(exp(b+1.96*se),".9e"),
          "control_reoperation_printed_beta":-2.64, "control_reoperation_printed_hr":0.07,
          "control_reoperation_exp_beta":approx(exp(-2.64))}}
    assert round(w["tables_ii_iv"]["iii_disease_specific_death"]["chi_squared"],2)==.23
    assert round(w["tables_ii_iv"]["ii_recurrence_control"]["chi_squared"],2)==23.33
    assert round(w["tables_ii_iv"]["iv_recurrent_group_death_control"]["chi_squared"],2)==12.71
    ln_pos=("7.117","1.423–35.785","0.017")
    radiation_header=("7.117","1.423–35.785","0.017")
    radiation_yes=("1.836","0.680–4.958","0.230")
    age=("3.262","1.870–5.689","<0.001")
    second_other=("3.262","1.870–5.689","<0.001")
    first_other=("1.745","0.991–3.073","0.054")
    t={"frontiers_table_2_css":{"ln_positive":ln_pos,"radiation_header":radiation_header,
        "radiation_yes_control":radiation_yes,"exact_fields_in_header_match":
        sum(x==y for x,y in zip(ln_pos,radiation_header, strict=True))},
       "frontiers_table_3_os":{"age_gt_66":age,"second_marital_others":second_other,
        "first_marital_others_control":first_other,"exact_fields_in_duplicate_match":
        sum(x==y for x,y in zip(age,second_other, strict=True))},
       "published_sample_sizes":{"2021_chinese_primary_n":59,"2022_training_seer_n":342,
                                  "2022_zhengzhou_external_n":59,
                                  "published_same_site_and_initial_surgery_years":[2012,2020]}}
    assert ln_pos==radiation_header!=radiation_yes and age==second_other!=first_other
    pc={"remission":(1,4),"persistent_or_locoregional":(11,3),"metastasis":(5,11),"loss":(0,3)}
    apa={"remission":(6,18),"persistent_or_locoregional":(2,0),"metastasis":(0,0),"loss":(0,5)}
    assert [sum(x) for x in zip(*pc.values())]==[17,21]
    assert [sum(x) for x in zip(*apa.values())]==[8,23]
    c={"table_4_pc_persistent_or_locoregional":chen_outcomes(pc,"persistent_or_locoregional","0.038"),
       "table_4_pc_metastasis":chen_outcomes(pc,"metastasis","1.000"),
       "table_4_apa_persistent_or_locoregional_control":chen_outcomes(apa,"persistent_or_locoregional","0.086"),
       "table_2_apa_cohort":{"combined_events":4,"total":79,"lost":16,
                              "full_percentage":approx(Fraction(400,79)),
                              "full_percentage_at_printed_precision":pstr(Fraction(400,79),1),
                              "discussion_printed_percentage":"3.9",
                              "if_three_true_recurrences_over_full_cohort_percentage":approx(Fraction(300,79)),
                              "known_outcome_only_percentage":approx(Fraction(400,63))}}
    assert c["table_4_pc_persistent_or_locoregional"]["target_versus_remission"]["p_at_table_precision"] == "0.038"
    assert c["table_4_pc_metastasis"]["target_versus_remission"]["p_at_table_precision"] == "1.000"
    assert c["table_4_apa_persistent_or_locoregional_control"]["complete_outcomes"]["p_at_table_precision"] == "0.086"
    assert c["table_2_apa_cohort"]["full_percentage_at_printed_precision"]=="5.1"
    return {"wang_234":w,"tao_59_translation_and_table_structure":t,"chen_320":c}

if __name__ == "__main__":
    print(json.dumps(check(),indent=2,ensure_ascii=False,sort_keys=True))
