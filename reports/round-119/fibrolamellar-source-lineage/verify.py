#!/usr/bin/env python3
"""Recompute journal/registry aggregate audit checks, using only the Python standard library."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, log, sqrt
from statistics import NormalDist

def pct(k, n):
    return 100*k/n

def shown(k, n, places=1):
    p = Decimal(100)*Decimal(k)/Decimal(n)
    return str(p.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def denominator_matches(k, value, maximum):
    return [n for n in range(k, maximum+1) if shown(k,n)==value]

def p_two_wald(hr,l,u):
    se=log(u/l)/(2*NormalDist().inv_cdf(.975))
    return erfc(abs(log(hr)/se)/sqrt(2))

# Kaseb 2013, Oncology p198–199 and NIHMS author manuscript, Results/Table 1.
kaseb_counts=[12,6,5,8,22,39]
known=sum(kaseb_counts)
full=94
third=sum(kaseb_counts[2:5])
fourth=kaseb_counts[5]
manuscript=["37.2","42.3"]
typeset=["38.2","42.3"]
typeset_stage_III_subcells=[Decimal("5.5"),Decimal("8.8"),Decimal("23.9")]
assert (known,full-known,third,fourth)==(92,2,35,39)
assert shown(third,full)==manuscript[0]
assert str(sum(typeset_stage_III_subcells))==typeset[0]

# Eggert 2013 Table 3: all ages, two diameter columns.
eggert_all=[191,46392]
eggert_small=[31,16988]
eggert_large=[120,15631]
eggert_print=[16,37]
assert [int(shown(k,n,0)) for k,n in zip(eggert_small,eggert_all)]==eggert_print

# Examined positives and specimens only, no specimen rows.
honeyman=[15,15]
exact_lower=(.025**(1/honeyman[1]))
weng={"described_cases":9,"reported_fusion_group":6,"reported_rearrangement_group":3,
      "followed":8,"lost_at_diagnosis":1}
assert weng["reported_fusion_group"]+weng["reported_rearrangement_group"]==weng["described_cases"]
assert weng["followed"]+weng["lost_at_diagnosis"]==weng["described_cases"]

# Chen, Fig. 1 extraction and Table 1 primary-tumor and surgery entries.
chen_start=91087
chen_excluded={"without_positive_histology":39775,"no_evidence_primary":71,
               "unknown_cause_of_death":794,"unknown_survival_time":229}
chen_enrolled=50218
chen_types=[49266,241,82,61,551,17] # classic, FLC, scirrhous, spindle, clear, pleomorphic
chen_primary_yes=[49012,239,82,61,548,17]
chen_primary_no=[254,2,0,0,3,0]
chen_flc_actions={"none":99,"local_destruction":5,"liver_resection":122,
                  "liver_transplantation":13,"unspecified_method":2}
assert chen_enrolled==chen_start-sum(chen_excluded.values())==sum(chen_types)
assert all(a+b==c for a,b,c in zip(chen_primary_yes,chen_primary_no,chen_types))
assert sum(chen_primary_no)==259 and chen_primary_no[1]==2
assert sum(chen_flc_actions.values())==chen_types[1]
enrolled_rare=sum(chen_types[1:])
assert enrolled_rare==2*476
flc_surg=chen_types[1]-chen_flc_actions["none"]
flc_lr=chen_flc_actions["liver_resection"]
assert flc_surg==142 and flc_lr==122 and shown(67,flc_lr)=="54.9"
assert shown(flc_lr,chen_types[1])=="50.6"

# Stipa Cancer 2006, denominator and published follow-up subcohorts.
stipa={"all_pathology_cases":41,"initial_complete_gross_resection":28,
       "initial_unresectable":13,"second_surgery_for_recurrence":17}
assert stipa["all_pathology_cases"]==stipa["initial_complete_gross_resection"]+stipa["initial_unresectable"]
assert shown(17,28,0)=="61" and shown(17,41,0)=="41"

# A direct same estimate/body/table comparison; the conditional log-Wald is corroborative.
rfs_hr,rfs_lo,rfs_hi=3.1,1.09,8.71
rfs_p=p_two_wald(rfs_hr,rfs_lo,rfs_hi)
assert round(rfs_p,2)==.03

data={
    "cco_staging__kaseb_root": {
        "cco_percent_pair":manuscript,"author_manuscript_percent_pair":manuscript,
        "typeset_prose_percent_pair":typeset,"typeset_staged_III_subcells_sum_percent":float(sum(typeset_stage_III_subcells)),
        "count_by_AJCC6_stage_I_II_IIIA_IIIB_IIIC_IV":kaseb_counts,"full_cohort":full,"known_stage":known,
        "count_III_IV":[third,fourth],"percent_III_IV_all_cohort":[pct(third,full),pct(fourth,full)],
        "percent_III_IV_staged_only":[pct(third,known),pct(fourth,known)],
        "nearest_one_decimal_denominator_candidates_upto_94":{
            "manuscript_III":denominator_matches(third,manuscript[0],full),
            "typeset_III":denominator_matches(third,typeset[0],full),
            "IV":denominator_matches(fourth,typeset[1],full)},
        "watanabe_cited_autopsies":660,"watanabe_cited_outcome_node_met_positive":168,
    },
    "cco_size__eggert_reference": {
        "histology_labels":["FLC","HCC-NOS"],"all_sizes":eggert_all,"at_most_5cm":eggert_small,
        "percent_all_enrolled":[pct(k,n) for k,n in zip(eggert_small,eggert_all)],
        "size_outside_printed_two_columns":[n-s-b for s,b,n in zip(eggert_small,eggert_large,eggert_all)],
        "FLC_small_percent_among_size_columns":pct(31,31+120),
    },
    "cco_marker_reference": {
        "el_serag_study_year":2004,"el_serag_confirmed_FLC":68,"el_serag_HCC":7896,
        "honeyman_publication":2014,"difference_years":2014-2004,
        "honeyman_examined_positive_total":honeyman,
        "honeyman_exact_95_binomial_lower_if_independent":exact_lower,
        "domestic_Weng_2026_distinct_reported_evidence_types":weng,
    },
    "kaseb_rfs_sex": {
        "HR":rfs_hr,"CI95":[rfs_lo,rfs_hi],"printed_p_prose":.3,"printed_p_table5":.03,
        "same_coefficient_log_Wald_check_p":rfs_p,"endpoint":"recurrence-free survival",
    },
    "chen_cohort_and_surgery": {
        "figure1_start":chen_start,"figure1_exclusions":chen_excluded,"figure1_enrolled":chen_enrolled,
        "table1_n":[*chen_types],"table1_primary_tumor_yes":chen_primary_yes,
        "table1_primary_tumor_no":chen_primary_no,"primary_no_sum":sum(chen_primary_no),
        "rare_total":enrolled_rare,"training_and_validation_sizes":[476,476],"reported_split":"one SEER cohort, random 1:1",
        "table1_flc_surgery_count":chen_flc_actions,"non_none_surgery_records":flc_surg,
        "LR_pct_all_enrolled_FLC":pct(flc_lr,chen_types[1]),
        "LR_pct_of_non_none_FLC":pct(flc_lr,flc_surg),"printed_discussion_LR_pct":89.2,
        "major_resection_pct_control":pct(67,flc_lr),
        "possible_denominators_for_122_at_printed_89_2_percent":denominator_matches(122,"89.2",chen_types[1]),
    },
    "stipa__guideline_ref78":{
        **stipa,"second_operation_pct_all":pct(17,41),"second_operation_pct_initial_resection":pct(17,28),
        "denominator_switch_change_pp":pct(17,28)-pct(17,41),"published_guideline_pct":61,
        "post_second_operation_median_months_unchanged":26,
    },
}
print(json.dumps(data,ensure_ascii=False,indent=2,sort_keys=True))
