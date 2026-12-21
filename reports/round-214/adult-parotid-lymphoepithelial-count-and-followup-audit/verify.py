"""Replay only published adult cohort counts and group-average identities."""
from decimal import Decimal as D
from json import dumps

def interval(text):
    q = D(text)
    half_unit = D(1).scaleb(q.as_tuple().exponent) / 2
    return q - half_unit, q + half_unit

def pooled(rows):
    n = sum(w for w, _ in rows)
    total = sum((w * D(v) for w,v in rows),D(0))
    lo = sum((w * interval(v)[0] for w,v in rows),D(0)) / n
    hi = sum((w * interval(v)[1] for w,v in rows),D(0)) / n
    return n, total/n, (lo,hi)

def gap(a,b):
    return max(D(0), a[0]-b[1], b[0]-a[1])

def coerce(p):
    n,m,(lo,hi)=p
    return {"n":n,"central_replay_as_decimal":str(m),"rounding_envelope":[str(lo),str(hi)]}

def str_list(o):
    return [str(v) for v in o]

shen_n,male,female=15,9,7
s_a=interval("3.8")
s_t=interval("4.2")
early_rows=[(3,"4.5"),(3,"1.8"),(4,"7.3")]
late_rows=[(2,"3.0"),(4,"3.2")]
parotid_ned=(11,"3.8")
site_rows=[parotid_ned,(2,"3.0"),(3,"6.3")]
s_e=pooled(early_rows)
s_l=pooled(late_rows)
s_all=pooled(early_rows+late_rows)
s_site=pooled(site_rows)
e_body=interval("4.3")
e_abs_surv=interval("4.8")
l_body=interval("3.1")
assert male+female==16 and (8+7)==15
assert gap(s_a,s_t)==D(".3")
assert gap(s_e[2],e_body)==D(".41")
assert gap(s_e[2],e_abs_surv)==0
assert gap(s_l[2],l_body)==0
assert s_all[0]==s_site[0]==16 and gap(s_all[2],s_t)==gap(s_site[2],s_t)==0
# Same-set hypotheses only; no estimates of any participant or identity.
data={
 "shenzhen":{
    "english_publisher_abstract_group_n":shen_n,"age_range":[24,61],
    "printed_site_count_sum":8+7,
    "parotid_count":8,"submandibular_count":7,
    "printed_sex_count_sum":male+female,"published_sex_counts":[male,female],
    "sex_count_sum_minus_group_n":male+female-shen_n,
    "if_n15_and_male9_kept_female_count":shen_n-male,
    "if_n15_and_female7_kept_male_count":shen_n-female
 },
 "whaley":{
    "all_n":16,"adult_age_range":[18,85],"parotid_n":13,"submandibular_n":3,
    "abstract_overall_mean_follow_up": "3.8",
    "table_2_follow_up_mean":"4.2",
    "abstract_point_rounding_interval":str_list(s_a),
    "table_point_rounding_interval":str_list(s_t),
    "min_gap_all_cohort_mean_follow_up_years":str(gap(s_a,s_t)),
    "stage_I_II_III_table_2_replayed_if_like_arithmetic_means":coerce(s_e),
    "stage_I_II_III_body_mean_follow_up":"4.3",
    "lower_stage_abstract_mean_survival_as_separate_label":"4.8",
    "min_same_field_gap_from_early_stage_replay_to_body_mean":str(gap(s_e[2],e_body)),
    "stage_IV_replay":coerce(s_l),
    "stage_IV_body_mean_follow_up":"3.1",
    "table_2_stage_partition_replay_if_common_arithmetic_mean":coerce(s_all),
    "table_2_site_outcome_partition_replay_if_common_arithmetic_mean":coerce(s_site),
    "min_whole_mean_gap_abstract_to_stage_replay":str(gap(s_a,s_all[2])),
    "min_whole_mean_gap_abstract_to_site_replay":str(gap(s_a,s_site[2])),
    "same_number_table_locations":{
        "parotid_without_evidence_subgroup_n_and_mean":[11,"3.8"],
        "all_sites_without_evidence_subgroup_n_and_mean":[14,"4.3"]
    }
 }
}
print(dumps(data,indent=2,ensure_ascii=False))
