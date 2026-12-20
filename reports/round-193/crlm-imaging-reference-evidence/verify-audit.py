"""Reproduce public aggregate checks. Python 3, stdlib only."""
from fractions import Fraction as F
from itertools import product
import json
from math import comb, erfc, sqrt
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def fits(x, p):
    digits=len(p.split(".")[1]) if "." in p else 0
    return abs(x-F(p)) <= F(1, 2*10**digits)


def numerator(n,p):
    return [k for k in range(n+1) if fits(F(100*k,n),p)]


def pct(k,n):
    return float(F(100*k,n))


def exact(a,b):
    return float(min(F(1),F(2*sum(comb(a+b,k) for k in range(min(a,b)+1)),2**(a+b))))


def paired(n,a,b):
    return [{"first_only":a-t,"second_only":b-t,"exact_two_sided_p":exact(a-t,b-t)}
           for t in range(max(0,a+b-n),min(a,b)+1)]


def prange(values):
    return [min(r["exact_two_sided_p"] for r in values),max(r["exact_two_sided_p"] for r in values)]


def chisq_of_independent_equal_n(n,a,b):
    total=a+b
    if total==0 or total==2*n:
        return None
    chi=F(2*n*(a-b)**2,total*(2*n-total))
    return {"chi_square":float(chi),"p_df1":erfc(sqrt(float(chi)/2))}


t=D["tang"]
tn=t["lesions"];tm,tc=t["all_detected_mri_ct"]
assert all(fits(F(100*k,tn),p) for k,p in zip((tm,tc),t["all_detected_pct_mri_ct"]))
t_small=[]
for b in t["small"]:
    possibilities=[(n,a,c) for n in range(1,tn+1)
                   for a,c in product(numerator(n,b["mri"]),numerator(n,b["ct"]))]
    min_misses=min(n-a for n,a,c in possibilities)
    ni,ai,ci=possibilities[0]
    t_small.append({"size_cm":b["size_cm"],"minimum_n_witness":[ni,ai,ci],
                    "possible_common_denominators":[n for n,a,c in possibilities],
                    "minimum_mri_misses":min_misses,
                    "printed_P":b["reported_p"],
                    "independent_Pearson_at_minimum_n":chisq_of_independent_equal_n(ni,ai,ci),
                    "exact_paired_p_range_at_minimum_n":prange(paired(ni,ai,ci))})
t_joint_min=sum(b["minimum_mri_misses"] for b in t_small)
assert t_joint_min==8 and tn-tm==7
t_possible_both=[a+b for a,b in product(*[x["possible_common_denominators"] for x in t_small]) if a+b<=tn]
assert t_possible_both
t_res={"whole_set_pct":[pct(tm,tn),pct(tc,tn)],
       "whole_set_MRI_false_negatives":tn-tm,
       "whole_set_exact_paired_lesion_p_range":prange(paired(tn,tm,tc)),
       "small_strata":t_small,
       "minimum_missed_lesions_if_both_strata_share_the_reported_denominators":t_joint_min,
       "highest_possible_overall_MRI_detections_given_small_strata_minimum":tn-t_joint_min,
       "highest_possible_overall_MRI_rate_pct_given_small_strata_minimum":pct(tn-t_joint_min,tn)}


z=D["zhou"];zct=z["table2_patient_groups_n_MRI_CT"][1];zmri=z["table2_patient_groups_n_MRI_CT"][0]
relct=z["patient_CT_group_CT_PETMR_PETCT_hits"][2]
zr=z["patient_CT_group_CT_PETMR_PETCT_percent"][2]
z_n_in_table_mri_ct=z["table2_patient_groups_n_MRI_CT"]
total_PETCT_votes=z["patient_MRI_group_MRI_PETMR_PETCT_hits"][2]+relct
z_unlisted=z["included_patients"]-sum(z_n_in_table_mri_ct)
assert z_unlisted==1 and z["initial_patients"]-sum(z["excluded_counts"])==z["included_patients"]
z_les_m=z["lesions_MRI_group_MRI_PETMR_PETCT_hits"]
z_les_c=z["lesions_CT_group_CT_PETMR_PETCT_hits"]
z_les_n_m,z_les_n_c=z["reference_lesions_n_MRI_CT"]
z_les_n=z["lesions_reference_abstract_n"]
assert z_les_n==z_les_n_m+z_les_n_c
lp=[(z_les_m[1]+z_les_c[1],z_les_n),(z_les_m[0],z_les_n_m),(z_les_c[0],z_les_n_c),(z_les_m[2]+z_les_c[2],z_les_n)]
z_lesion_matches=[fits(F(100*a,b),i) for (a,b),i in zip(lp,z["lesions_reported_PETMR_MRI_CT_PETCT_percent"])]
assert z_lesion_matches==[True,True,True,False]
z_res={"different_modality_patient_denominators_in_table_1_and_Results":[z["table1_MRI_CT_patients"],z["results_MRI_CT_patients"]],
       "CT_subgroup_PET_CT_patient_table2_printed_numerator_denominator_pct":[relct,zct,zr],
       "observed_ratio_pct":pct(relct,zct),
       "observed_ratio_if_one_additional_subject_pct":pct(relct,zct+z_unlisted),
       "implied_integer_from_pct_with_table2_n":[zct,numerator(zct,zr)],
       "PET_CT_raw_patient_hits_from_table2":total_PETCT_votes,
       "max_patient_hits_with_one_more_and_same_label":total_PETCT_votes+z_unlisted,
       "overall_results_patient_hits_if_same_label":z["included_patients"]-z["petct_results_patients_no_metastasis"],
       "lesion_controls_numerator_denominator":lp,
       "lesion_controls_pct":[pct(a,b) for a,b in lp],
       "lesion_controls_rounded_matches":z_lesion_matches,
       "PET_MR_vs_MRI_same_lesions_exact_paired_p_range":prange(paired(z_les_n_m,z_les_m[1],z_les_m[0])),
       "PET_MR_vs_CT_same_lesions_exact_paired_p_range":prange(paired(z_les_n_c,z_les_c[1],z_les_c[0]))}


h=D["huang_choi"]
diff=[float(F(s)-F(t)) for s,t in zip(h["review_summary_sensitivity"],h["meta_summary_sensitivity"])]
assert diff==[-0.9,0.0,0.0]
h_res={"delta_review_minus_source_percentage_points":dict(zip(h["modalities"],diff)),
       "printed_mri_advantage_over_CT_review_pp":float(F(h["review_summary_sensitivity"][1])-F(h["review_summary_sensitivity"][0])),
       "mri_advantage_over_CT_source_pp":float(F(h["meta_summary_sensitivity"][1])-F(h["meta_summary_sensitivity"][0]))}


g=D["granata"];f=g["method_patient_flow_counts"];gn=g["all_metastatic_lesions"];rc=g["controls_n"]
g_counts={}
for key in ("mri","ct"):
    g_counts[key]=[
        {"reader":i,"printed_numerator":k,"printed_pct":p,
         "computed_pct":pct(k,gn),"rounded_match":fits(F(100*k,gn),p),
         "same_denominator_implied_numerator_candidates":numerator(gn,p)}
        for i,(k,p) in enumerate(zip(g["reader_"+key+"_counts"],g["reader_"+key+"_pct"]),1)]
gnc=[[numerator(rc,p) for p in g["controls_"+k+"_pct"]] for k in ("MRI","CT")]
assert all(len(i)==1 for q in gnc for i in q)
g_controls=[]
for i,((a,),(b,),p) in enumerate(zip(*gnc,g["controls_pct_comparison_reported_P"]),1):
    g_controls.append({"reader":i,"n_reference_negative":rc,"MRI_CT_true_negatives":[a,b],
                       "printed_p":p,"exact_paired_p_range":prange(paired(rc,a,b)),
                       "ordinary_independent_pearson":chisq_of_independent_equal_n(rc,a,b)})
g_flow=[f["first"]-f["drop1"],f["post_drop1_printed"]-f["drop2"],f["first"]-f["drop1"]-f["drop2"]]
g_res={"raw_reader_counts":g_counts,
       "flow_first_minus_68_then_printed210_minus82_then_initial_minus_both":g_flow,
       "reported_range_minimums_mm":[g["size_range_method_mm"][0],g["size_range_results_mm"][0]],
       "no_lesion_below_10mm_under_stated_ranges":all(m>=10 for m in [g["size_range_method_mm"][0],g["size_range_results_mm"][0]]),
       "misses_from_consensus_MRI_CT":[gn-k for k in g["consensus_MRI_CT_hits"]],
       "listed_location_misses_MRI_CT":[g["mri_missed_count_location"],sum(g["ct_missed_count_location"])],
       "matching_miss_counts_from_reader_3_MRI_and_reader_2_CT":[gn-g["reader_mri_counts"][2],gn-g["reader_ct_counts"][1]],
       "specificity_standard_accuracy_comparisons_controls":g_controls,
       "reference_adjacency":g["references_mentioned_in_discussion"]}


v=D["zech"];vden=v["efficacy_denominators"];va=v["table4_row_totals"];vo=v["table4_printed_lower_equal_higher"]
cc=v["table4_same_row_corrected_ECCM_lower"]+sum(vo[1][1:])+v["table4_eccm_one_unassessable"]
assert cc==va[1]
v_res={"primary_additional_imaging_rate_pct":[pct(a,b) for a,b in zip(v["additional_imaging_required"],vden)],
       "efficacy_group_positive_rate_pct":[pct(a,b) for a,b in zip(v["reported_metastatic_patients"],vden)],
       "efficacy_group_matching_printed_positive_rate":[fits(F(100*a,b),p) for a,b,p in zip(v["reported_metastatic_patients"],vden,v["reported_metastatic_patient_pct"])],
       "secondary_same_lesion_number_patient_rate_pct":[pct(a,b) for a,b in zip(v["table4_matching_lesion_count"],va)],
       "table4_original_group_row_totals":[sum(x) for x in vo],
       "table4_already_corrected_ECCM_total_plus_one_unassessable":cc}
print(json.dumps({"tang_2020":t_res,"zhou_2021":z_res,"huang_2021_choi_2018":h_res,
                  "granata_2019":g_res,"zech_VALUE_2014":v_res,"independent_small_lesion_control":D["scharitzer"]},
                  ensure_ascii=False,indent=2,sort_keys=True))
