#!/usr/bin/env python3
"""Aggregate counts and published metric definitions only; no scans or subject IDs."""
import argparse
import json
import math
import re
import xml.etree.ElementTree as ET
from fractions import Fraction as F
from pathlib import Path

S=json.loads(Path(__file__).with_name("source-values.json").read_text())
a=argparse.ArgumentParser()
a.add_argument("--meddc-xml",type=Path,help="optional local NLM JATS article, see sources.md")
o=a.parse_args()

def r(x): return round(float(x),8)

def matches(x,show,truncate=False):
    p=10**len(show.split(".")[-1])
    m=F(show)
    if truncate: return m<=x<m+F(1,p)
    b=F(1,2*p)
    # Inclusive endpoints admit any treatment of exact final-place ties.
    return m-b<=x<=m+b

def validtn(p,n,t):
    return [k for k in range(n+1) if matches(F(k,n),t)]

def fits(n,vals,truncate=False):
    solutions={}
    for p in range(1,n):
        q=n-p
        rows=[]
        for tp in range(p+1):
            if not matches(F(tp,p),vals[0],truncate):
                continue
            for tn in range(q+1):
                if matches(F(tn,q),vals[1],truncate) and matches(F(tp+tn,n),vals[2],truncate):
                    rows.append([tp,p-tp,tn,q-tn])
        if rows:
            solutions[p]=rows
    return solutions

def solutions_for(ntr,nte,models,positive,negative,scheme=False):
    result={}
    for mod,record in models.items():
        train=fits(ntr,record["train"],scheme)
        test=fits(nte,record["test"],scheme)
        result[mod]={"train_solutions":train,"test_solutions":test,
            "largest_positive_sum_if_both_nonempty":max(train)+max(test) if train and test else None,
            "joint_if_positive_as_written":[p for p in train if positive-p in test],
            "joint_if_opposite_class_is_positive":[p for p in train if negative-p in test]}
    ss=[set(z["test_solutions"]) for z in result.values()]
    result["common_test_positive_n"]=sorted(set.intersection(*ss))
    ss_mir=[t|{nte-k for k in t} for t in ss]
    result["common_test_positive_n_allow_different_positive_orientation"]=sorted(set.intersection(*ss_mir))
    return result

l=S["li_2023"]
tl=l["body_table_1_marker_column_totals"]
assert [sum(tl[:2]),sum(tl[2:])]==l["body_patient_margins"]
ll=l["body_pool_training_test_ROI_n"]
assert sum(ll)==sum(l["body_ROI_margins"])
lr={"roi_margins_nearest_rounding":solutions_for(*ll,l["reported_rates_section_2_3"],*l["body_ROI_margins"]),
    "patient_margins_nearest_rounding":solutions_for(70,30,l["reported_rates_section_2_3"],*l["body_patient_margins"]),
    "roi_margins_if_every_metric_was_truncated":solutions_for(*ll,l["reported_rates_section_2_3"],*l["body_ROI_margins"],True),
    "abstract_minus_body_patient_pos_neg":[a-b for a,b in zip(l["abstract_patients_positive_negative"],l["body_patient_margins"])]}

h=S["ha_2026"]
def chi(a,b,c,d):
    n=a+b+c+d
    stat=F(n*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))
    return stat,math.erfc(math.sqrt(float(stat)/2))

ha={}
for (k,v),p in zip(h["table_3_order_hgg_present_absent_mets_present_absent"].items(),h["table_3_printed_binary_chi2_in_order"]):
    z,pval=chi(*v); ha[k]={"pearson_chi2":r(z),"p":r(pval),"chi2_matches_print":matches(z,p)}
a0,b0,c0,d0=h["table_3_order_hgg_present_absent_mets_present_absent"]["molding_sign"]
ha["molding_sbm_percent_from_count"]=r(100*F(c0,c0+d0))
cf=[k for k in range(c0+d0+1) if matches(100*F(k,c0+d0),h["table_3_printed_molding_mets_pct"])]
ha["molding_sbm_count_matching_printed_pct"]=cf
ha["molding_chi2_if_using_count_from_percentage"]=[r(chi(a0,b0,k,c0+d0-k)[0]) for k in cf]
ha["combined_sensitivity_specificity_numerators"]= [
    [k for k in range(n+1) if matches(100*F(k,n),p)]
    for n,p in zip(h["table_3_groups_n"],h["table_4_combined_sens_spec_pct"])]

b=S["brats_2023_v3"]
br=b["table_2"]
totals=dict(zip(b["table_2_group_row_order"],map(sum,zip(*br.values()))))
for nums in br.values(): assert nums[0]==sum(nums[1:])
core=totals["core_train"]+totals["validation"]+totals["test"]
allrows=core+totals["optional_train"]
u=S["rudie_2024"]
w=S["meddc_2025"]
scan,pt,les=u["UCSF_exams_patients_lesions"]
assert [scan,pt,les]==w["described_UCSF_exams_patients_lesions"]
wm=w["table_3_Patient_Wise_Dice_mean_sd"]
bt=b["table_6_WT_lesion_dice_team_mean_sd"]
if o.meddc_xml:
    t=ET.parse(o.meddc_xml)
    root=t.find('.//table-wrap[@id="T3"]')
    assert root is not None
    saw={}
    for tr in root.findall('.//tr'):
        els=[" ".join("".join(td.itertext()).split()) for td in list(tr)]
        for team in bt:
            if team in els:
                j=els.index(team)
                saw[team]=list(re.fullmatch(r"(\d+\.\d+)\((\d+\.\d+)\)",els[j+4]).groups())
    assert all([F(x) for x in saw[team]]==[F(x) for x in wm[team]] for team in bt)

mean,sd=map(F,u["mean_sd_per_lesion_cubic_cm"])
mean_upper=mean+F(1,200)
sd_lower=sd-F(1,20)
assert mean_upper*mean_upper<sd_lower*sd_lower*F(les-1,les)
max_lower=mean_upper+sd_lower*sd_lower*F(les-1,les)/mean_upper
brats={"challenge_table_2_sums":totals,"combined_training_core_plus_optional":totals["core_train"]+totals["optional_train"],
       "all_excluded_out_challenge_table_2_total":allrows,"core_stages_total_without_optional":core,
       "meddc_reported_n_minus_all_excluded_out_challenge_table_2":w["described_brats_n"]-allrows,
       "optional_UCSF_exams_as_fraction_of_original_UCSF_exams":str(F(br["UCSF"][3],scan)),
       "core_ET_lesions_sum_over_three_stages":sum(b["table_3_enhancing_lesions_core_train_validation_test"]),
       "named_challenge_team_scores_match_early_WT_mean_sd": {k:bt[k]==wm[k] for k in bt},
       "UCSF_lesions_per_scan":r(F(les,scan)),
       "UCSF_lesions_per_unique_patient_aggregate_division":r(F(les,pt)),
       "UCSF_per_lesion_max_lower_bound_if_original_mean_sd_and_n":r(max_lower)}
def cube(z):return {(x,y,k) for x in range(3) for y in range(3) for k in range(z,z+3)}
def d(u,v): return F(2*len(u&v),len(u)+len(v))
g1,g2,p1,p2=map(cube,[0,12,0,24])
toy={"same_masks_components": [len(g1),len(g2),len(p1),len(p2)],
     "whole_patient_mask_dice":r(d(g1|g2,p1|p2)),
     "mean_for_matched_component_only":r(d(g1,p1)),
     "including_one_fn_and_one_fp_as_zero":r((d(g1,p1)+0+0)/3)}
print(json.dumps({"li":lr,"ha":ha,"challenge_and_ucsf":brats,"synthetic_dice_positive_control":toy},
                 sort_keys=True,indent=2,ensure_ascii=False))
