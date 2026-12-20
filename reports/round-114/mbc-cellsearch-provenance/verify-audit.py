#!/usr/bin/env python3
"""Offline reproduction from published study-level and table-level aggregates."""
import json
import math
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def rnd(x):
    return round(x, 9)

def fixed(rows):
    y = [math.log(r[1]) for r in rows]
    w = [(3.92 / math.log(r[3] / r[2])) ** 2 for r in rows]
    W = math.fsum(w)
    m = math.fsum(i*j for i, j in zip(w, y)) / W
    s = 1 / math.sqrt(W)
    q = math.fsum(i * (j-m)**2 for i,j in zip(w,y))
    df = len(rows) - 1
    i2 = max(0, (q-df)/q)
    return {"effects_n":len(rows), "HR":rnd(math.exp(m)), "CI95":[rnd(math.exp(m-1.96*s)),rnd(math.exp(m+1.96*s))],
            "sum_inverse_variance":rnd(W), "Q":rnd(q), "I2_percent":rnd(100*i2)}

def table_2x2(a, b):
    k, n1 = a
    j, n2 = b
    n = n1+n2
    t = k+j
    def prob_num(i):
        return math.comb(n1, i)*math.comb(n2, t-i)
    ob = prob_num(k)
    fish = sum(prob_num(i) for i in range(max(0, t-n2),min(n1,t)+1)
               if prob_num(i)<=ob) / math.comb(n,t)
    dif = abs(k*n2-j*n1)
    den = n1*n2*t*(n-t)
    chi = n*dif*dif/den
    corrected = n*max(0,dif-n/2)**2/den
    return {"row_rates_percent":[rnd(100*k/n1),rnd(100*j/n2)], "fisher_p":rnd(fish),
            "pearson_p":rnd(math.erfc(math.sqrt(chi/2))),
            "yates_p":rnd(math.erfc(math.sqrt(corrected/2)))}

z=D["zhang_2012"]
rows=z["figure_2d"]["rows"]
assert len(rows)==23
t=z["table_1"]
group={}
for _,n,stage in t["rows"]:
    stage={"M ₀":"early","M ₁":"metastatic","M ₀ , M ₁":"mixed"}[stage]
    a=group.setdefault(stage,{"article_rows":0,"patient_entries":0})
    a["article_rows"]+=1
    a["patient_entries"]+=n
assert sum(a["article_rows"] for a in group.values())==49
for k,a in group.items():
    a["body_n"]=t["printed_"+k+"_n"]
    a["difference"]=a["patient_entries"]-a["body_n"]
tot=sum(a["patient_entries"] for a in group.values())
anc=z["population_anchors"]
assert anc["NEJM_training"]+anc["NEJM_validation"]==anc["NEJM_total"]
case_duplicates=anc["Hayes_baseline"]+anc["Budd_imaging_subset"]-anc["NEJM_total"]
assert case_duplicates==anc["Budd_imaging_subset"]

tag=["Budd 2006 mid","Hayes 2006 mid","Hayes 2006 baseline"]
by_name={r[0]:r for r in rows}
for name,key in zip(tag,["Budd_univariate_ctc_stat","Hayes_first_followup_stat","Hayes_baseline_stat"]):
    assert by_name[name][1:4]==anc[key]
sim={}
for keep in tag:
    sim[keep]=fixed([r for r in rows if r[0] not in tag or r[0]==keep])
o1={"table_1_stage_count_reconstruction":group, "table_1_sum":tot,
    "table_1_minus_abstract":tot-t["printed_overall_n"],
    "same_origin_pair_rows_n":anc["Hayes_baseline"]+anc["Budd_imaging_subset"],
    "same_origin_pair_distinct_n":anc["NEJM_total"],
    "minimum_repeated_M1_entries":case_duplicates,
    "minimum_repeated_M1_entry_percent":rnd(100*case_duplicates/group["metastatic"]["patient_entries"]),
    "maximum_distinct_M1_after_one_confirmed_group":group["metastatic"]["patient_entries"]-case_duplicates,
    "hayes_first_visit_and_budd_imaging_set_overlap_bounds":[
         max(0,anc["Hayes_first_followup"]+anc["Budd_imaging_subset"]-anc["NEJM_total"]),
         min(anc["Hayes_first_followup"],anc["Budd_imaging_subset"])],
    "all_printed_weight_pct_sum_rounded":rnd(math.fsum(r[4] for r in rows)),
    "three_recurring_effects_printed_weight_pct":rnd(math.fsum(by_name[k][4] for k in tag)),
    "reconstructed_all_rows":fixed(rows), "keep_one_origin_effect_only":sim,
    "early_consensus_numeric_match":D["consensus_2021"]["early"]==z["figure_2a_early_dfs"],
    "metastatic_OS_consensus_numeric_match":D["consensus_2021"]["metastatic_os"]==z["figure_2d"]["printed_overall"]}

j=D["cbcsg004_jiang_2013"]
s=D["shi_2018"]
negative=s["cohort_n"]-s["positive_at_least_1"]
assert negative>s["cohort_n"]//2
assert s["positive_at_least_1"]==s["positive_1_to_4"]+s["positive_at_least_5"]
assert j["assessable"]-j["first_draw"]==j["first_draw_unavailable_reported"]
m=j["first_draw_unavailable_reported"]
hr=s["cite_j_both_times"]
o2={"CBCSG004_first_draw_missing_percent_by_enrolled_and_assessable":[rnd(100*m/j["enrollment"]),rnd(100*m/j["assessable"])],
    "CBCSG004_enrolled_assessable_first_second":[j["enrollment"],j["assessable"],j["first_draw"],j["second_draw"]],
    "later_introduction_HR_CI_and_P_exact_pair_match_by_source_time":{k:sum(a[e]==hr[e] for e in hr) for k,a in j["rows"].items()},
    "shi_count_equal_zero":negative,
    "shi_all_cohort_median":0,"shi_min_positive_threshold_percent":rnd(100*s["positive_at_least_1"]/s["cohort_n"]),
    "shi_at_least_five_threshold_percent":rnd(100*s["positive_at_least_5"]/s["cohort_n"]),
    "shi_sharp_upper_bound_gmean_ctc_plus_1_all_patients":rnd(math.exp(
       (s["positive_1_to_4"]*math.log(5)+s["positive_at_least_5"]*math.log(1+s["published_range"][1]))/s["cohort_n"])),
    "shi_t2_hdl_low_vs_normal":table_2x2(s["t2_hdl"]["low"],s["t2_hdl"]["normal"]),
    "shi_fig3a_minus_t2_low_minus_normal_percent_points":rnd((s["fig3a_hdl"]["low_percent"]-s["fig3a_hdl"]["normal_percent"])-
       (100*s["t2_hdl"]["low"][0]/s["t2_hdl"]["low"][1]-100*s["t2_hdl"]["normal"][0]/s["t2_hdl"]["normal"][1])),
    "shi_t4_hba1c_high_vs_normal":table_2x2(s["t4_hba1c"]["high"],s["t4_hba1c"]["normal"])}

l=D["li_2024"]
o3={k:table_2x2(v["CellSearch"],v["CellCollector"]) for k,v in l.items()}
print(json.dumps({"zhang_2012_and_consensus_2021":o1,"cbcsg004_and_shi_2018":o2,"li_2024":o3},ensure_ascii=False,indent=2,sort_keys=True))
