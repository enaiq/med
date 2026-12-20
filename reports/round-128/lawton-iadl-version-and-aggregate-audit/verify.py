#!/usr/bin/env python3
"""Offline checks of published aggregates, using the Python standard library."""
from fractions import Fraction as D
import json
import math
from pathlib import Path

here = Path(__file__).resolve().parent
inp = json.loads((here / "inputs.json").read_text(encoding="utf-8"))


def p(s):
    return D(1,2*10**len(str(s).partition(".")[2]))


def rndv(a):
    return float(f"{float(a):.12g}")


def rounds_to(v, s):
    return abs(v-D(s))<=p(s)


def ipart(lo,hi):
    return list(range(math.ceil(lo),math.floor(hi)+1))


def sum_window_n(n,v):
    return ipart(n*(D(v)-p(v)),n*(D(v)+p(v)))


t = inp["li_tianjin_2017"]
N=t["n"]
assert sum(t["sex"])==N and sum(z["items"] for z in t["table2"])==t["items"]
adj = {}
for row in t["table2"]:
    lo,hi = row["range"]
    n=row["n"]
    mn=row["mean"]
    assert n>1
    min_mean = D(hi+(n-1)*lo,n)
    max_mean = D(lo+(n-1)*hi,n)
    valid_totals=sum_window_n(n,mn)
    compatible=sum((n-1)*lo+hi<=v<=(n-1)*hi+lo for v in valid_totals)
    scores_possible = [row["items"]*t["item_min"],row["items"]*t["item_max"]]
    trial=hi//10 if hi>=10 and hi%10==0 else None
    candidate=trial is not None and scores_possible[0]<=lo<=trial<=scores_possible[1] and any(
        (n-1)*lo+trial<=v<=(n-1)*trial+lo for v in valid_totals)
    assert rounds_to(D(100*n,N),row["percent"])
    adj[row["key"]]={"published_mean":float(mn),"published_range":[lo,hi],
        "n":n,"prevalence_in_effective_n_pct":rndv(D(100*n,N)),
        "simple_subscore_possible_range":scores_possible,
        "mean_bounds_given_both_observed_extremes":[rndv(min_mean),rndv(max_mean)],
        "number_of_compatible_integer_totals":compatible,
        "hypothetical_end_digit_deletion_upper":trial,"hypothetical_candidate_in_bounds":candidate,
        "published_overall_adl_range":row["overall_adl_range"]}
assert sum(o["number_of_compatible_integer_totals"]==0 for o in adj.values())==3
assert sum(o["hypothetical_candidate_in_bounds"] for o in adj.values())==3
below=t["below_or_equal_cut_count"]
assert rounds_to(D(100*below,N),t["results_reported_percent_below_or_equal"])
tib = {"printed_subgroups":adj,
       "n":N,"case_count_gt26":N-below,"case_share_gt26_pct":rndv(D(100*(N-below),N)),
       "case_count_le26":below,"case_share_le26_pct":rndv(D(100*below,N)),
       "any_item_decrease_if_total_gt20_count":N-t["score20_count"],
       "any_item_decrease_if_total_gt20_pct":rndv(D(100*(N-t["score20_count"]),N)),
       "count_with_at_least_one_subgroup_if_using_tools_counts_as_impairment_lower":t["table2"][0]["n"]}

j=inp["jian_2014_and_adc"]
assert j["n"]==j["healthy_n"]+j["mci_n"]+j["dementia_n"]
def count_grid(n,pr):
    return [n0 for n0 in range(n+1) if rounds_to(D(n0,n),pr)]
dementia_pos=count_grid(j["dementia_n"],j["printed_both_sensitivity"])
mci_neg=count_grid(j["mci_n"],j["printed_both_specificity"])
adc_dementia_pos=count_grid(j["dementia_n"],j["adc_iadl_sensitivity"])
adc_mci_neg=count_grid(j["mci_n"],j["adc_iadl_specificity"])
assert dementia_pos==[46] and mci_neg==[54] and adc_dementia_pos==[47] and adc_mci_neg==[54]
Bmin=j["items_basic"]*j["score_per_item"][0]
Icut=int(j["iadl_rule"][2:]); full_cut=int(j["total_rule"][2:])
assert Bmin+Icut==full_cut
jan={"declarations":{"original_correlation_scale":j["coefficient_scale"],"adc_correlation_scale":j["adc_coefficient_scale"],
       "r":float(j["coefficient"]),"nested_test":f"IADL>= {Icut} implies total ADL>= {full_cut} when BADL>= {Bmin}"},
     "original_tp_candidates":dementia_pos,"original_tn_candidates":mci_neg,
     "adc_tp_candidates_if_applying_original_n":adc_dementia_pos,"adc_tn_candidates_if_applying_original_n":adc_mci_neg,
     "original_sensitivity_pct":rndv(D(100*dementia_pos[0],j["dementia_n"])),
     "original_specificity_pct":rndv(D(100*mci_neg[0],j["mci_n"])),
     "adc_sensitivity_candidate_pct_same_n":rndv(D(100*adc_dementia_pos[0],j["dementia_n"]))}

hk=inp["tong_man_2002"]
ht,hc=hk["table6"]["actual_hostel"],hk["table6"]["actual_care_attention"]
nht,nhc=sum(ht),sum(hc)
hkn=nht+nhc
hkacc=D(ht[0]+hc[1],hkn)
base=D(nht,hkn)
bacc=(D(ht[0],nht)+D(hc[1],nhc))/2
cm0,cm1=ht[1],hc[1]
p_pair=D(min(2*sum(math.comb(cm0+cm1,i) for i in range(min(cm0,cm1)+1)),2**(cm0+cm1)),2**(cm0+cm1))
assert rounds_to(100*hkacc,hk["printed_accuracy_pct"])
assert rounds_to(D(100*ht[0],nht),hk["printed_hostel_pct"])
assert rounds_to(D(100*hc[1],nhc),hk["printed_care_attention_pct"])
hkv={"analyzed_n":hkn,"accuracy_pct":rndv(hkacc*100),"hostel_correct_pct":rndv(D(100*ht[0],nht)),
     "care_attention_correct_pct":rndv(D(100*hc[1],nhc)),"balanced_accuracy_pct":rndv(bacc*100),
     "always_hostel_baseline_pct":rndv(base*100),"correct_count_difference_vs_always_hostel":ht[0]+hc[1]-nht,
     "descriptive_same_sample_mcnemar_exact_p":rndv(p_pair)}

cl=inp["yang_clhls_2023"]
pct={}
for k in ("abstract_groups_pct","results_groups_pct"):
    values=cl[k]
    mid=sum(D(v) for v in values)
    pads=sum(p(v) for v in values)
    pct[k]={"printed_sum_pct":rndv(mid),"rounded_sum_range_pct":[rndv(mid-pads),rndv(mid+pads)],
            "sum_100_possible":mid-pads<=100<=mid+pads}
assert not pct["abstract_groups_pct"]["sum_100_possible"] and pct["results_groups_pct"]["sum_100_possible"]
rows=[]
for model,term,est,se,tval in cl["rows"]:
    ea,sa,ta=D(est),D(se),D(tval)
    assert sa-p(se)>0
    bounds=[a/b for a in (ea-p(est),ea+p(est)) for b in (sa-p(se),sa+p(se))]
    lower,upper=min(bounds),max(bounds)
    yes=lower<=ta+p(tval) and upper>=ta-p(tval)
    rows.append({"model_group":model,"term":term,"ratio_at_printed_values":rndv(ea/sa),
                 "possible_ratio_range":[rndv(lower),rndv(upper)],"printed_t":float(ta),"compatible":yes})
assert len(rows)==18 and sum(not r["compatible"] for r in rows)==6
ic=[]
for a,b,k in cl["info"]:
    predicted=k*(.5*math.log(cl["n"])-1)
    assert abs((a-b)-predicted)<.0100001
    ic.append({"parameter_count_candidate":k,"printed_aic_minus_bic":rndv(a-b),
               "predicted_gap_loglikelihood_convention":rndv(predicted)})
hr_ratio=cl["model4_high_hr"]/cl["model4_increasing_hr"]
assert rounds_to(D(str(hr_ratio)),f"{cl['refitted_high_vs_increasing_hr']:.2f}")
clh={"class_pct":pct,"printed_estimate_se_t":rows,"t_disjoint_count":sum(not r["compatible"] for r in rows),
     "information_criterion_positive_control":ic,"model4_high_over_increasing_hr":rndv(hr_ratio),
     "raw_score_range":cl["methods_raw_total_range"],"trajectory_printed_range":cl["results_increasing_trajectory_range"],
     "title_years":cl["study_window_title"],"strengths_years":cl["discussion_strengths_window"]}
out={"li_tianjin_2017":tib,"jian_2014_and_adc":jan,"tong_man_2002":hkv,"yang_clhls_2023":clh}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
