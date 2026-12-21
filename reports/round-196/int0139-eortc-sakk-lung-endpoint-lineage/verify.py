import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d=json.loads((Path(__file__).resolve().parent/"source-values.json").read_text(encoding="utf-8"))
D=Decimal
def nearest(v, places):
    return str(D(v).quantize(D(10)**(-places), rounding=ROUND_HALF_UP))
def window(v):
    c=D(v)
    a=D(10)**c.as_tuple().exponent/2
    return c-a,c+a
def fit(x,y):
    a,b=window(x);c,d=window(y)
    return max(a,c)<min(b,d)
def compatible(x,y):
    return [fit(a,b) for a,b in zip(x,y)]
def delta(a,b):
    return [str(D(x)-D(y)) for x,y in zip(a,b)]

i=d["int0139"]; p=i["albain"]; zh=i["zh_2019_lung_review"]; w=i["albain_author_manuscript_table1"]
assert sum(p["eligible_arms"])==zh["n_described"]
assert p["randomized"]==i["zh_guides"]["sample_quoted_csco"]
assert i["zh_guides"]["reported_randomization_before_shared_phase"] != p["randomization_before_shared_phase"]
assert (p["os_median"],p["os_curve_p"])==(i["zh_guides"]["common_os_median"],i["zh_guides"]["common_os_p"])
cp=compatible(zh["five_year_print"],p["five_year_pfs"])
co=compatible(zh["five_year_print"],p["five_year_os"])
assert cp==[True,True] and co==[False,False]
assert p["os_curve_p"] != p["five_year_os_associated_p"]
assert D(p["os_ci"][0])<1<D(p["os_ci"][1])
assert list(map(sum,zip(*w["counts"])))==w["denominators"]
row_sum=[a+b for a,b,c in w["counts"]]
row_difference=[tot-c for tot,(a,b,c) in zip(row_sum,w["counts"])]
rate_rebuild=[[nearest(D(100)*v/n,1) for v,n in zip(row,w["denominators"])] for row in w["counts"]]
assert row_difference==[1,-1,0,0] and rate_rebuild==w["rates"]

e=d["eortc08941"]; n=sum(e["j_nci_2007_randomized_arms"])
assert n==sum(e["zh_2019_lung_review_randomized_arms"])==332
assert e["zh_2018_csco_randomized"]==e["zh_2019_cma_randomized"]==322
assert sum(e["asco_2005_early_randomized_arms"])==333
s=d["sakk1600"]; sp=s["trial_2015"]
assert sum(sp["allocated"])==sp["enrolled"]==232
assert s["cn_2018_csco_endpoint"]==s["cn_2019_cma_endpoint"]=="DFS"
assert sp["primary_endpoint"]=="EFS" and sp["pair"]==s["cn_pair"] and sp["p"]==s["cn_p"]

x=d["espatue"]; c,f=x["cn_2019"],x["trial_2015"]
r=sum(f["allocated"])
assert c["n_randomized"]==r==161 and c["n_start"]==f["n_start"]==246
rr=nearest(D(100)*r/f["n_start"],1)
assert rr==c["percent_randomized"] and c["os_5yr"]==f["os_5yr"] and c["pfs_5yr"]==f["pfs_5yr"]

o={
 "int0139":{
  "randomized":p["randomized"],"eligible":sum(p["eligible_arms"]),"randomized_minus_eligible":p["randomized"]-sum(p["eligible_arms"]),
  "five_year_cn_vs_pfs_rounds":cp,"five_year_cn_vs_os_rounds":co,
  "five_year_cn_minus_os_pp":delta(zh["five_year_print"],p["five_year_os"]),
  "weight_loss_sum_of_arm_counts_by_row":row_sum,"weight_loss_arm_sum_minus_total":row_difference,
  "weight_loss_percentages_recovered":sum(a==b for s,t in zip(rate_rebuild,w["rates"]) for a,b in zip(s,t)),
  "whole_os_curve_p":p["os_curve_p"],"five_year_os_associated_p":p["five_year_os_associated_p"]
 },
 "eortc08941":{"final_randomized":n,"cn_guide_vs_final_gap":n-e["zh_2019_cma_randomized"],"asco_early_randomized":sum(e["asco_2005_early_randomized_arms"])},
 "sakk1600":{"total":sum(sp["allocated"]),"chinese_and_primary_labels":[s["cn_2019_cma_endpoint"],sp["primary_endpoint"]]},
 "espatue":{"randomized_percent":rr,"cn_two_endpoints_rate_match":True}
}
print(json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2))
