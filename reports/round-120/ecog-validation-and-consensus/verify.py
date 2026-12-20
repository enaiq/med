#!/usr/bin/env python3
"""Reproduce source-table bounds and transfers from published aggregate data only."""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import math
import json

d=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
def band(s):
    x=Decimal(s); h=Decimal(5).scaleb(x.as_tuple().exponent-1)
    return F(x-h),F(x+h)
def intersect(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])
def round12(x):
    return round(float(x),12)
def sd_max(n,L,U,m):
    a,b=map(float,band(m)); mu=min(max((U+L)/2,a),b)
    return math.sqrt(n/(n-1)*(mu-L)*(U-mu))
def integer_sum_hits(n,m,L,U):
    lo,hi=band(m)
    return [s for s in range(max(n*L,math.ceil(n*lo)),min(n*U,math.floor(n*hi))+1)]
def t_p(t,df):
    """Two-sided Student t. Substitute t=sqrt(df)tan(theta); use Simpson."""
    a=math.atan(abs(t)/math.sqrt(df)); k=4096
    h=(math.pi/2-a)/k
    s=math.cos(a)**(df-1)
    for j in range(1,k):
        s+=(4 if j%2 else 2)*math.cos(a+j*h)**(df-1)
    return 2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))*h*s/(3*math.sqrt(math.pi))
def row(r):
    cohort,name,b,se,df,t,p=r
    xb,xe=band(b); sb,sx=band(se); ta,tb=band(t)
    rr=[xb/sb,xb/sx,xe/sb,xe/sx]
    min_t,max_t=min(rr),max(rr)
    low,high=sorted([abs(float(ta)),abs(float(tb))])
    pband=[t_p(high,df),t_p(low,df)]
    bounds=[0,float(p[1:])] if p.startswith("<") else list(map(float,band(p)))
    overlap=intersect(pband,bounds)
    return {"cohort":cohort,"entry":name,"estimate_SE_implied_t_interval":list(map(round12,[min_t,max_t])),
            "printed_t_compatible":intersect([ta,tb],[min_t,max_t]),
            "printed_absolute_t_compatible":intersect([-max_t,-min_t] if max_t<0 else [min_t,max_t],sorted(map(abs,[ta,tb]))),
            "printed_t_implied_two_sided_p_interval":list(map(round12,pband)),
            "printed_P_interval_compatible_with_t":overlap,
            "p_for_t_centre":round12(t_p(float(t),df))}
f=d["farias"]; l=d["liu_cn"];h=d["hanseeuw"];sc=d["consensus"]
m=f["rows_ecog12"]; report_finger=[l["mci_sensitivity"],l["mci_specificity"],l["mci_auc"]]
same_rows=[v[0] for v in m if v[1:4]==report_finger]
auc_delta=F(l["mci_auc"])-F(m[0][3]); sp_delta=F(l["mci_specificity"])-F(m[0][2])
low,high=f["mmse_scale"]
bounds={}
for g,mean,sd,n in f["table1_mmse"]:
    all_small={str(j):integer_sum_hits(j,mean,low,high) for j in range(2,5)}
    bound_n=2 if g=="Normals" else (5 if g=="Dementia" else n)
    if g=="Dementia":assert not any(all_small.values())
    bounds[g]={"sd_bound_at_printed_n":round12(sd_max(n,low,high,mean)),
               "bound_at_conservative_min_n":round12(sd_max(bound_n,low,high,mean)),
               "conservative_min_n":bound_n,
               "raw_sd_print_band":list(map(round12,band(sd))),
               "small_n_integer_mean_numerators":all_small}
groups=[x+y for _,x,y in h["baseline_groups_low_high_amyloid"]]
out={"farias":{
        "roc_disease_spectrum_fingerprint":same_rows,
        "published_MCI_control_row":m[0],"published_mixed_row":m[1],
        "same_sensitivity_true_negative_percentage_point_difference":round12(100*sp_delta),
        "AUC_absolute_difference":round12(auc_delta),
        "reported_N_vs_named_groups":f["groups_results"],
        "all_baseline_N":sum(f["groups_results"].values()),
        "strict_group_N_summed_without_qci":sum(f["groups_results"].values())-f["groups_results"]["qci"],
        "normal_header_minus_strict_N":f["table1_normal_label_n"]-f["groups_results"]["normal"],
        "population_score_bounds":bounds},
     "hanseeuw":{
        "reported_baseline_groups":groups,
        "total_n":sum(groups),"en2024_reported_groups":sc["en2024_table_baseline_groups"],
        "en2024_n_group_arithmetic":sum(sc["en2024_table_baseline_groups"]),
        "cn_to_mci_progressors_low_high":h["cn_to_mci_progressors_amyloid"],
        "cn_to_mci_progressor_n":sum(h["cn_to_mci_progressors_amyloid"]),
        "mci_to_dementia_progressor_n":sum(h["mci_to_dementia_progressors_amyloid"]),
        "time_interval_contains_endpoint_zero":F(h["relative_year_interval"][0])<=0<=F(h["relative_year_interval"][1]),
        "table6":list(map(row,h["table6"]))}}
print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))
