#!/usr/bin/env python3
"""Offline clinical aggregate reproducibility checks; integer fractions only."""
from fractions import Fraction as F
from pathlib import Path
import json

x=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
y=x["yuan_2022"]
f=x["yuan_2023"]
q=x["qiao_2024_public_abstract"]

def dec(v,digits=10):
    return round(float(v),digits)
def round_units(v,decimals):
    return int(v*10**decimals+F(1,2))
def pct(v,n):
    return F(100*v,n)
def ratios(a):
    tn,fn,tp,fp=a
    return [pct(tp,tp+fn),pct(tn,tn+fp),pct(tp,tp+fp),pct(tn,tn+fn),pct(tn+tp,sum(a))]
def rounded_match(calc,out,decimals):
    return round_units(calc,decimals)==round_units(F(str(out)),decimals)
def pe_kappa(t):
    rows=list(map(sum,t))
    cols=list(map(sum,zip(*t)))
    n=sum(rows)
    agree=sum(t[i][i] for i in range(len(t)))
    pe=F(sum(a*b for a,b in zip(rows,cols)),n*n)
    return (F(agree,n)-pe)/(1-pe)

g={}
all_direct=0
all_double=0
diff=[]
methods=y["numeric_table_row_order"]
names=y["columns"][4:]
for name,rows in y["rows"].items():
    for j,a in enumerate(rows):
        mt=ratios(a[:4])
        for cname,k,v in zip(names,mt,a[4:]):
            direct=rounded_match(k,v,1)
            double=rounded_match(F(round_units(k,2),100),v,1)
            all_direct+=direct
            all_double+=double
            if not direct:
                diff.append({"time_endpoint":name,"method":methods[j],"rate":cname,
                             "exact_pct":dec(k),"printed_pct":v,"nearest_1dp_pct":round_units(k,1)/10,
                             "double_rounding_matches":double})
    p=rows[0][:4]
    v=rows[3][:4]
    r=[a-b for a,b in zip(p,v)]
    assert min(r)>=0
    tn,fn,tp,fp=v
    rtn,rfn,rtp,rfp=r
    labs={
      "both_negative":[fn,tn],
      "both_positive":[tp,fp],
      "peking_positive_mtv_negative":[rtp,rfp],
      "peking_negative_mtv_positive":[rfn,rtn]
    }
    conj=[tn+rtn+rfp,fn+rfn+rtp,tp,fp]
    disj=[tn,fn,tp+rfn+rtp,fp+rtn+rfp]
    mtv=[tn+rfp,fn+rtp,tp+rfn,fp+rtn]
    n=sum(p)
    k=sum(v)
    assert n>k
    assert [sum(a) for a in [conj,disj,mtv]]==[n]*3
    assert [a[1]+a[2] for a in [p,conj,disj,mtv]]==[p[1]+p[2]]*4
    g[name]={
       "full_n":n,"same_sign_n":k,"different_sign_n":sum(r),"coverage_pct":dec(pct(k,n)),
       "reference_outcome_by_public_flag_classes_order_event_nonevent":labs,
       "peking_full_n_table_tn_fn_tp_fp":p,"peking_in_same_sign_subset_and_published_combined":v,
       "different_sign_peking_table_tn_fn_tp_fp":r,
       "all_n_conjunction_table_tn_fn_tp_fp":conj,"all_n_disjunction_table_tn_fn_tp_fp":disj,
       "all_n_mtv_alone_table_tn_fn_tp_fp":mtv,
       "same_sign_event_rate_pct":dec(pct(fn+tp,k)),
       "different_sign_event_rate_pct":dec(pct(rfn+rtp,n-k)),
       "selected_but_unclassified_assigned_worst_or_best_full_n_accuracy_pct":[dec(pct(tn+tp,n)),dec(pct(tn+tp+n-k,n))],
       "accuracy_single_same_sign_and_or_pct":[dec(ratios(t)[4]) for t in [p,v,conj,disj]],
       "sensitivity_peking_deauville_combined_selected_pct":[dec(ratios(t)[0]) for t in [p,rows[1][:4],v]]
    }

assert all_direct==76 and all_double==80
assert len(diff)==4
assert [g[k]["different_sign_n"] for k in ["PET2_PFS","PET2_OS","PET4_PFS","PET4_OS"]]==[79,79,74,74]
assert [g[k]["all_n_conjunction_table_tn_fn_tp_fp"] for k in ["PET2_PFS","PET4_PFS"]]==[[168,60,18,6],[171,50,13,2]]

def max_binary_kappa(n,agree):
    dis=n-agree
    return max(pe_kappa([[a,b],[dis-b,agree-a]]) for a in range(agree+1) for b in range(dis+1))
pure=q["deliberately_synthetic_non_mr_table_order_cr_pr_sd_pd"]
qiao=[]
for i,recode in enumerate(q["versions"]):
    u=[z[:] for z in pure]
    u[1+i][1]+=q["deliberately_synthetic_mr_lugano_grade_pr"]
    assert sum(map(sum,u))==q["n"]
    assert sum(u[i][i] for i in range(4))==recode["agreement"]
    kb=max_binary_kappa(q["n"],recode["agreement"])
    k4=pe_kappa(u)
    assert kb<F(str(recode["reported_kappa"]))-F(1,2000)
    assert rounded_match(k4,recode["reported_kappa"],3)
    qiao.append({"mr_recoding":recode["mr_map"],"maximum_kappa_if_binary_unweighted":dec(kb),
                 "joint_synthetic_4grade_witness":u,"synthetic_kappa_from_same_recoding_base":dec(k4)})
s=y["serial_pet"]
either=s["pet2"]+s["pet4"]-s["both"]

def common_accuracy_difference(a,b,m):
    # Condition: the shared patients have the same reference status across
    # both published timing tables for the corresponding two-year outcome.
    na,nb=sum(a),sum(b)
    pa,pb=a[2]+a[1],b[2]+b[1]
    lo_p=max(0,pa-na+m,pb-nb+m)
    hi_p=min(m,pa,pb)
    mins,maxs=[],[]
    def caps(t,n,ep,c):
        cn=m-c
        return (max(0,t[2]-(ep-c))+max(0,t[0]-(n-ep-cn)),
                min(t[2],c)+min(t[0],cn))
    for c in range(lo_p,hi_p+1):
        a1,a2=caps(a,na,pa,c)
        b1,b2=caps(b,nb,pb,c)
        mins.append(b1-a2)
        maxs.append(b2-a1)
    lo,hi=min(mins),max(maxs)
    return {"same_endpoint_positive_in_common_group_range":[lo_p,hi_p],
      "correct_count_pet4_minus_pet2_in_common_group_range":[lo,hi],
      "accuracy_percentage_point_difference_range":[dec(pct(z,m)) for z in [lo,hi]]}

cmp_211={}
for end in ["PFS","OS"]:
    cmp_211[end]={}
    for role in ["peking_full_n_table_tn_fn_tp_fp","all_n_conjunction_table_tn_fn_tp_fp"]:
        cmp_211[end][role]=common_accuracy_difference(g["PET2_"+end][role],g["PET4_"+end][role],s["both"])
assert cmp_211["PFS"]["all_n_conjunction_table_tn_fn_tp_fp"]["correct_count_pet4_minus_pet2_in_common_group_range"]==[-20,19]
assert cmp_211["OS"]["all_n_conjunction_table_tn_fn_tp_fp"]["correct_count_pet4_minus_pet2_in_common_group_range"]==[-16,23]
mam=x["mamot_2015_published_abstract"]
result={
 "paired_timing_comparison_211_shared_patients_bounds_if_same_reference_status_at_both_timings":cmp_211,
 "rounding_audit":{"rates_direct_nearest_1dp_match":all_direct,"rates_double_rounding_match":all_double,"specific_differences":diff},
 "yuan_2022_serial_audit":{"n_pet2_only":s["pet2"]-s["both"],"n_pet4_only":s["pet4"]-s["both"],"n_both":s["both"],
                         "n_with_neither_of_two_reported_interim_timings_among_baseline":y["n_baseline"]-either,"n_either":either},
 "yuan_2022_flags":{"sel_and_full_sensitivity_audit":g,
     "printed_sex_sum":sum(y["table1_sex_counts"]),
     "sex_percents_from_n_300":[dec(pct(z,y["n_baseline"])) for z in y["table1_sex_counts"]],
     "male_n_yielding_printed_51_7_pct_in_n_300":[z for z in range(y["n_baseline"]+1) if rounded_match(pct(z,y["n_baseline"]),y["table1_sex_percents"][0],1)]},
 "same_registry_as_cited_in_both_papers":y["registry"]==f["registry"],
 "mamot_2015_original_pet2_local_positivity_pct":dec(pct(mam["pet2_local_positive"],mam["evaluable"])),
 "qiao_2024_binary_bound_and_four_grade_positive_control":qiao
}
print(json.dumps(result,sort_keys=True,ensure_ascii=False,indent=2))
