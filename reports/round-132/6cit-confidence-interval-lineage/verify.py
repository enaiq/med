"""R132; reproducible offline checks from printed aggregates. Python standard library."""
import json
from pathlib import Path
from fractions import Fraction as F
from statistics import NormalDist
from math import log, sqrt, exp, comb

p=Path(__file__).resolve().parent
d=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
z=NormalDist().inv_cdf(.975)

def window(s):
    digits=len(s.partition(".")[2])
    e=F(1,2*10**digits)
    return F(s)-e,F(s)+e

def compatible(x,s):
    lo,hi=window(s)
    return lo<=x<=hi

def rounded(x):
    return [round(float(v),12) for v in x]

def infer(n,s):
    return [i for i in range(n+1) if compatible(F(i,n),s)]

def ci_logwidth(ci):
    (a,b),(c,e)=[window(s) for s in ci]
    return log(c/b)/(2*z),log(e/a)/(2*z)

def logwald(v,s):
    return v*exp(-z*s),v*exp(z*s)

def core(tp,fn,tn,fp):
    return (F(tp,tp+fn),F(tn,tn+fp),F(tp+tn,tp+fn+tn+fp),
            F(tp,tp+fp),F(tn,tn+fn))

u=d["britain"]
alln=sum(u["all_groups"])
botn=sum(u["both_groups"])
assert alln==u["all_n"]==u["referred"]-u["prior_6cit"] and botn==u["both_n"]
clinical={}
for row in u["rows"]:
    a,b=row["positive"],row["negative"]
    poss=[(t,a-t,n,b-n) for t in infer(a,row["se"]) for n in infer(b,row["sp"])]
    if len(poss)>1:
        poss=[k for k in poss if compatible(F(k[0],a)+F(k[2],b)-1,row["youden"])]
    assert len(poss)==1
    t,f,n,g=poss[0]
    se,sp,acc,ppv,npv=core(t,f,n,g)
    point=(se/(1-sp),(1-se)/sp,F(t*n,f*g))
    stds=[sqrt(1/t-1/a+1/g-1/b),sqrt(1/f-1/a+1/n-1/b),sqrt(1/t+1/f+1/n+1/g)]
    intervals=[logwald(float(x),s) for x,s in zip(point,stds)]
    reused=[logwald(float(x),stds[0]) for x in point]
    boxes=[ci_logwidth(i) for i in row["ci"]]
    common=[max(v[0] for v in boxes),min(v[1] for v in boxes)]
    eligible=[[(q[0]<=s<=q[1]) for q in boxes] for s in stds]
    ep_matches=[sum(compatible(F(str(ee)),ss) for ee,ss in zip(v,w)) for v,w in zip(reused,row["ci"])]
    clinical[row["id"]]={
        "tp_fn_tn_fp":poss[0],"se_sp_acc_ppv_npv":rounded((se,sp,acc,ppv,npv)),
        "youden":float(se+sp-1),"lr_positive_negative_dor":rounded(point),
        "ordinary_log_se":rounded(stds),"ordinary_log_wald_95_ci":[rounded(v) for v in intervals],
        "using_positive_lr_log_se_95_ci":[rounded(v) for v in reused],
        "using_positive_lr_log_se_matching_endpoints_by_metric":ep_matches,
        "published_rounding_compatible_log_se":[rounded(v) for v in boxes],
        "ordinary_se_compatibility_by_metric":[eligible[i][i] for i in range(3)],
        "published_all_three_have_common_width":common[0]<=common[1],
        "published_lr_positive_and_dor_have_common_width":max(boxes[0][0],boxes[2][0])<=min(boxes[0][1],boxes[2][1]),
        "published_common_width_bounds":rounded(common)
    }
assert sum(sum(v["using_positive_lr_log_se_matching_endpoints_by_metric"][1:]) for k,v in clinical.items() if k.startswith("6cit"))==12
assert all(v["published_lr_positive_and_dor_have_common_width"] for v in clinical.values())
assert sum(v["published_all_three_have_common_width"] for v in clinical.values())==5
assert not any(any(v["ordinary_se_compatibility_by_metric"][1:]) for v in clinical.values())

t,f,n,g=clinical["6cit-dementia-v-mci"]["tp_fn_tn_fp"]
a,b=t+f,n+g
row=u["rows"][1]
auc_lo,auc_hi=window(row["auc"][0])
limit=(window(row["auc"][2])[1]-window(row["auc"][1])[0])/2
case_A=F(f,t*(a-1))
noncase_B=F(n,g*(b-1))
offset=F(t,a)
slope=F(f*b,a*n)
# If x is the mean placement of the FN cases, the mean placement of the TN
# controls is offset+slope*x. Groupwise Jensen gives the quadratic bound.
# Minimize over all real x, relaxing the constraint 0<=x<=n/b.
def auc_lb(mu):
    return case_A*noncase_B/(case_A+noncase_B*slope*slope) * ((1-slope)*mu-offset)**2
assert offset>(1-slope)*auc_hi
se_min=sqrt(auc_lb(auc_hi))
auc_half=z*se_min
assert auc_half>limit
auc_bound={"sample":[a,b],"auc_rounding_box":rounded((auc_lo,auc_hi)),
           "halfwidth_max_from_reported_ci_rounding":float(limit),
           "delong_se_min_relaxed":se_min,"delong_95_halfwidth_min_relaxed":auc_half,
           "case_and_control_jensen_coefficients":[str(case_A),str(noncase_B)],
           "control_group_mean_offset_slope":[str(offset),str(slope)]}
mci_total=u["all_groups"][1]
mci_upper_positive=clinical["6cit-dementia-v-mci"]["tp_fn_tn_fp"][3]
mci_middle_positive=clinical["6cit-mci-v-no-impairment"]["tp_fn_tn_fp"][0]
thresholds={"mci_reference_count":mci_total,"if_10_and_above_versus_5_through_9_disjoint_counts":
          [mci_upper_positive,mci_middle_positive],"minimum_excess":mci_upper_positive+mci_middle_positive-mci_total,
          "positive_set_containment_check_if_dementia_rule_GT4_excess":mci_middle_positive-mci_upper_positive}
assert thresholds["minimum_excess"]==3

def exact_mcnemar_min(n,a,b):
    possibilities=[]
    for joint in range(max(0,a+b-n),min(a,b)+1):
        p,q=a-joint,b-joint
        s=p+q
        p_two=min(F(1),F(2*sum(comb(s,k) for k in range(min(p,q)+1)),2**s))
        possibilities.append(p_two)
    return float(min(possibilities)),float(max(possibilities))

paired={}
for i,(name,np,nn,ase,asp,bse,bsp) in enumerate(u["paired"]):
    at,bt=infer(np,ase),infer(np,bse)
    an,bn=infer(nn,asp),infer(nn,bsp)
    assert len(at)==len(bt)==1
    net=sorted({F(1000,np+nn)*(at[0]-bt[0]+F(u["paired_relative_fp_cost"])*(c-e)) for c in an for e in bn})
    ft=clinical[u["rows"][i]["id"]]["tp_fn_tn_fp"][0]
    paired[name]={"positive_negative_N":[np,nn],"sensitivity_6cit_mmse_exact":rounded([F(at[0],np),F(bt[0],np)]),
                  "printed_mixed_denominator_difference":float(F(u["rows"][i]["se"])-F(bse)),
                  "printed_same_denominator_difference":float(F(ase)-F(bse)),
                  "sensitivity_6cit_nonpaired_subgroup":float(F(ft-at[0],u["rows"][i]["positive"]-np)),
                  "exact_paired_mcnemar_p_bounds_all_overlaps":exact_mcnemar_min(np,at[0],bt[0]),
                  "net_detected_per_1000_shared_set_cost_0_1":rounded(net)}
g=d["germany"]
assert g["non_dementia"]+g["dementia"]==g["recruited_after_exclusions"]
assert sum(a for a,b in g["severity"].values())==g["n_completed_dementia"]
assert sum(b for a,b in g["severity"].values())==g["dementia"]
ghost={"subset_sizes":[g["n_completed_dementia"],g["n_completed_controls"]],
       "completion_rates":[float(F(g["n_completed_dementia"],g["dementia"])),float(F(g["n_completed_controls"],g["non_dementia"]))],
       "completed_metrics":{},"severity_completion":{k:float(F(a,b)) for k,(a,b) in g["severity"].items()}}
for label,tp,fp,values in g["threshold_rows"]:
    fn=g["n_completed_dementia"]-tp
    tn=g["n_completed_controls"]-fp
    metrics=core(tp,fn,tn,fp)
    assert all(compatible(i,w) for i,w in zip(metrics,values))
    ghost["completed_metrics"][label]={"se_sp_acc_ppv_npv":rounded(metrics),"tp_fn_tn_fp":[tp,fn,tn,fp]}
q=d["brooke"]
mild=[
    n for n in range(q["cohort"][1]+1) if compatible(F(100*n,q["cohort"][1]),q["milder_sensitivity_percent"])]
all_cases=sum(q["cohort"][1:])
full=[n for n in range(all_cases+1) if compatible(F(100*n,all_cases),q["all_cases_sensitivity_percent"])]
assert len(mild)==len(full)==1
neg=q["milder_comparison_control"]
brooke={"milder_true_positives":mild[0],"all_dementia_true_positives":full[0],
        "milder_npv_percent":float(F(100*neg,neg+q["cohort"][1]-mild[0]))}
assert compatible(F(100*neg,neg+q["cohort"][1]-mild[0]),q["milder_npv_percent"])

q=d["fei"]; N=q["low_education_n"]
counts=[]
double=0
def two_places_half_up(x):
    return F(int(x*100+F(1,2)),100)
for pos in range(1,N):
    for tp in infer(pos,q["sensitivity"]):
        for tn in infer(N-pos,q["specificity"]):
            sp=F(tn,N-pos); npv=F(tn,tn+pos-tp)
            value=sp*npv
            counts.append(value)
            r_value=two_places_half_up(sp)*two_places_half_up(npv)
            double+=compatible(r_value,q["cui_negative"])
assert counts and not any(compatible(x,q["cui_negative"]) for x in counts) and double==2
fei={"same_n_compatible_se_sp_count":len(counts),
     "same_n_compatible_se_sp_raw_cui_count":sum(compatible(x,q["cui_negative"]) for x in counts),
     "closest_ordinary_raw_CUI":float(min(counts,key=lambda a: abs(a-F(q["cui_negative"])))),
     "rounded_components_exhibit_CUI":float(F(".79")*F(".91")),
     "same_n_compatible_when_rounding_components_first_count":double}

result={"uk_metric_intervals":clinical,"uk_ci_width_summary":{"dor_lrplus_shared_logwidth_comparisons":6,
     "all_three_shared_logwidth_comparisons":5,"uk_6cit_lrminus_dor_exact_endpoint_reproduction":12},
        "uk_delong_auc_lower_bound":auc_bound,"uk_threshold_consistency":thresholds,
        "uk_paired_sensitivity_positive_control":paired,"germany_positive_control":ghost,
        "brooke_severity_positive_control":brooke,"fei_rounding_check":fei}
print(json.dumps(result,sort_keys=True,ensure_ascii=False,indent=2))
