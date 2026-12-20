#!/usr/bin/env python3
"""Recompute published clinical aggregate comparisons; no network dependencies."""
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path
import json

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
z,d,h,l=(x[k] for k in ["zhang_2025_luzhou","deng_2024","hu_2026","li_2023_positive_control"])

def ans(x,n=12):
    return round(float(x),n)
def percent(x,n):
    return ans(F(100*x,n))
def hits(n,p100):
    # A displayed two-decimal percentage is p100/100 percent.
    return [i for i in range(n+1) if (2*p100-1)*n <= 20000*i < (2*p100+1)*n]
def diag(t):
    tp,fp,fn,tn=t
    return [F(tp,tp+fn),F(tn,fp+tn),F(tp,tp+fp),F(tn,tn+fn),F(tp+tn,sum(t))]
def paired(n,left,right):
    for a in range(max(0,left+right-n),min(left,right)+1):
        yield (a,left-a,right-a,n-left-right+a)
def exact(b,c):
    n=b+c
    return min(F(1),F(2*sum(comb(n,k) for k in range(min(b,c)+1)),2**n))
def stats(t):
    a,b,c,d=t
    n=sum(t)
    r,s,u,v=a+b,c+d,a+c,b+d
    pe=F(r*u+s*v,n*n)
    po=F(a+d,n)
    return (po-pe)/(1-pe),F(n*(a*d-b*c)**2,r*s*u*v)
def pair_range(n,left,right):
    grids=list(paired(n,left,right))
    ps=[exact(b,c) for _,b,c,_ in grids]
    ks,cs=zip(*(stats(t) for t in grids))
    ds=[b+c for _,b,c,_ in grids]
    return {"positive_or_correct_margins":[left,right],"n":n,
            "discordant_count_range":[min(ds),max(ds)],
            "exact_mcnemar_p_range":[float(min(ps)),float(max(ps))],
            "ordinary_kappa_range":[ans(min(ks)),ans(max(ks))],
            "ordinary_pearson_chi_square_range":[ans(min(cs)),ans(max(cs))]}

def close(v,shown,places):
    # Half-up interval on rounded publishable nonnegative statistics.
    f=10**places
    q=int(round(shown*f))
    return F(2*q-1,2*f)<=v<F(2*q+1,2*f)

def binary_solutions(n,p100,positive_class=None,accuracy=None):
    out=[]
    for p in range(1,n):
        if positive_class is not None and p!=positive_class:
            continue
        for tp in hits(p,p100[0]):
            for tn in hits(n-p,p100[1]):
                if accuracy is None or tp+tn in hits(n,accuracy):
                    out.append([tp,n-p-tn,p-tp,tn])
    return out

n=z["reference_positive_lesions"]
z_bone=[z["bone_scan_tp"]]*2
z_ppvs=[percent(tp,tp+fp) for tp,fp in zip(z_bone,[z["bone_scan_fp_bilingual_abstract"],z["bone_scan_fp_results"]])]
z_se=[percent(t,n) for t in [z["pet_tp"],z["bone_scan_tp"]]]
z_pal=z["pet_tp"]

t=d["table_2"];g=d["table_5_lung"]
def reference_table(t):
    a,b=t["a"],t["b"]
    n=sum(a)
    assert n==sum(b)
    pos=[a[0]+a[2],b[0]+b[2]]
    neg=[a[1]+a[3],b[1]+b[3]]
    assert pos[0]==pos[1] and neg[0]==neg[1]
    assert pos[0]+neg[0]==n
    ratios=[diag(v) for v in [a,b]]
    p_or_correct={"disease_positive":[a[0],b[0]],"diagnostic_positive":[a[0]+a[1],b[0]+b[1]],"correct":[a[0]+a[3],b[0]+b[3]]}
    perf=[[int(100*f+F(1,2)) for f in vec] + [ans((vec[0]+vec[1])/2,3)] for vec in ratios]
    return n,pos[0],neg[0],p_or_correct,perf
N,P,Q,t_margin,t_perf=reference_table(t)
G,GP,GQ,g_margin,g_perf=reference_table(g)
assert t_perf==z["cites_deng_2024_metrics_excluding_detection_rate"]
lung_candidates=[]
for v in paired(G,*g_margin["diagnostic_positive"]):
    k,c=stats(v)
    if close(k,g["kappa_text"],3) and close(c,g["chi_square_text"],3):
        dd=v[1]+v[2]
        diff=g_margin["correct"][1]-g_margin["correct"][0]
        assert (dd-diff)%2==0
        both_corr_condition=[(dd-diff)//2,(dd+diff)//2]
        lung_candidates.append({"compatible_cross_tab":[list(v[:2]),list(v[2:])],
                                "kappa":ans(k),"pearson_chi_square":ans(c),"exact_p_raw_calls":float(exact(v[1],v[2])),
                                "accuracy_discordant_pair_counts_condition":both_corr_condition,
                                "exact_p_for_accuracy_if_same_linkage":float(exact(*both_corr_condition))})
assert len(lung_candidates)==1
# One numerically compatible, hypothetical table preserving only the second listed
# diagnostic-positive margin. The actual pairing used to produce published statistics is unknown.
hyp=(258,4,4,15)
k_alt,c_alt=stats(hyp)
assert sum(hyp)==N and hyp[0]+hyp[2]==t_margin["diagnostic_positive"][1]
assert close(k_alt,t["kappa_text"],3) and close(c_alt,t["chi_square_text"],2)
# Conditional binary-score AUC DeLong. The DeLong placements for two-level scores
# differ by half the correctness indicator within each reference class.
def sample_variance_of_diff(n,a,b,both):
    return F(a+b-2*both,n-1)-F((b-a)**2,n*(n-1))
dd_auc=(F(t["b"][0]-t["a"][0],P)+F(t["b"][3]-t["a"][3],Q))/2
p_comp=[]
for i,_,_,_ in paired(P,t["a"][0],t["b"][0]):
    for j,_,_,_ in paired(Q,t["a"][3],t["b"][3]):
        v=(sample_variance_of_diff(P,t["a"][0],t["b"][0],i)/P+
           sample_variance_of_diff(Q,t["a"][3],t["b"][3],j)/Q)/4
        p=erfc(abs(float(dd_auc))/sqrt(2*float(v)))
        if 0.6195<=p<0.6205:
            p_comp.append(ans(p))
assert len(p_comp)==1
hp,hn=h["n_patients"],1
e=binary_solutions(hp,h["ect_printed_p100"][:2],accuracy=h["ect_printed_p100"][2])
assert e==[[60,5,11,54]]
etc=e[0]
qse,qsp=h["combination_printed_se_sp_p100"]
pse=[n for n in range(1,hp+1) if hits(n,qse)]
psp_min=None
for den in range(1,1000):
    candidates=hits(den,qsp)
    if candidates:
        psp_min=[candidates[0],den]
        break
assert psp_min==[151,162]
assert binary_solutions(hp,[qse,qsp])==[]
out={
 "zhang_2025":{
   "n_people":z["patients"],"n_reference_positive_lesions":n,
   "sensitivity_pcts_pet_bone_scan":z_se,"unrounded_sensitivity_gain_percentage_points":percent(z["pet_tp"]-z["bone_scan_tp"],n),
   "ppv_bone_scan_bilingual_abstract_fp21_and_result_section_fp22_pcts":z_ppvs,
   "ppv_pet_pct":percent(z_pal,z_pal+z["pet_fp"]),
   "integer_fp_yielding_printed_ppv_at_tp152":[f for f in range(n+1) if F(8785,10000)<=F(z["bone_scan_tp"],z["bone_scan_tp"]+f)<F(8795,10000)],
   "conditional_same_lesion_comparison":pair_range(n,z["pet_tp"],z["bone_scan_tp"])
 },
 "deng_2024":{
   "table_2_metrics_se_sp_ppv_npv_acc_whole_percent_auc_3dp":t_perf,
   "table_2_balanced_accuracy_values_if_score_binary":[ans((diag(v)[0]+diag(v)[1])/2) for v in [t["a"],t["b"]]],
   "table_2_matches_12_fields_requoted_by_zhang":sum(a==b for source,quote in zip(t_perf,z["cites_deng_2024_metrics_excluding_detection_rate"]) for a,b in zip(source,quote)),
   "table_2_test_calls":pair_range(N,*t_margin["diagnostic_positive"]),
   "table_2_test_correctness":pair_range(N,*t_margin["correct"]),
   "table_2_reference_positive_sensitivity":pair_range(P,*t_margin["disease_positive"]),
   "table_2_conditional_hypothesis_compatible_with_printed_chi_square_kappa_p":{
       "hypothetical_aggregate":hyp,"positive_margins":[hyp[0]+hyp[1],hyp[0]+hyp[2]],
       "kappa":ans(k_alt),"chi_square":ans(c_alt),"p":float(exact(hyp[1],hyp[2]))
   },
   "table_2_binary_score_delong_p_values_compatible_with_display_0_620":p_comp,
   "table_5_lung_test_calls":pair_range(G,*g_margin["diagnostic_positive"]),
   "table_5_lung_from_joint_fingerprint":lung_candidates
 },
 "hu_2026":{
   "unique_ect_table_tp_fp_fn_tn":e[0],"ect_ordinary_kappa":ans(stats((etc[0],etc[1],etc[2],etc[3]))[0]),
   "ect_binary_auc":ans((diag(etc)[0]+diag(etc)[1])/2),
   "combination_95_83_percent_as_positive_denominators_up_to_130":pse,
   "combination_minimum_exact_negative_fraction_with_result_rounding_to_93_21_percent":psp_min,
   "combination_compatible_unweighted_integer_tables_at_n_130":binary_solutions(hp,[qse,qsp])
 },
 "li_2023_control":{
   "n_patients":l["n_patients"],"n_lesions":l["n_lesions"],
   "compatible_unweighted_tables":{name:binary_solutions(l["n_lesions"],rate[:2],l["pos"],rate[2]) for name,rate in zip(l["labels"],l["printed_p100"])}
 }
}
assert out["zhang_2025"]["integer_fp_yielding_printed_ppv_at_tp152"]==[21]
print(json.dumps(out, sort_keys=True, ensure_ascii=False, indent=2))
