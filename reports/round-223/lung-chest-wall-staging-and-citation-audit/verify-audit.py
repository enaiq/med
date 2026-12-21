#!/usr/bin/env python3
"""Reproduce R223 group-level staging bounds and publication comparisons."""
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
T,U,S,W=(D[x] for x in ("tang_2015","uota_2025","suzuki_1993","wang_yuan_2025"))


def r(x):
    return round(float(x),10)


def overlap(n,a,b):
    return range(max(0,a+b-n),min(a,b)+1)


def exact(a,b):
    d=a+b
    return min(F(1),F(2*sum(math.comb(d,i) for i in range(min(a,b)+1)),2**d))


def asymptotic(a,b,correction=False):
    d=a+b
    q=(max(0,abs(a-b)-1) if correction else abs(a-b))**2
    return math.erfc(math.sqrt(q/(2*d))) if d else 1.


def summary(b,c):
    return {"CT_only":b,"MRI_only":c,"d":b+c,"exact":r(exact(b,c)),
            "asymptotic":r(asymptotic(b,c)),"continuity_corrected":r(asymptotic(b,c,True))}


def p_display_match(x,p):
    return abs(x-float(p))<0.0005000000001


CT,MR=T["table2_mdct_by_pathologic_stage"],T["table2_mri_by_pathologic_stage"]
n=[sum(row) for row in CT]
assert n==[sum(row) for row in MR] and sum(n)==T["n"]
a,b=([m[i][i] for i in range(len(n))] for m in (CT,MR))
assert (sum(a),sum(b))==(38,37)
pair_sets=[[(x-i,y-i) for i in overlap(o,x,y)] for o,x,y in zip(n,a,b)]
tot_pairs=sorted(set((sum(x for x,_ in objs),sum(y for _,y in objs)) for objs in itertools.product(*pair_sets)))
assert [x+y for x,y in tot_pairs]==[9,11,13,15]
assert all(exact(x,y)==1 for x,y in tot_pairs)
p_matches_unstratified=[
  summary(sum(a)-i,sum(b)-i) for i in overlap(T["n"],sum(a),sum(b))
  if p_display_match(asymptotic(sum(a)-i,sum(b)-i),T["table3_p_values"]["total"])
]
assert [x["d"] for x in p_matches_unstratified]==[3]
stage2=[summary(x,y) for x,y in pair_sets[1]]
stage3=[summary(x,y) for x,y in pair_sets[2]]
assert all(not p_display_match(rec[k],T["table3_p_values"]["T2"]) for rec in stage2 for k in ("exact","asymptotic","continuity_corrected"))
assert [rec["d"] for rec in stage3 if p_display_match(rec["asymptotic"],T["table3_p_values"]["T3"])]==[2]
assert T["body_t3_MRI_MDCT_percent"]==[100*b[2]//n[2],100*a[2]//n[2]]

na,nb,pa,pb=(U[k] for k in ("reference_positive","reference_negative","rib_destruction_positive_in_invasive","rib_destruction_positive_in_noninvasive"))
assert (na,nb,pa,pb)==(26,51,5,0)
C2=(pa,na-pa,pb,nb-pb)
m=pa+pb
q=math.comb(na,pa)*math.comb(nb,m-pa)
fisher=F(sum(math.comb(na,i)*math.comb(nb,m-i)
  for i in range(max(0,m-nb),min(na,m)+1) if math.comb(na,i)*math.comb(nb,m-i)<=q), math.comb(na+nb,m))
A,B,C,D2=C2
pearson=(A+B+C+D2)*(A*D2-B*C)**2/((A+B)*(C+D2)*(A+C)*(B+D2))
pearsonp=math.erfc(math.sqrt(pearson/2))
cells=tuple(U[k] for k in ("vascular_marker_positive_in_invasive","vascular_marker_negative_in_invasive","vascular_marker_positive_in_noninvasive","vascular_marker_negative_in_noninvasive"))
A,B,C,D2=cells
assert sum(cells)==U["n_restricted"]
odds=F(A*D2,B*C)
logstd=math.sqrt(sum(F(1,x) for x in cells))
lo,hi=[float(odds)*math.exp(q*1.959963984540054*logstd) for q in (-1,1)]
assert odds==49 and [f"{v:.2f}" for v in (lo,hi)]==U["or_table3_univariate"][1:]
assert U["or_abstract_multivariate"][0]==U["or_table3_multivariate"][0]
assert U["or_abstract_multivariate"][1:]==U["or_table3_univariate"][1:]
assert U["or_abstract_multivariate"][1:]!=U["or_table3_multivariate"][1:]


def is_pct(v, n, pct):
    return abs(F(100*v,n)-pct)<=F(1,2)


p0,n0=S["reference_positive"],S["reference_negative"]
assert p0+n0==S["n"] and [S["n"],p0]==W["table2_enrollment_and_invasion"]
check={}
for m0, vals in S["author_abstract_percent"].items():
    rows=[(tp,p0-tp,tn,n0-tn) for tp in range(1+p0) for tn in range(1+n0)
         if is_pct(tp,p0,vals["se"]) and is_pct(tn,n0,vals["sp"]) and is_pct(tp+tn,p0+n0,vals["acc"])]
    assert len(rows)==1
    check[m0]=rows[0]
    assert W["table2_se_sp_reports"][m0]==[vals["se"], vals["sp"]]
assert check=={"US":(19,0,99,2),"CT":(13,6,67,34)}
claim=W["table2_se_sp_reports"]["CT+US"]
assert claim==[S["author_abstract_percent"][m0]["acc"] for m0 in ("US","CT")]
assert not any(is_pct(k,p0,claim[0]) for k in range(p0+1))
inter_tn=list(overlap(n0,check["CT"][2],check["US"][2]))
and_tn=[check["CT"][2]+check["US"][2]-k for k in inter_tn]
assert inter_tn==[65,66,67] and sorted(and_tn)==[99,100,101]

out={
 "tang_staging":{
   "pathologic_stratum_sizes":n,
   "correct_ct":a,"correct_mri":b,"table3_p_values":T["table3_p_values"],
   "p_within_T2":stage2,"p_within_T3":stage3,
   "all_total_pair_p":list(summary(x,y) for x,y in tot_pairs),
   "unstratified_only_witness_for_reported_p":p_matches_unstratified,
   "ct_t3_percent_from_table2":100*a[2]//n[2],
   "abstract_t3_CT_percent":T["abstract_t3_MRI_MDCT_percent"][1],
 },
 "uota_rib_marker":{
   "full_table_tp_fn_fp_tn":C2,
   "table_p":U["rib_destruction_p_table1"],
   "abstract_p":U["rib_destruction_p_abstract"],
   "probability_order_fisher_two_sided":r(fisher),
   "pearson_chisq":r(pearson),"pearson_p":r(pearsonp),
 },
 "uota_vascular_marker":{
   "reduced_concordance_study_tp_fn_fp_tn":cells,
   "calculated_crude_or":r(odds),
   "calculated_crude_wald_ci":[r(lo),r(hi)],
   "abstract_multivariate_display":U["or_abstract_multivariate"],
   "table_univariate_display":U["or_table3_univariate"],
   "table_multivariate_display":U["or_table3_multivariate"],
 },
 "suzuki_and_wang_yuan":{
   "order":["TP","FN","TN","FP"],
   "original_abst_integer_resolutions":check,
   "single_modalities_accuracy_exact_pct":{name:r(F(100*(row[0]+row[2]),S["n"])) for name,row in check.items()},
   "review_column_pair":["sensitivity","specificity"],
   "review_CT_plus_US_literal":claim,
   "positive_n_fits_for_98pct_sensitivity":[],
   "ordinary_OR_tp_tn_sets":[19,inter_tn],
   "ordinary_AND_tp_tn_sets":[13,sorted(and_tn)],
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
