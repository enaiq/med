#!/usr/bin/env python3
"""Offline checks of published clinical aggregates; no participant data."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, exp, sqrt
from pathlib import Path
import json
p=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
c,q,a,meta=(p[k] for k in ("cheng_2026","qian_2020","arnold_2018_formal_abstract","kassirian_2023_formal_abstract"))

def r(x,n=10):
    return round(float(x),n)
def poss(n,value,prec=1):
    y=F(str(value))*10**prec
    den=100*10**prec
    lo=y-F(1,2)
    hi=y+F(1,2)
    return [x for x in range(n+1) if lo*n<=den*x<hi*n]
def trunc_poss(n,value,prec=1):
    y=F(str(value))*10**prec
    den=100*10**prec
    return [x for x in range(n+1) if y*n<=den*x<(y+1)*n]
def ratios(t):
    a,b,c,d=t
    return [F(a,a+c),F(d,b+d),F(a,a+b),F(d,c+d),F(a+d,sum(t))]
def exact_pair(b,c):
    n=b+c
    return min(F(1),F(2*sum(comb(n,k) for k in range(min(b,c)+1)),2**n))
def stats(t):
    a,b,c,d=t
    n=sum(t)
    pe=F((a+b)*(a+c)+(c+d)*(b+d),n*n)
    po=F(a+d,n)
    return (po-pe)/(1-pe) if pe!=1 else None
def possible_pairs(n,a,b):
    for j in range(max(0,a+b-n),min(a,b)+1):
        yield (j,a-j,b-j,n-a-b+j)
def same_display(v,x,k=3):
    y=F(str(x))
    pad=F(1,2*10**k)
    return y-pad<=v<y+pad
def pearson_3x2(pairs):
    ns=[a+b for a,b in pairs]
    pt=F(sum(a for a,b in pairs),sum(ns))
    v=F(0)
    for (a,b),n in zip(pairs,ns):
        for z,e in zip([a,b],[n*pt,n*(1-pt)]):
            v+=(z-e)**2/e
    return v
def hard_rules(n1,n0,a,b,target):
    out=[]
    best={}
    for word in product([0,1],repeat=4):
        w=list(reversed(word))
        poss1=sorted({sum(i*j for i,j in zip(g,w)) for g in possible_pairs(n1,a[0],b[0])})
        poss0=sorted({sum(i*j for i,j in zip(g,w)) for g in possible_pairs(n0,a[1],b[1])})
        k="".join(map(str,word))
        if target[0] in poss1 and target[1] in poss0:
            out.append(k)
        best[k]={"min_flips_among_malignant":min(abs(n-target[0]) for n in poss1),
                 "min_flips_among_benign":min(abs(n-target[1]) for n in poss0)}
    return out,best
def conditional_q_shapes(n,successes):
    fa,fb,fc=[n-j for j in successes]
    shapes=set()
    for abc in range(min(fa,fb,fc)+1):
        for ab in range(min(fa-abc,fb-abc)+1):
            for ac in range(min(fa-abc-ab,fc-abc)+1):
                for bc in range(min(fb-abc-ab,fc-abc-ac)+1):
                    n1=fa+fb+fc-3*abc-2*(ab+ac+bc)
                    n2=ab+ac+bc
                    if n1+n2+abc<=n:
                        shapes.add((n1,n2))
    return sorted(shapes)
def exact_global_conditional(n1,n2,obs):
    d=Counter({(0,0,0):1})
    for mask in ([1]*n1+[2]*n2):
        if mask==1:
            v=[(1,0,0),(0,1,0),(0,0,1)]
        else:
            v=[(0,1,1),(1,0,1),(1,1,0)]
        w=Counter()
        for a,num in d.items():
            for b in v:
                w[tuple(i+j for i,j in zip(a,b))]+=num
        d=w
    return F(sum(count for t,count in d.items() if 3*sum(x*x for x in t)-sum(t)**2>=obs),3**(n1+n2))
def cochran(n, v):
    num=3*sum(i*i for i in v)-sum(v)**2
    shapes=conditional_q_shapes(n,v)
    dset=sorted(set(a+b for a,b in shapes))
    qvals=[F(num,d) for d in dset]
    exact=[exact_global_conditional(a,b,num) for a,b in shapes]
    return {"discordant_n_values":dset,"q_stat_range":[r(min(qvals)),r(max(qvals))],
            "q_ordinary_df2_p_range":[r(exp(-float(max(qvals))/2)),r(exp(-float(min(qvals))/2))],
            "q_exact_within_blocks_label_permutation_p_range":[r(min(exact)),r(max(exact))],
            "q_stats_rounded_2":sorted({r(x,2) for x in qvals})}

n1,n0=c["malignant"],c["benign"]
n=n1+n0
mt=c["table1"]
for s in mt:
    assert s[0]+s[2]==n1 and s[1]+s[3]==n0
rule_matches,rule_flips=hard_rules(n1,n0,mt[0],mt[1],mt[2])
assert rule_matches==[] and rule_flips["0001"]=={"min_flips_among_malignant":3,"min_flips_among_benign":0}
cheng_rates=[ratios(v) for v in mt]
ind_pairs=[[(tp,fn) for tp,fp,fn,tn in mt],[(tn,fp) for tp,fp,fn,tn in mt],
           [(tp,fp) for tp,fp,fn,tn in mt],[(tn,fn) for tp,fp,fn,tn in mt]]
chg_ind=[pearson_3x2(v) for v in ind_pairs]
min_pair_p={}
for name,v in zip(c["names"][:2],mt[:2]):
    e1=[exact_pair(a,b) for _,a,b,_ in possible_pairs(n1,v[0],mt[2][0])]
    min_pair_p[name]=r(min(e1))
assert min_pair_p=={"fluid_cytology":.25,"tumor_markers":1.0}

qn=q["malignant"]+q["benign"]
q_p=q["malignant"]; q_n=q["benign"]
qrows=[]
for i,(acc,se,sp) in enumerate(q["table1"]):
    a1=poss(q_p,se)
    a2=trunc_poss(q_p,se) if not a1 else a1
    td=poss(q_n,sp)
    qa=poss(qn,acc)
    assert len(a2)==len(td)==1
    qrows.append({"method":q["methods"][i],"allowed_total_correct_if_printed_pct":qa,
                  "compatible_tp_nearest_only":a1,"tp_allowing_sensitivity_truncation_in_combined":a2[0],
                  "tn":td[0],"ordinary_accuracy_pct_from_pair_of_rates":r(F(100*(a2[0]+td[0]),qn)),
                  "table_tp_fp_fn_tn":[a2[0],q_n-td[0],q_p-a2[0],td[0]]})
pair_matches=[]
first=qrows[1]["table_tp_fp_fn_tn"]
any_count=first[0]+first[1]
for s in range(qn+1):
    for t in possible_pairs(qn,any_count,s):
        kap=stats(t)
        if kap is not None and same_display(kap,q["published_SP70_vs_combined_kappa"]) and same_display(exact_pair(t[1],t[2]),q["published_SP70_vs_combined_mcnemar"]):
            pair_matches.append({"paired_table_both_pos_a_only_b_only_both_neg":t,"a_positive":any_count,"combined_positive":s,
                                 "kappa":r(kap),"exact_mcnemar_p":r(exact_pair(t[1],t[2]))})
assert len(pair_matches)==1 and pair_matches[0]["combined_positive"]==22
q_cyto_pairs=list(possible_pairs(q_p,qrows[0]["table_tp_fp_fn_tn"][0],pair_matches[0]["combined_positive"]))
q_cyto_p=[exact_pair(t[1],t[2]) for t in q_cyto_pairs]
q_cyto_k=[stats((a,b,c,d+q_n)) for a,b,c,d in q_cyto_pairs]

def binomial_cdf(n,x,p):
    return sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(x+1))
def invert_cdf(n,x,t):
    a,b=0.,1.
    for _ in range(55):
        m=(a+b)/2
        if binomial_cdf(n,x,m)>t:
            a=m
        else:
            b=m
    return (a+b)/2
an=a["malignant"]
ax=poss(an,a["printed_cytology_sensitivity_whole_pct"],0)
al,au=invert_cdf(an,min(ax)-1,.975),invert_cdf(an,max(ax),.025)
out={
 "cheng_2026":{
   "boolean_truth_tables_matching_both_strata_under_same_inputs":rule_matches,
   "truth_table_order_00_01_10_11_min_flips_per_stratum":rule_flips,
   "minimum_true_positive_joint_if_both_are_positive":max(0,mt[0][0]+mt[1][0]-n1),
   "maximum_true_positive_joint_under_literal_both_positive_rule":min(mt[0][0],mt[1][0]),
   "minimum_true_negative_joint_if_both_are_negative":n0-mt[0][1]-mt[1][1],
   "minimum_false_positive_under_any_positive_rule":max(mt[0][1],mt[1][1]),
   "table1_diagonal_percent_metrics_sens_spec_ppv_npv_acc":[[r(100*k) for k in rr] for rr in cheng_rates],
   "table1_standard_unweighted_kappa":[r(stats(t)) for t in mt],
   "comparison_sensitivity_min_pair_exact_p":min_pair_p,
   "cochran_sensitivity":cochran(n1,[x[0] for x in mt]),"cochran_specificity":cochran(n0,[x[3] for x in mt]),
   "independent_pearson_chi_square_sens_spec_ppv_npv":[r(s) for s in chg_ind],
   "independent_pearson_chi_square_df2_p_sens_spec_ppv_npv":[r(exp(-float(s)/2)) for s in chg_ind],
   "published_chi_square_labels_p_if_df2":[r(exp(-s/2)) for s in c["table2_chi_squared"]]
 },
 "qian_2020":{
   "table1_same_endpoint_reconstruction":qrows,"sp70_mann_whitney_rank_auc":r(1-F(q["published_SP70_U"])/(q_p*q_n)),
   "published_sp70_vs_combination_pair_fingerprint":pair_matches,
   "pct_bounds_for_cytology_vs_combination_with_both_fp0":{"mcnemar_exact_two_sided_p_range":[r(min(q_cyto_p)),r(max(q_cyto_p))],
      "kappa_range":[r(min(q_cyto_k)),r(max(q_cyto_k))],
      "any_kappa_rounded_to_published":any(same_display(k,q["published_cytology_vs_combined_kappa"]) for k in q_cyto_k)}
 },
 "arnold_2018_ordinary_binomial_context":{
   "possible_exact_numerators_yielding_46pct_on_515":ax,
   "clopper_pearson_95pct_outer_envelope_percentage_if_515_independent":[r(100*al),r(100*au)]
 }
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
