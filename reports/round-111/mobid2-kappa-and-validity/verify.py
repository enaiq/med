#!/usr/bin/env python3
"""Public aggregate verification for the Chinese MOBID-2 audit."""
from decimal import Decimal as D, ROUND_HALF_UP, localcontext
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import json
i=json.loads(Path(__file__).with_name("inputs.json").read_text())
n=i["nursing_2026"]; c=i["cui_2023"]; b=i["husebo_lineage_context"]
N=n["n"]
def half(t):
    return D(".5").scaleb(D(t).as_tuple().exponent)
def band(t):
    x,h = D(t), half(t)
    return x-h,x+h
def contains(x,t):
    lo,hi=band(t)
    return Q(lo)<=x<=Q(hi)
def fmt(q,d=9):
    x=D(q.numerator)/q.denominator if isinstance(q,Q) else D(q)
    return str(x.quantize(D(1).scaleb(-d),rounding=ROUND_HALF_UP))
def counts(perc,pop):
    return [k for k in range(pop+1) if contains(Q(100*k,pop),perc)]
def kappa(a,b,x):
    # a,b: marginal positives; x: intersection. Algebraic form of binary unweighted kappa.
    den=N*(a+b)-2*a*b
    return Q(2*N*x-2*a*b,den)
def lointer(a,b):
    return max(0,a+b-N)
def possible(a,b,text):
    return [x for x in range(lointer(a,b),min(a,b)+1) if contains(kappa(a,b,x),text)]
def joint(a,b,c,ab,ac,bc):
    solutions=[]
    for abc in range(min(ab,ac,bc)+1):
        values=[abc,ab-abc,ac-abc,a-ab-ac+abc,bc-abc,b-ab-bc+abc,c-ac-bc+abc,
                N-a-b-c+ab+ac+bc-abc]
        if min(values)>=0 and sum(values)==N: solutions.append(values)
    return solutions

margins={k:counts(v,N) for k,v in n["activity_detection_percent"].items()}
assert all(len(v)==1 for v in margins.values())
margins={k:v[0] for k,v in margins.items()}
pairs=[]; original=[]
for aa,bb,s in n["activity_kappa"]:
    a,bp=margins[aa],margins[bb]
    poss=possible(a,bp,s)
    grid=[(kappa(a,bp,z),z) for z in range(lointer(a,bp),min(a,bp)+1)]
    below=[r for r in grid if r[0]<Q(s)]
    above=[r for r in grid if r[0]>Q(s)]
    pairs.append((a,bp))
    original.append({"pair":[aa,bb],"printed":s,"matching_intersections":poss,"maximum":fmt(grid[-1][0]),
        "adjacent_grid_below_printed":None if not below else [fmt(below[-1][0]),below[-1][1]],
        "adjacent_grid_above_printed":None if not above else [fmt(above[0][0]),above[0][1]]})
assert [bool(r["matching_intersections"]) for r in original]==[True,False,False]

perm_solutions=[]
for perm in permutations(row[2] for row in n["activity_kappa"]):
    possible_per_pair=[possible(a,bp,s) for (a,bp),s in zip(pairs,perm)]
    for a,bp,cp in product(*possible_per_pair):
        for cells in joint(margins["PAINAD"],margins["PIMD"],margins["MOBID-2"],a,bp,cp):
            perm_solutions.append({"values_assigned_to_original_pair_order":perm,"pair_intersections":[a,bp,cp],
                "exact_kappa_in_original_pair_order":[fmt(kappa(*pq,v)) for pq,v in zip(pairs,(a,bp,cp))],
                "joint_ABC_positive_and_negative_pattern_counts":dict(zip(("111","110","101","100","011","010","001","000"),cells))})
assert len(perm_solutions)==1 and perm_solutions[0]["pair_intersections"]==[102,79,78]

ROC=[]
for positives in range(1,N):
    neg=N-positives
    rr=n["ROC"]
    cand=[counts(rr[u][v],tot) for u,v,tot in [("PIMD","sensitivity_percent",positives),
         ("MOBID-2","sensitivity_percent",positives),("PIMD","specificity_percent",neg),("MOBID-2","specificity_percent",neg)]]
    for p1,p2,f1,f2 in product(*cand):
        roc={"reference_positive":positives,"reference_negative":neg}
        for key,tp,tn in (("PIMD",p1,f1),("MOBID-2",p2,f2)):
            fp=neg-tn; fn=positives-tp
            roc[key]={"TP_FN_FP_TN":[tp,fn,fp,tn],"youden_exact_rounded":fmt(Q(tp,positives)+Q(tn,neg)-1,3),
                      "published_detection_positive_count_matches":tp+fp==margins[key]}
        ROC.append(roc)
assert len(ROC)==1 and ROC[0]["reference_positive"]==111 and ROC[0]["reference_negative"]==23
for scale,row in n["ROC"].items():
    assert row["youden"]==ROC[0][scale]["youden_exact_rounded"]

def anova(rows,ns):
    N0=sum(ns); g=len(ns)
    means=[D(x) for x in rows["means"]]
    sd=[D(x) for x in rows["sds"]]
    mean=sum(k*m for m,k in zip(means,ns))/N0
    mb=[half(x) for x in rows["means"]]
    sb=[half(x) for x in rows["sds"]]
    B0=BL=BH=D(0)
    for j in range(g):
        for k in range(j+1,g):
            q=abs(means[j]-means[k])
            e=mb[j]+mb[k]
            weight=D(ns[j]*ns[k])/N0
            B0+=weight*q**2
            BL+=weight*max(0,q-e)**2
            BH+=weight*(q+e)**2
    W0=sum((nn-1)*s**2 for s,nn in zip(sd,ns))
    WL=sum((nn-1)*max(0,s-e)**2 for s,e,nn in zip(sd,sb,ns))
    WH=sum((nn-1)*(s+e)**2 for s,e,nn in zip(sd,sb,ns))
    f=lambda B,W:D(N0-g)*B/(D(g-1)*W)
    f0,flow,fhi=f(B0,W0),f(BL,WH),f(BH,WL)
    fpl,fph=band(rows["F_printed"])
    sd0=((B0+W0)/(N0-1)).sqrt()
    sdlo=((BL+WL)/(N0-1)).sqrt()
    sdhi=((BH+WH)/(N0-1)).sqrt()
    sdpl,sdph=band(rows["baseline_table3_SD"])
    return {"df":[g-1,N0-g],"F_replication_point":fmt(f0),"F_rounding_conservative_interval":[fmt(flow),fmt(fhi)],
            "F_printed":rows["F_printed"],"F_rounding_compatible":flow<=fph and fhi>=fpl,
            "pooled_mean_point":fmt(mean),"pooled_mean_2dp":fmt(mean,2),"paired_baseline_table3_mean":rows["baseline_table3_mean"],
            "pooled_SD_point":fmt(sd0),"pooled_SD_rounding_conservative_interval":[fmt(sdlo),fmt(sdhi)],
            "paired_baseline_table3_SD":rows["baseline_table3_SD"],
            "pooled_SD_compatible_with_paired_baseline_if_same_effective_sample":sdlo<=sdph and sdhi>=sdpl}

anova_checks={k:anova(r,c["table2_n"]) for k,r in c["table2"].items()}
assert sum(c["table2_n"])==c["clinical_sample_patients"]
assert c["clinical_sample_patients"]+c["dual_caregiver_patients"]==c["caregivers"]
assert [v["F_rounding_compatible"] for v in anova_checks.values()]==[True,True,False]
assert all(row["pooled_mean_2dp"]==row["paired_baseline_table3_mean"] for row in anova_checks.values())
def integer_moments_bounded(mean,sd,n,cap=10):
    # All necessary first/second raw moment pairs at the printed precision.
    ml,mh=map(Q,band(mean)); sl,sh=map(Q,band(sd))
    result=[]
    for S in range(max(0, -(-(n*ml)//1)),min(n*cap,(n*mh)//1)+1):
        v=Q(S*S,n)
        lo=v+(n-1)*max(0,sl)**2
        hi=v+(n-1)*sh**2
        for T in range(-(-lo//1),min(hi//1,cap*S)+1):
            if S<=T and (T-S)%2==0:
                result.append((S,T))
    return result

def bounded_integer_feasible(n,S,T,cap=10):
    # Reachability of a count-free witness: states keep sums, square sums in
    # a bitset. It never emits simulated participant records.
    mask=(1<<(T+1))-1
    a=[0]*(S+1); a[0]=1
    for rep in range(n):
        other=[0]*(S+1)
        target_lo=max(0,S-(n-rep-1)*cap)
        target_hi=min(S,(rep+1)*cap)
        for j,bit in enumerate(a):
            if not bit: continue
            for v in range(max(0,target_lo-j),min(cap,target_hi-j)+1):
                other[j+v]|=(bit<<(v*v))&mask
        a=other
    return bool((a[S]>>T)&1)

def mixed_integer_moment_check(rows,ns):
    mat=[]
    for m,sd,n0 in zip(rows["means"],rows["sds"],ns):
        mat.append([a for a in integer_moments_bounded(m,sd,n0) if bounded_integer_feasible(n0,*a)])
    df=4,267
    calc=[]
    for moment_set in product(*mat):
        totals=sum(a for a,b in moment_set),sum(b for a,b in moment_set)
        weighted=sum(Q(a*a,n0) for (a,b),n0 in zip(moment_set,ns))
        ssb=weighted-Q(totals[0]**2,sum(ns))
        ssw=totals[1]-weighted
        ratio=ssb/df[0]/(ssw/df[1])
        calc.append({"F":fmt(ratio),"matches_original_F_rounding":contains(ratio,rows["F_printed"]),
                     "total_score_and_square_sum":totals})
    return {"realizable_group_score_and_square_sum_candidates":mat,"conditional_raw_moment_configuration_results":calc}

integer_cui={k:mixed_integer_moment_check(r,c["table2_n"]) for k,r in c["table2"].items()}
assert [sum(y["matches_original_F_rounding"] for y in v["conditional_raw_moment_configuration_results"]) for v in integer_cui.values()]==[1,2,0]
below=[D(r)<D(c["criterion_r_threshold"]) for r in c["criterion_r_observed"]]
assert all(below)
self_cases={k:counts(n["self_report_percent"][k],nn) for k,nn in n["self_report_stratum_n"].items()}
assert self_cases=={"moderate":[68],"severe":[15]}
assert sum(v[0] for v in self_cases.values())==n["self_report"]
assert b["pain_group_n"]+b["control_n"]==b["randomized"]
assert b["pain_group_clusters"]+b["control_clusters"]==b["clusters"]
print(json.dumps({
  "nursing_activity_margins":margins,"nursing_kappa_as_printed":original,"nursing_joint_label_permutation":perm_solutions,
  "independent_roc_integer_reconstructions":ROC,"self_report_denominator_positive_control":self_cases,
  "cui_table2_oneway_ANOVA":anova_checks,"cui_table2_if_bounded_integer_raw_scores":integer_cui,"cui_patient_caregiver_role_positive_control":
  {"patients":c["clinical_sample_patients"],"patients_with_a_second_caregiver":c["dual_caregiver_patients"],"caregivers":c["caregivers"]},
  "cui_criterion_threshold":c["criterion_r_threshold"],"cui_criterion_r_observed":c["criterion_r_observed"],"observed_r_below_threshold":below
},ensure_ascii=False,indent=2,sort_keys=True))
