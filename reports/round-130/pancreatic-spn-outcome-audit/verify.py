#!/usr/bin/env python3
"""Recompute public aggregate checks without Internet or participant data."""
from fractions import Fraction as F
from math import sqrt, comb, exp, log, log1p, lgamma, erfc
import json

def pct(a,n):
    return 100*a/n

def binary_tables(n,e,exposed):
    """All 2x2 count tables consistent with three published margins."""
    for a in range(max(0,e-(n-exposed)),min(e,exposed)+1):
        b,c,d=exposed-a,e-a,n-exposed-e+a
        yield a,b,c,d

def odds_grid(n,e,exposed,printed,places):
    half=F(1,2*10**places)
    value=F(printed)
    tbls=list(binary_tables(n,e,exposed))
    finite=[]
    matched=[]
    for a,b,c,d in tbls:
        if min(a,b,c,d)==0:
            continue
        odds=F(a*d,b*c)
        finite.append(odds)
        if value-half <= odds < value+half:
            se=sqrt(1/a+1/b+1/c+1/d)
            z=log(float(odds))/se
            matched.append({"OR":float(odds),"CI":[exp(log(float(odds))-1.96*se),
                                                     exp(log(float(odds))+1.96*se)],
                            "wald_p":erfc(abs(z)/sqrt(2))})
    return {"printed_OR":float(value),"exposed_total":exposed,
            "compatible_count_tables":len(tbls),"finite_positive_support":[float(v) for v in sorted(set(finite))],
            "matching_finite_models":matched}

specs={"male":(62,"2.78",2),"pancreatic_site":(451,".19",2),
       "lymph_node_surgery":(376,".893",3),"positive_regional_nodes":(14,"24.33",2),
       "chemoradiotherapy":(12,"9.98",2)}
odds={k:odds_grid(455,5,*v) for k,v in specs.items()}
assert [len(odds[k]["matching_finite_models"]) for k in specs]==[0,0,0,1,1]
assert round(odds["positive_regional_nodes"]["matching_finite_models"][0]["wald_p"],3)==.001
assert round(odds["chemoradiotherapy"]["matching_finite_models"][0]["wald_p"],3)==.047
assert all(round(y,2)==x for x,y in zip([3.72,159.29],odds["positive_regional_nodes"]["matching_finite_models"][0]["CI"]))
assert all(round(y,2)==x for x,y in zip([1.03,96.72],odds["chemoradiotherapy"]["matching_finite_models"][0]["CI"]))

def beta_contfrac(a,b,x):
    epsilon=1.0e-14
    floor=1.0e-295
    def sure(a):
        return a if abs(a)>floor else floor
    c=1.0
    d=1/sure(1-(a+b)*x/(a+1))
    h=d
    for m in range(1,500):
        x1=m*(b-m)*x/((a-1+2*m)*(a+2*m))
        d=1/sure(1+x1*d)
        c=sure(1+x1/c)
        h*=d*c
        x2=-(a+m)*(a+b+m)*x/((a+2*m)*(a+1+2*m))
        d=1/sure(1+x2*d)
        c=sure(1+x2/c)
        change=d*c
        h*=change
        if abs(change-1)<epsilon:
            return h
    raise ArithmeticError("beta recurrence did not converge")

def beta_reg(x,a,b):
    if x==0: return 0.0
    if x==1: return 1.0
    f=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return f*beta_contfrac(a,b,x)/a
    return 1-f*beta_contfrac(b,a,1-x)/b

def two_t(m1,s1,n1,m0,s0,n0):
    v1,v0=s1*s1/n1,s0*s0/n0
    pooled_df=n1+n0-2
    pooled_se=sqrt(((n1-1)*s1*s1+(n0-1)*s0*s0)/pooled_df*(1/n1+1/n0))
    welch_se=sqrt(v1+v0)
    welch_df=(v1+v0)**2/(v1*v1/(n1-1)+v0*v0/(n0-1))
    d=m1-m0
    a,b=d/pooled_se,d/welch_se
    p1=beta_reg(pooled_df/(pooled_df+a*a),pooled_df/2,.5)
    p2=beta_reg(welch_df/(welch_df+b*b),welch_df/2,.5)
    return {"difference":d,"pooled_t":a,"pooled_two_sided_p":p1,
            "welch_t":b,"welch_df":welch_df,"welch_two_sided_p":p2}

age=two_t(37,17.28,5,33.11,15.22,450)
diam=two_t(112.80,59.15,5,57.03,37.70,450)
assert round(age["pooled_two_sided_p"],3)==.571
assert round(diam["pooled_two_sided_p"],3)==.001
assert diam["welch_two_sided_p"]>.05

def pearson(rows):
    rs=list(map(sum,rows))
    cs=list(map(sum,zip(*rows)))
    N=sum(rs)
    X=sum((F(x)-F(r*c,N))**2/F(r*c,N) for rr,r in zip(rows,rs) for x,c in zip(rr,cs))
    df=(len(rows)-1)*(len(cs)-1)
    return float(X),erfc(sqrt(float(X)/2)) if df==1 else exp(-float(X)/2)

song_cells={
 "location":([[10,12,15],[26,9,32]],5.492),
 "diameter":([[19,18],[45,22]],2.518),
 "shape":([[30,7],[62,5]],3.065),
 "pseudocapsule":([[25,12],[50,17]],.591),
 "cystic_degeneration":([[7,30],[37,30]],12.872),
 "hemorrhage":([[6,31],[37,30]],14.956),
 "calcification":([[12,25],[19,48]],.189),
}
song={}
for k,(rows,printed) in song_cells.items():
    v,p=pearson(rows)
    totals=list(map(sum,rows))
    assert totals==[37,67]
    assert round(v,3)==printed
    song[k]={"counts":rows,"row_sum":totals,"printed_chi2":printed,"Pearson_chi2":v,"Pearson_p":p}

def exact_mcnemar(b,c):
    n=b+c
    p=F(2*sum(comb(n,j) for j in range(min(b,c)+1)),2**n)
    return min(F(1),p)

def paired_bounds(N,i,si,j,sj):
    overlaps=(max(0,i+j-N),min(i,j))
    discord=set()
    for m in range(overlaps[0],overlaps[1]+1):
        for u in range(max(0,si-(i-m)),min(si,m)+1):
            for v in range(max(0,sj-(j-m)),min(sj,m)+1):
                for z in range(max(0,u+v-m),min(u,v)+1):
                    discord.add((u-z,v-z))
    diffs=[b-c for b,c in discord]
    ps=[exact_mcnemar(b,c) for b,c in discord]
    na=pearson([[si,i-si],[sj,j-sj]])
    return {"overlap_bounds":list(overlaps),"possible_distinct_discordant_pairs":len(discord),
            "paired_A_minus_B_correct_counts":[min(diffs),max(diffs)],
            "min_p_exact_rational":str(min(ps)),"max_p_exact_rational":str(max(ps)),
            "min_p_exact":float(min(ps)),"max_p_exact":float(max(ps)),
            "independent_rows_naive_Pearson_chi2":na[0],"independent_rows_naive_Pearson_p":na[1]}

deng={}
for label,vals in {
    "MRI_CT":(169,124,228,146),
    "MRI_ultrasound":(169,124,234,78),
    "CT_ultrasound":(228,146,234,78)
}.items():
    deng[label]=paired_bounds(253,*vals)
assert deng["MRI_CT"]["overlap_bounds"]==[144,169]
assert deng["MRI_CT"]["paired_A_minus_B_correct_counts"]==[-45,62]
assert deng["MRI_CT"]["min_p_exact_rational"]==str(F(1,2**61))
assert deng["MRI_CT"]["max_p_exact"]==1
assert round(deng["MRI_CT"]["independent_rows_naive_Pearson_p"],3)==.049
assert deng["MRI_ultrasound"]["paired_A_minus_B_correct_counts"][0]>0
assert deng["CT_ultrasound"]["paired_A_minus_B_correct_counts"][0]>0
assert 564-sum([41,49,16,2,1])==471-16==455
assert round(pct(5,455),2)==1.10 and round(pct(450,455),2)==98.90
assert round(pct(58,455),2)==12.75 and round(pct(4,124),2)==3.23

out={
  "Pei":{"SEER_before_after_synchronous_exclusions":[471,455],
         "SEER_reported_events":5,"external_n_and_reported_events":[124,4],
         "training_external_C_indices":[.782,.865],
         "univariate_logit_full_margins":odds,
         "two_proportion_rechecks":{"SEER_no_recurrence":[98.51,pct(450,455)],
                                    "SEER_Asian":[12.57,pct(58,455)]},
         "reported_T_label_and_retests":{"age":{"printed_T":3.88,**age},
                                        "tumor_size_mm":{"printed_T":55.767,**diam}}},
  "Song":{"patients_lesions":[103,104],"printed_age_counts":[27,77],
          "reproduced_age_columns":song},
  "Deng":{"parent_n":253,"pairs":deng,"biopsy_fisher_positive_control":
                float(F(comb(13,5),comb(36,5)))}
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
