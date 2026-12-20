#!/usr/bin/env python3
"""Reproduce the published CDR aggregates from offline inputs."""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import math
import json

d=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
Z=1.959963984540054
def band(s):
    x=Decimal(s); h=Decimal(5).scaleb(x.as_tuple().exponent-1)
    return F(x-h),F(x+h)
def r(x):
    return round(x,12)
def ok(x,s):
    a,b=map(float,band(s))
    return a-1e-13<=x<=b+1e-13
def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])+1e-13
def hits_if_value(x,n):
    a,b=band(x)
    return list(range(max(0,math.ceil(a*n)),min(n,math.floor(b*n))+1))
def wilson(k,n):
    p=k/n
    div=1+Z*Z/n
    mid=(p+Z*Z/(2*n))/div
    h=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/div
    return mid-h,mid+h
def wald(k,n):
    p=k/n
    h=Z*math.sqrt(p*(1-p)/n)
    return max(0,p-h),min(1,p+h)

# Regularized incomplete beta, followed by monotone inversion. This permits exact
# Clopper–Pearson intervals offline without a statistical package.
def beta_cf(a,b,x):
    ab=a+b; ap=a+1; am=a-1
    c=1.0; f=1.0-ab*x/ap
    tiny=1e-290
    if abs(f)<tiny: f=tiny
    f=1.0/f
    h=f
    for m in range(1,700):
        m2=2*m
        t=m*(b-m)*x/((am+m2)*(a+m2))
        f=1.0+t*f; c=1.0+t/c
        if abs(f)<tiny: f=tiny
        if abs(c)<tiny: c=tiny
        f=1.0/f; h*=f*c
        t=-(a+m)*(ab+m)*x/((a+m2)*(ap+m2))
        f=1.0+t*f; c=1.0+t/c
        if abs(f)<tiny: f=tiny
        if abs(c)<tiny: c=tiny
        f=1.0/f; step=f*c; h*=step
        if abs(step-1.0)<3e-14:
            return h
    raise ArithmeticError("beta fraction did not converge")
def betai(a,b,x):
    if x<=0:return 0.0
    if x>=1:return 1.0
    w=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):
        return w*beta_cf(a,b,x)/a
    return 1-w*beta_cf(b,a,1-x)/b
def beta_quantile(a,b,p):
    x,y=0.0,1.0
    for t in range(72):
        m=(x+y)/2
        if betai(a,b,m)<p:
            x=m
        else:
            y=m
    return (x+y)/2
def cp(k,n):
    return (0.0 if k==0 else beta_quantile(k,n-k+1,.025),
            1.0 if k==n else beta_quantile(k+1,n-k,.975))
def compatibility(x, n, methods):
    count=hits_if_value(x[0],n)
    result={"allowed_integer_numerators":len(count),"by_method":{}}
    for key,f in methods.items():
        limits=[f(k,n) for k in count]
        result["by_method"][key]={
             "both_rounded_endpoints_match":sum(ok(lo,x[1]) and ok(hi,x[2]) for lo,hi in limits),
             "union":([r(min(a for a,b in limits)),r(max(b for a,b in limits))] if limits else None),
        }
    if count:
        result["integer_range"]=[min(count),max(count)]
    return result

def weighted_centre(groups,i):
    return sum(F(g[i])*g[1] for g in groups)/sum(g[1] for g in groups)
def weighted_band(groups,i):
    n=sum(g[1] for g in groups)
    return [sum(g[1]*band(g[i])[j] for g in groups)/n for j in (0,1)]

n=d["nacc2010"]; h=d["hzhou2024"]
methods={"wald":wald,"wilson":wilson,"clopper_pearson":cp}
roc=[]
for x in n["cdr_gs_half_rows"]:
    assert 0<x["n"]<x["N"]
    roc.append({"code":x["code"],"clinical_half_cdr_case_n":x["n"],"all_cases_n":x["N"],
        "restricted_sensitivity":compatibility(x["sens"],x["n"],methods),
        "all_stage_sensitivity_as_alternative":compatibility(x["sens"],x["N"],methods),
        "restricted_specificity":compatibility(x["spec"],n["cdr_gs_half_n_mci"],methods),
        "all_stage_specificity_as_alternative":compatibility(x["spec"],n["mci_full_n"],methods)})
assert all(not any(t["both_rounded_endpoints_match"] for t in x["restricted_sensitivity"]["by_method"].values()) for x in roc)
groups=n["published_table2_dementia_groups"]
assert sum(x[1] for x in groups)==n["dementia_full_n"]
age=weighted_centre(groups,2); cb=weighted_band(groups,2); ab=band(n["age_table1_dementia"][0])
assert cb[0]>ab[1]
cdr=weighted_centre(groups,6)
cdr_band=weighted_band(groups,6)
cdr_table1_band=band(n["CDR_SB_table1_dementia"][0])
assert cdr_band[0]>cdr_table1_band[1]
table1_all_age=weighted_centre(n["table1_group_summary"],2)
table1_all_CDR=weighted_centre(n["table1_group_summary"],3)
assert ok(float(table1_all_age),n["table1_all_age"])
assert ok(float(table1_all_CDR),n["table1_all_CDR"])
male=sum(n["published_table2_dementia_groups_aggregate_male"])
assert male==n["table1_dementia_male"]
match_count=lambda scope,method:sum(x[scope]["by_method"][method]["both_rounded_endpoints_match"]>0 for x in roc)
all_roc=n["cdr_gs_half_rows"][-1]
at=hits_if_value(all_roc["sens"][0],all_roc["n"]);an=hits_if_value(all_roc["spec"][0],n["cdr_gs_half_n_mci"])
total_case_validation=all_roc["n"]+n["cdr_gs_half_n_mci"]
def chi_sf(z,df):
    if df==1:return math.erfc(math.sqrt(z/2))
    if df==2:return math.exp(-z/2)
    raise ValueError("only df=1,2 used")
def fisher(rows):
    x,j=rows
    p=x[1]+j[1]; total=x[0]+j[0]
    m=x[0]
    den=math.comb(total,m)
    def num(k):
        return math.comb(p,k)*math.comb(total-p,m-k)
    limit=num(x[1])
    return float(F(sum(num(k) for k in range(max(0,m-(total-p)),min(m,p)+1) if num(k)<=limit),den))
def cross_results(groups,z0,p0):
    total=sum(g for g,e in groups); events=sum(e for g,e in groups)
    frac=events/total
    pearson=sum((e-g*frac)**2*(1/(g*frac)+1/(g*(1-frac))) for g,e in groups)
    df=len(groups)-1
    p=chi_sf(pearson,df)
    band_chi=band(z0)
    p_from_chi=[chi_sf(float(band_chi[1]),df),chi_sf(float(band_chi[0]),df)]
    p_band=[0,float(p0[1:])] if p0.startswith("<") else list(map(float,band(p0)))
    out={"row_N":total,"outcome_events":events,"df":df,
         "pearson_chi_square":r(pearson),"pearson_p":r(p),
         "printed_stat_matches_pearson":ok(pearson,z0),
         "pearson_p_matches_printing":p_band[0]<=p<=p_band[1],
         "printed_chi_square_compatible_with_own_p_interval":overlap(p_from_chi,p_band),
         "p_range_from_printed_chi_square":list(map(r,p_from_chi)),
         "risks":[r(e/g) for g,e in groups]}
    if df==1:
        out["fisher_two_sided_p"]=r(fisher(groups))
        out["yates_p"]=r(chi_sf(sum(max(0,abs(e-g*frac)-.5)**2*(1/(g*frac)+1/(g*(1-frac))) for g,e in groups),1))
    return out
tbl1={}
for key,labels,grp,chi,p in h["published_table1"]:
    tbl1[key]=cross_results(grp,chi,p)
    assert tbl1[key]["row_N"]==h["n"] and tbl1[key]["outcome_events"]==h["events"]
def reg(row):
    name,b,s,w,p,o,l,u=row
    bb=band(b); ss=band(s)
    wo=float(F(b)/F(s))**2
    wr=[float(bb[0]/ss[1])**2,float(bb[1]/ss[0])**2]
    pwr=[chi_sf(wr[1],1),chi_sf(wr[0],1)]
    orr=list(map(math.exp,map(float,bb)))
    lor=[math.exp(float(bb[0])-Z*float(ss[1])),math.exp(float(bb[1])-Z*float(ss[0]))]
    upr=[math.exp(float(bb[0])+Z*float(ss[0])),math.exp(float(bb[1])+Z*float(ss[1]))]
    return {"name":name,"wald_from_centers":r(wo),"p_from_centers":r(chi_sf(wo,1)),
            "estimated_OR_from_centers":r(math.exp(float(F(b)))),
            "Wald_CI_from_centers":[r(math.exp(float(F(b))-Z*float(F(s)))),r(math.exp(float(F(b))+Z*float(F(s))))],
            "independent_rounding_compatibility":{"wald":overlap(wr,band(w)),"p":overlap(pwr,band(p)),"OR":overlap(orr,band(o)),"lo":overlap(lor,band(l)),"hi":overlap(upr,band(u))}}

om=h["omnibus_dementia_severity_wald"]
x=d["washington_rule"]["domain_scores_examples"]
for e in x:
    q=e["values"]; assert q[0]==.5
    assert e["expected_global"]==(1 if sum(v>=1 for v in q[1:])>=3 else .5)

out={"NACC_2010":{
 "same_six_domains_synthetic_equal_sum":[{"total":sum(e["values"]),"global":e["expected_global"]} for e in x],
 "dementia_subgroup_age_pooled_centre":r(float(age)),
 "table2_age_pooled_band":list(map(lambda k:r(float(k)),cb)),
 "table1_age_print_band":list(map(float,ab)),
 "table2_published_CDR_pooled_center":r(float(cdr)),
 "table2_published_CDR_pooled_band":list(map(lambda k:r(float(k)),cdr_band)),
 "table1_CDR_print_band":list(map(float,cdr_table1_band)),
 "published_table2_same_age_mean_SD_between_VaD_and_PPA":groups[3][2:4]==groups[4][2:4],
 "published_table2_same_CDR_mean_SD_between_FTD_and_other":groups[5][6:8]==groups[6][6:8],
 "table1_all_age_from_three_group_means":r(float(table1_all_age)),
 "table1_all_CDR_from_three_group_means":r(float(table1_all_CDR)),
 "sum_table2_male_dementia":male,
 "compatible_rows_by_method":{
      scope:{m:match_count(scope,m) for m in methods}
      for scope in ["restricted_sensitivity","all_stage_sensitivity_as_alternative","restricted_specificity","all_stage_specificity_as_alternative"]},
 "clinical_CDR_GS_half_binary_N":total_case_validation,
 "clinical_CDR_GS_half_raw_correct_fraction_if_fixed_empirical_threshold":list(map(r,[(min(at)+min(an))/total_case_validation,(max(at)+max(an))/total_case_validation])),
 "roc":roc},
 "Huzhou_2024":{
 "total_prevalence":r(h["events"]/h["n"]),
 "table1":tbl1,
 "table1_verified_rows":len(tbl1),
 "table1_chi_square_agreement_count":sum(x["printed_stat_matches_pearson"] for x in tbl1.values()),
 "table1_pearson_p_agreement_count":sum(x["pearson_p_matches_printing"] for x in tbl1.values()),
 "table1_printed_stat_p_agreement_count":sum(x["printed_chi_square_compatible_with_own_p_interval"] for x in tbl1.values()),
 "table2":list(map(reg,h["published_table2"])),
 "table2_dementia_severity_omnibus_p":r(chi_sf(float(F(om[0])),om[2]))}}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
