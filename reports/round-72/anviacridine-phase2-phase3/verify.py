#!/usr/bin/env python3
"""R72. Python 3 standard library. Public aggregates only."""
from decimal import Decimal as D, ROUND_HALF_UP
from itertools import product
from json import dumps, loads
from math import erfc, exp, lgamma, log, log1p, sqrt
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
data = loads((HERE / "inputs.json").read_text(encoding="utf-8"))
out = {}

# Incomplete beta via continued fraction; right-tail F is I_x(b,a).
def bcf(a,b,x):
    qab, qap, qam = a+b, a+1, a-1
    tiny = 1e-300
    c = 1.0
    d = 1-qab*x/qap
    d = 1/(d if abs(d)>tiny else tiny)
    h = d
    for m in range(1,501):
        m2 = 2*m
        for q in (m*(b-m)*x/((qam+m2)*(a+m2)),
                  -(a+m)*(qab+m)*x/((a+m2)*(qap+m2))):
            d = 1+q*d
            d = 1/(d if abs(d)>tiny else tiny)
            c = 1+q/c
            c = c if abs(c)>tiny else tiny
            delta = d*c
            h *= delta
        if abs(delta-1)<1e-13:
            return h
    raise ArithmeticError("beta continued fraction did not converge")

def ibeta(x,a,b):
    if x==0 or x==1: return float(x)
    f = exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    return f * bcf(a,b,x)/a if x < (a+1)/(a+b+2) else 1-f*bcf(b,a,1-x)/b

def f_sf(f,df1,df2):
    return ibeta(df2/(df2+df1*f),df2/2,df1/2)

def chi_sf(q,k):
    # Recur between positive integer/half-integer shape parameters.
    x=q/2
    if x==0: return 1.
    s, y = (0.5, erfc(sqrt(x))) if k%2 else (1.,exp(-x))
    while s<k/2:
        y += exp(s*log(x)-x-lgamma(s+1))
        s+=1
    return y

def chisq(t):
    t=[row for row in t if sum(row)]
    rt=[sum(row) for row in t]
    ct=list(map(sum,zip(*t)))
    N=sum(rt)
    df=(len(rt)-1)*(len(ct)-1)
    xx=sum((t[i][j]-ri*cj/N)**2/(ri*cj/N)
           for i,ri in enumerate(rt) for j,cj in enumerate(ct))
    return {"statistic":xx,"df":df,"p":chi_sf(xx,df)}

def anova(m,s,n,dm=0,ds=0):
    N=sum(n)
    d1,d2=len(n)-1,N-len(n)
    lo=[x-dm for x in m]; hi=[x+dm for x in m]
    def ssb(u):
        bar=sum(ni*xi for ni,xi in zip(n,u))/N
        return sum(ni*(xi-bar)**2 for ni,xi in zip(n,u))
    def ssw(sd):
        return sum((ni-1)*si**2 for ni,si in zip(n,sd))
    def pv(b,w):
        return f_sf((b/d1)/(w/d2),d1,d2)
    # min_u sum(n_i*(u_i - mean(u))^2) = min_a sum(n_i*(clip_i(a)-a)^2).
    low,high=min(lo),max(hi)
    for _ in range(80):
        mid=(low+high)/2
        deriv=sum(ni*(mid-max(l,min(h,mid))) for ni,l,h in zip(n,lo,hi))
        if deriv>0: high=mid
        else: low=mid
    aa=(low+high)/2
    bmin=sum(ni*(aa-max(l,min(h,aa)))**2 for ni,l,h in zip(n,lo,hi))
    # Convex sum of squares attains a maximum at a box corner.
    bmax=max(ssb(v) for v in product(*zip(lo,hi)))
    return {"ordinary_ANOVA_p":pv(ssb(m),ssw(s)),
            "rounding_interval_p":[pv(bmax,ssw([si-ds for si in s])),
                                   pv(bmin,ssw([si+ds for si in s]))]}

a=data["phaseII"]
out["II_arm_sizes"]={"randomized_by_arm":a["randomized_2015"],"total_randomized":sum(a["randomized_2015"])}
w=a["adas_2017"]["week16_change"]
n=a["adas_2017"]["baseline"]["n"]
means=[D(str(x)) for x in w["means"]]
record=a["discussion_week16"]; pair=(D(str(record["improvement_from_baseline"])),D(str(record["placebo_contrast"])))
matches={}
for i,nm in enumerate(a["order"][:3]):
    tuple_i=(-means[i],means[-1]-means[i])
    if pair==tuple_i: matches[nm]=True
    key=f"{'ABC'[i]}_vs_D"
    param=a["appendix1_week16"][key]
    out.setdefault("II_adas_16",{})[nm]={
        "improvement":float(tuple_i[0]),"placebo_minus_group":float(tuple_i[1]),
        "appendix1_LSM_CI_midpoints":{g:float((D(str(v["ci"][0]))+D(str(v["ci"][1])))/2) for g,v in param.items()},
        "appendix1_LSM_CIs":{g:v["ci"] for g,v in param.items()},
        "discussion_contrast_in_CI":{g:D(str(v["ci"][0]))<=pair[1]<=D(str(v["ci"][1])) for g,v in param.items()}
     }
assert list(matches)==["low (A)"]
out["II_discussion_fingerprint"]={"published_label":record["label"],"matched_table2_arm":list(matches)[0],"reported_pair":list(map(float,pair)),
    "placebo_high_contrast_minus_mislabelled_difference":float(means[-1]-means[2]-pair[1])}
out["II_complete_case"]={"modified_ITT_baseline_n":sum(n),"16w_ADAS_change_n":sum(w["n"]),"16w_NPI_change_n":sum(a["npi_2017_week16_change"]["n"])}
out["II_complete_case"]["missing_ADAS_from_mITT"]=sum(n)-sum(w["n"])
out["II_complete_case"]["missing_NPI_from_mITT"]=sum(n)-sum(a["npi_2017_week16_change"]["n"])
out["II_ADAS_Table2_ANOVA_conditional"]={k:{"printed":v["printed_p"],**anova(v["means"],v["sd"],v["n"],.05,.05)} for k,v in a["adas_2017"].items()}
np=a["npi_2017_week16_change"]
out["II_NPI_Table3_week16_positive_control"]={"printed":np["printed_p"],**anova(np["change"],np["sd"],np["n"],.005,.005)}

out["II_cibic_appendix3"]={}
for week in ("week8","week16"):
    v=a["cibic_2017_appendix3"][week]; cnt=v["n_by_cat"]
    entries={"rounding_matches":0,"contingency_n_per_arm":list(map(sum,cnt)), "printed_p":v["printed_p"],"mismatches":[]}
    entries["percent_sum_as_printed"]=[str(sum(map(D,px))) for px in v["printed_percent"]]
    for arm, (co, px) in enumerate(zip(cnt,v["printed_percent"])):
        for j,(k, printed) in enumerate(zip(co,px)):
            computed=(100*D(k)/sum(co)).quantize(D("0.01"),rounding=ROUND_HALF_UP)
            if computed==D(printed):
                entries["rounding_matches"]+=1
            else:
                entries["mismatches"].append({"arm":a["order"][arm],"category":a["cibic_2017_appendix3"]["ordinal_order"][j],"count":k,"n":sum(co),"printed_percent":printed,"recalculated_percent":str(computed)})
    entries["Pearson_all_nonzero_categories"]=chisq(list(zip(*cnt)))
    entries["Pearson_any_worsening_vs_other"]=chisq([[sum(c[4:]) for c in cnt],[sum(c[:4]) for c in cnt]])
    out["II_cibic_appendix3"][week]=entries
assert out["II_cibic_appendix3"]["week8"]["rounding_matches"]==28
assert out["II_cibic_appendix3"]["week16"]["rounding_matches"]==27

b=data["phaseIII"]
N=b["n_reported_chinese_registry_mirror"]
m=b["adas_week26"]["mean"]; s=b["adas_week26"]["sd"]
d=round(m[0]-m[2],2)
s_sum=s[0]+s[2]
t_max=d*sqrt(N)/s_sum
# In the most favorable nearest-0.01 rounding limits, gap is at most 0.81.
d_max=d+.01; s_min=s_sum-.01
t_max_favorable=d_max*sqrt(N)/s_min
z=NormalDist().inv_cdf(.975)
out["III_week26_continuous"]={
  "raw_test_minus_placebo":round(m[0]-m[1],2),
  "raw_test_minus_active":d,
  "adjusted_test_minus_placebo_published":b["adas_week26"]["adjusted_test_minus_placebo"],
  "unadjusted_head_to_head_t_upper_if_N_max_600":t_max,
  "unadjusted_t_upper_including_rounding_if_N_max_600":t_max_favorable,
  "two_sided_normal_p_lower_including_rounding":erfc(t_max_favorable/sqrt(2)),
  "combined_n_boundary_normal_approx":(z*s_sum/d)**2,
  "combined_n_boundary_normal_approx_rounding_favorable":(z*s_min/d_max)**2
}
assert t_max_favorable<z

def compatible(n,k,p):
    return (2*p-1)*n <= 20000*k < (2*p+1)*n

def event_arms(p,pc):
    v=int(D(p)*100); vc=int(D(pc)*100)
    return [(k,j) for j in range(1,N+1) for k in range(max(0,v*j//10000-1),min(j,v*j//10000+1)+1)
            if compatible(j,k,v) and compatible(j,j-k,vc)]
aa,pp,rr=[event_arms(p,pc) for p,pc in zip(b["adas_week26_ge3_pct"],b["adas_week26_lt3_pct"])]
def freq(*a):
    return [[k for k,nx in a],[nx-k for k,nx in a]]
least_unadjusted=min((chisq(freq(x,z))["p"],x,z) for x,z in product(aa,rr) if x[1]+z[1]+pp[0][1]<=N)
xlist=[]
for x,y,z_ in product(aa,pp,rr):
    nsum=x[1]+y[1]+z_[1]
    if nsum<=N:
        xlist.append((chisq(freq(x,y,z_))["p"],[x,y,z_]))
lo=min(xlist)
out["III_responder_ordinary_count_sensitivity"]={
    "compatible_triples_total_at_most_600":len(xlist),
    "min_n_each_arm_separately":[aa[0][1],pp[0][1],rr[0][1]],
    "nominal_omnibus_min_pearson_p_and_example_counts":lo,
    "nominal_omnibus_p_under_0_001_triples":sum(row[0]<.001 for row in xlist),
    "test_vs_active_best_case_pearson_two_sided_p_and_counts":least_unadjusted,
    "test_n_candidates_under_200_per_arm":[[k,j] for k,j in aa if j<=200],
    "active_n_candidates_under_200_per_arm":[[k,j] for k,j in rr if j<=200]
}
# Conditional common patient-count denominator for publicly repeated ADR rates.
c=b["2026_domestic_medical_coverage_ADR_pct"]
def integer_proportion(p):
    v=int(D(p)*100)
    return {j:k for j in range(1,N+1) for k in range(max(0,v*j//10000-1),min(j,v*j//10000+1)+1)
            if compatible(j,k,v)}
by_drug=list(map(integer_proportion,c["test_arm_all_ADR_serious_ADR_withdrawal_due_to_ADR"]))
npbc=integer_proportion(c["placebo_any_ADR"])
nac=integer_proportion(c["active_any_ADR"])
n_drug=sorted(set.intersection(*(set(mp) for mp in by_drug)))
assert n_drug==[357]
combinations_safety=[]
for n_t,n_p,n_a in product(n_drug,npbc,nac):
    if n_t+n_p+n_a>N: continue
    arms=[(by_drug[0][n_t],n_t),(npbc[n_p],n_p),(nac[n_a],n_a)]
    combinations_safety.append({"any_ADR_rates_as_count_n":arms,
       "total_for_comparisons":n_t+n_p+n_a,
       "three_arm_Pearson":chisq(freq(*arms)),
       "test_vs_active_Pearson":chisq(freq(arms[0],arms[2])),
       "test_vs_placebo_Pearson":chisq(freq(arms[0],arms[1]))})
out["III_domestic_coverage_ADR_conditional"]={
    "test_arm_common_n":[[j]+[mp[j] for mp in by_drug] for j in n_drug],
    "common_n_pair_valid_combinations":combinations_safety,
    "conditions":"one binary patient count per percentage, common test-arm denominator, two-decimal percentages, positive n for all three arms, at most 600 overall"
}
print(dumps(out,ensure_ascii=False,indent=2,allow_nan=False))

