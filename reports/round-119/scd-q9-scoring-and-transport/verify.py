#!/usr/bin/env python3
"""Reproduce moment/rounding checks using only published aggregate SCD-Q9 inputs."""
import json
import math
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path

D=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
u=D["upstream"]; n=u["n"]; k=len(u["table6"])
ternary=set(u["ternary_items"])
def band(s):
    d=Decimal(s); h=Decimal(5).scaleb(d.as_tuple().exponent-1)
    return F(d-h),F(d+h)
def ok(x,s):
    a,b=band(s)
    return a<=x<=b
def var(S,Q,div):
    return (F(Q)-F(S*S,n))/div

def deleted_pairs(m,v,div):
    lo,hi=band(m); v0,v1=band(v); out=[]
    for S in range(math.ceil(lo*n),math.floor(hi*n)+1):
        for Q in range(math.ceil(v0*div+F(S*S,n)),math.floor(v1*div+F(S*S,n))+1):
            if (Q-S)%2==0: out.append((S,Q))
    return out

pairs=[deleted_pairs(r[1],r[2],n-1) for r in u["table6"]]
assert all(len(x)==1 for x in pairs)
pairs=[p[0] for p in pairs]
Tsum=F(sum(S for S,Q in pairs),k-1)
assert Tsum.denominator==1
Tsum=Tsum.numerator

def item_margins(row):
    j=item_number=row[0]; Sd,Qd=pairs[j-1]
    S=Tsum-Sd
    for z in (range(n+1) if item_number in ternary else (0,)):
        b=S-n-2*z; a=n-b-z
        if a<0 or b<0: continue
        yield (a,b,z)

def total_square_candidates(row):
    j=row[0]; Sd,Qd=pairs[j-1]; vd=var(Sd,Qd,n-1)
    rp,rq=map(float,band(row[3]))
    out={}
    for counts in item_margins(row):
        Si=sum((i+1)*g for i,g in enumerate(counts))
        Qi=sum((i+1)**2*g for i,g in enumerate(counts))
        vi=var(Si,Qi,n-1)
        if vi<=0 or vd<=0: continue
        denom=2*math.sqrt(vi*vd)
        lo=(vi+vd+rp*denom)*(n-1)+F(Tsum*Tsum,n)
        hi=(vi+vd+rq*denom)*(n-1)+F(Tsum*Tsum,n)
        for Q in range(math.ceil(lo-1e-11),math.floor(hi+1e-11)+1):
            if (Q-Tsum)%2: continue
            r=float((var(Tsum,Q,n-1)-vi-vd)/denom)
            if rp<=r<=rq: out.setdefault(Q,[]).append((counts,vi,r))
    return out

models=[total_square_candidates(r) for r in u["table6"]]
common=sorted(set.intersection(*(set(p) for p in models)))
assert len(common)==1
Q=common[0]
full=[p[Q] for p in models]
assert all(len(p)==1 for p in full)
hist,vi,ri=map(list,zip(*(p[0] for p in full)))
VT=var(Tsum,Q,n-1)
Vsum=sum(vi)
alpha=F(k,k-1)*(1-Vsum/VT)
assert ok(alpha,u["full_alpha"])
va=[var(S,Qd,n-1) for S,Qd in pairs]
deleted_a=[F(k-1,k-2)*(1-(Vsum-v)/rem) for v,rem in zip(vi,va)]
assert all(ok(a,t[-1]) for a,t in zip(deleted_a,u["table6"]))

# The scored total in table 3 is 16.5 minus W = sum(w_i X_i), w = 1 or 1/2.
w=[F(1,2) if j in ternary else F(1) for j in range(1,k+1)]
ci=[(VT+v-vd)/2 for v,vd in zip(vi,va)]
assert sum(ci)==VT
C=sum(x*y for x,y in zip(ci,w))
Vw_min=C*C/VT
Vwsum=sum(x*x*v for x,v in zip(w,vi))
# For e_i=X_i-centered-projection-on-T, sum_i e_i=0. Thus residual W is
# -0.5 sum of the ternary e_i; the triangle bound applies to either group.
residual=[v-c*c/VT for v,c in zip(vi,ci)]
bound_group=[sum(math.sqrt(x) for x,y in zip(residual,w) if y==g)**2 for g in [F(1,2),F(1)]]
Vw_max=float(Vw_min)+min(bound_group)/4
alpha_lo=F(k,k-1)*(1-Vwsum/Vw_min)
alpha_hi=k/(k-1)*(1-float(Vwsum)/Vw_max)

def rounded(f): return round(float(f),12)
def group_vectors(cap,nr):
    for a in range(min(nr,cap[0])+1):
        for b in range(min(nr-a,cap[1])+1):
            c=nr-a-b
            if c<=cap[2]: yield (a,b,c)

def mwz(low,high,nr,correction=0):
    N=2*nr
    U2=sum(x*(2*sum(low[:j])+low[j]) for j,x in enumerate(high))
    t=sum((a+b)**3-a-b for a,b in zip(low,high))
    v=nr**2/12*(N+1-t/(N*(N-1)))
    if v<=0:return None
    delta=(U2-nr**2)/2
    return math.copysign(max(0,abs(delta)-correction),delta)/math.sqrt(v)

def kth(t,i):
    count=0
    for j,v in enumerate(t,1):
        count+=v
        if i<=count:return j
    raise ValueError(i)

def q7(h,f):
    r=1+(sum(h)-1)*f; i=math.floor(r)
    return kth(h,i)+(r-i)*(kth(h,math.ceil(r))-kth(h,i))

def group_fit(item,limit):
    nr=u["group_n"]; target=u["table4_z"][item-1]
    a,b=map(float,band(target))
    vals=list(group_vectors(limit,nr))
    found=[]
    for l in vals:
        for h in group_vectors(tuple(i-j for i,j in zip(limit,l)),nr):
            z=mwz(l,h,nr)
            if z is not None and a<=z<=b:
                parts=[q7(h,f) for f in (.25,.5,.75)]
                found.append((l,h,rounded(z),parts,[kth(h,i) for i in (40,41,42)]))
    # Aggregate ordering conclusions only; no reconstructed respondent rows.
    return {"matching_ordinal_margin_pairs":len(found),
            "observed_Z":target,
            "calculated_Z_values":sorted(set(t[2] for t in found)),
            "compatible_high_type7_quartiles_sequences":sorted(set(tuple(t[3]) for t in found)),
            "compatible_high_order_40_41_42":sorted(set(tuple(t[4]) for t in found)),
            "table_high_quartiles":[u["table4_high_p25"][item-1],u["table4_high_medians"][item-1],u["table4_high_p75"][item-1]],
            "all_completely_separated":bool(found) and all(max(j for j,v in enumerate(t[1]) if v)<min(j for j,v in enumerate(t[0]) if v) for t in found)}
fits={str(j):group_fit(j,v) for j,v in enumerate(hist,1)}
down=D["downstream"]
def frac_hits(x,N):
    lo,hi=map(lambda x:x/100,band(x))
    return [i for i in range(N+1) if lo<=F(i,N)<=hi]
m=down["hao_mci_validation"]
sh=down["shanghai"]
def item_variance_sum_range(a):
    _,k,mean,s,alpha=a
    s0,s1=band(s);a0,a1=band(alpha)
    return ((1-F(k-1,k)*a1)*s0*s0,(1-F(k-1,k)*a0)*s1*s1)
G=[item_variance_sum_range(row) for row in sh["table2"]]
domains=[G[1][i]+G[2][i] for i in range(2)]
t0,t1=band(sh["table2"][0][3])
domain_implied_alpha=[F(9,8)*(1-domains[1]/(t0*t0)),F(9,8)*(1-domains[0]/(t1*t1))]
sm=[band(r[2]) for r in sh["table2"]]
sum_sm=[sm[1][i]+sm[2][i] for i in range(2)]
binary=set(range(1,10))-ternary
shb=set(sh["published_binary_items"]);sht=set(sh["published_ternary_items"])
out={"shanghai":{
        "implicit_item_variance_sums_full_and_subscales":[list(map(rounded,j)) for j in G],
        "subscales_combined_item_variance_sum":list(map(rounded,domains)),
        "implied_full_alpha_from_subscales":list(map(rounded,domain_implied_alpha)),
        "means_compatible_with_rounding":max(sm[0][0],sum_sm[0])<=min(sm[0][1],sum_sm[1]),
        "expected_binary_but_absent":sorted(binary-shb),
        "published_binary_extras":sorted(shb-binary),
        "expected_ternary_but_absent":sorted(ternary-sht),
        "published_ternary_extras":sorted(sht-ternary),
        "published_items_absent_from_original":sorted((shb|sht)-set(range(1,10))),
        "original_items_missing_from_published_rules":sorted(set(range(1,10))-(shb|sht)),
        "n_consistency":sh["n"]==sh["cases_scd_q9_positive"]+sh["control_scd_q9_negative"]},
     "source_scale":{
        "integer_rest_sum_and_square_sum":pairs,
        "alternative_n_denominator_candidate_counts":[len(deleted_pairs(r[1],r[2],n)) for r in u["table6"]],
        "raw_T_sum":Tsum,"raw_T_square_sum":Q,"raw_T_mean":rounded(F(Tsum,n)),
        "raw_T_variance":rounded(VT),"raw_sum_of_item_variances":rounded(Vsum),
        "corrected_correlations_reconstructed":list(map(rounded,ri)),
        "raw_alpha_reconstructed":rounded(alpha),"raw_alphas_if_deleted_reconstructed":list(map(rounded,deleted_a)),
        "official_score_alpha_bounds":[rounded(alpha_lo),rounded(alpha_hi)],
        "official_score_item_variance_sum":rounded(Vwsum),
        "cov_scaled_codes_with_raw_total":rounded(C),
        "official_total_variance_bounds":[rounded(Vw_min),rounded(Vw_max)],
        "reported_alpha_band":list(map(rounded,band(u["full_alpha"]))),
        "largest_rotated_loading_factor_groups":[[j for j,r in enumerate(u["table8_rotated_loadings"],1) if r[i]>r[1-i]] for i in [0,1]]},
     "mann_whitney":{"complete_separation_z":rounded(mwz((0,54,0),(54,0,0),u["group_n"])),"items":fits},
     "downstream":{
        "pingyin_SCD_positive_percent":rounded(100*down["pingyin"]["scd_positive"]/down["pingyin"]["n"]),
        "pingyin_MoCA_abnormal_percent":rounded(100*down["pingyin"]["moca_abnormal"]/down["pingyin"]["n"]),
        "guangzhou_SCD_positive_percent":rounded(100*down["guangzhou"]["scd_n"]/down["guangzhou"]["n"]),
        "mci_validation_threshold":m["cutoff"],
        "candidate_sensitivity_numerators":frac_hits(m["sensitivity_pct"],m["mci_n"]),
        "candidate_specificity_numerators":frac_hits(m["specificity_pct"],m["healthy_n"])}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
