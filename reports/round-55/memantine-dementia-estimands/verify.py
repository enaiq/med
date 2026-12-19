#!/usr/bin/env python3
"""Recalculate the comparisons of public memantine aggregates. Standard library."""
from fractions import Fraction
from functools import lru_cache
import json
from math import comb, erfc, sqrt
from pathlib import Path
from statistics import NormalDist

X = json.loads(Path(__file__).with_name('inputs.json').read_text())
rt = lambda v: round(v, 9)
normp = lambda z: erfc(abs(z)/sqrt(2))
zcrit = NormalDist().inv_cdf(.975)

def smd(a):
    m1,s1,n1,m0,s0,n0=a
    df=n1+n0-2
    d=(m1-m0)/sqrt(((n1-1)*s1**2+(n0-1)*s0**2)/df)
    g=d*(1-3/(4*df-1))
    v=1/n1+1/n0+g**2/(2*(n1+n0))
    return g,v

def meta(inrows):
    gv=[smd(a) for a in inrows.values()]
    g=[a for a,b in gv];w=[1/b for a,b in gv];W=sum(w)
    mf=sum(v*x for v,x in zip(g,w))/W
    Q=sum(wi*(gi-mf)**2 for wi,gi in zip(w,g))
    df=len(g)-1
    tau2=max(0,(Q-df)/(W-sum(q*q for q in w)/W))
    wr=[1/(b+tau2) for a,b in gv]
    W=sum(wr);m=sum(v*x for v,x in zip(g,wr))/W
    se=1/sqrt(W);z=abs(m/se)
    return {
        "n":sum(a[2]+a[5] for a in inrows.values()),"k":len(g),
        "hedges_g":rt(m),"bounds_95":[rt(m-zcrit*se),rt(m+zcrit*se)],
        "z":rt(z),"p_two_sided":rt(normp(z)),"Q":rt(Q),"tau2_DL":rt(tau2),
        "individual_g":{k:rt(v) for k,v in zip(inrows,g)},
        "weight_percent":{k:rt(100*v/W) for k,v in zip(inrows,wr)}
    }

out={"domino":{},"forest":{},"mild_ad":{},"2025_citations":{},"nakamura":{}}
D=X["domino"]; T=D["thresholds_positive_benefit"]; result=out["domino"]
result["randomized_total"]=sum(D["randomized_arms"])
result["severe_moderate_totals"]=[sum(D["baseline_severe_by_arm"]),sum(D["baseline_moderate_by_arm"])]
result["randomized_to_direct_add_on_or_same_donepezil_placebo"]=D["randomized_arms"][2:]
result["week52_scores_over_all_randomized"]={a:rt(b/result["randomized_total"]) for a,b in D["available_outcome_at_week52"].items()}
result["contrast_thresholds"]={}
for c,endpoints in D["contrasts"].items():
    row={}
    for e,(point,lo,hi,p) in endpoints.items():
        benefit,B=(point,[lo,hi]) if e=="SMMSE" else (-point,[-hi,-lo])
        row[e]={"benefit_point":benefit,"benefit_CI":B,"point_minus_MCID":rt(benefit-T[e]),"effect_in_MCID_units":rt(benefit/T[e]),"CI_contains_0":B[0]<=0<=B[1],
        "CI_contains_MCID":B[0]<=T[e]<=B[1],"point_exceeds_MCID":benefit>T[e],"published_p":p,
        "p_is_upper_bound":e in D['p_censor'].get(c,[])}
    result["contrast_thresholds"][c]=row
result["interaction_p"]=D["interaction_p"]

for name,d in X["ean_forests"].items():
    r=meta(d["rows"]);c,e=d["country_guide"],d["ean_print"]
    r["matches_country_on_n_k_and_smd"]=r["n"]==c["n"] and r["k"]==c["k"] and round(r["hedges_g"],2)==c["smd"]
    r["p_from_EAN_rounded_Z"]=rt(normp(e["z"]))
    r["country_p"]=c["p"]
    if "p" in e:
        r["country_p_over_EAN_printed_p"]=rt(c['p']/e['p'])
    out["forest"][name]=r

M=X["mild_ad"];a,b=M["country_guide"];c,d=M["schneider_2011_reference_40"]
out["mild_ad"]={"country_minus_cited_reference_n":a-c,"country_minus_cited_reference_k":b-d,
    "cochrane_six_month":[[e,n,k] for e,(n,k) in M["cochrane_2019_six_month_observed_case"].items()],
    "cochrane_mild_fraction":rt(M["cochrane_2019_nested"]["mild_analysed_max"]/M["cochrane_2019_nested"]["mild_to_moderate_analysed"])}

C=X["domestic_2025"]
ref32=C["reference32_rivastigmine_then_selective_addon"]
out["2025_citations"]={"ref23_country_minus_source_trials":C["ref23_country_trial_count"]-C["ref23_original_trial_count"],
    "ref23_original_randomized_total":sum(C["ref23_randomized_arms"]),
    "ref27_source_minus_country_trials":C["ref27_original_trial_count"]-C["ref27_country_trial_count"],
    "ref27_original_moderate_severe_n":sum(C["ref27_original_moderate_severe_arms"]),
    "ref32_responder_percent_in_selected_add_on":rt(100*ref32["addon_responded"]/ref32["addon_n"])}
N=X["japan_alternative_2014"];a,b=N["fas_arms_from_abstract_methods_table2"];u,v=N["fas_arms_printed_in_figure_captions"]
out["nakamura"]={"printed_arm_sum":u+v,"FAS_arm_sum":a+b,"caption_excess_over_FAS":u+v-N["fas_total"],
   "caption_excess_by_arm":[u-a,v-b],"caption_excess_over_initial_double_blind":u+v-N["enrolled_both_arms"],
   "flow_FAS":N["enrolled_both_arms"]-N["excluded_postbaseline"],
   "independent_table2_sex_arms":[sum(s) for s in N["table2_sex_counts_by_arm"]],
   "independent_table2_severity_arms":[sum(s) for s in N["table2_mmse_counts_by_arm"]],
   "figures_expected_LOCF_total":{k:N['fas_total']-v for k,v in N['figures_missing_baseline'].items()},
   "figures_LOCF_agree":all(N["fas_total"]-v==N["figures_locf_total"][k] for k,v in N["figures_missing_baseline"].items())}
out["nakamura"]["within_figure_LOCf_arm_sums"]={k:sum(v) for k,v in N["figures_printed_arms_locf"].items()}

@lru_cache(maxsize=None)
def binom(n,k):
    return comb(n,k)

def fisher(x,n,y,m):
    k=x+y
    w=lambda j: binom(n,j)*binom(m,k-j)
    observed=w(x)
    return Fraction(sum(w(j) for j in range(max(0,k-m),min(k,n)+1) if w(j)<=observed),binom(n+m,k))

def digit_hit(x,t,d):
    mid=Fraction(str(t)); half=Fraction(1,2*10**d)
    return mid-half <= x < mid+half

def rate(x,n):
    return Fraction(100*x,n)

def row_vals(row):
    x,n,y,m=row
    r1,r0=rate(x,n),rate(y,m)
    rd=r0-r1
    return {'memantine':[x,n],'placebo':[y,m],
      'risk_pct':[rt(float(r1)),rt(float(r0))],
      'risk_difference_pp':rt(float(rd)),
      'NNT_reciprocal':rt(float(100/rd)),
      'Fisher_p_two_sided':rt(float(fisher(x,n,y,m)))}

def candidates_rates(r,limits):
    ps=r["rates"]; nt,nc=limits
    arms=[]
    for rate_print,Nm in zip(ps,limits):
        arms.append([(x,n) for n in range(1,Nm+1) for x in {int(n*rate_print/100),int(n*rate_print/100)+1}
            if 0<=x<=n and digit_hit(rate(x,n),rate_print,1)])
    return [(x,n,y,m) for (x,n) in arms[0] for (y,m) in arms[1]
        if digit_hit(fisher(x,n,y,m),r['p'],4)]

def candidate_summaries(n,m,s,apply_bar_band):
    lo,hi=s["wide_memantine_pct_band"] if apply_bar_band else (0,100)
    for x in range((lo*n+99)//100,hi*n//100+1):
        center=Fraction(x*m,n)+Fraction(str(s["rd_print"]))*m/100
        floor=center.numerator//center.denominator
        for y in range(max(0,floor-1),min(m,floor+2)+1):
            rd=rate(y,m)-rate(x,n)
            if rd<=0 or not (digit_hit(rd,s["rd_print"],1) and digit_hit(100/rd,s["nnt_print"],1)): continue
            if s["p"] is None or digit_hit(fisher(x,n,y,m),s["p"],4): yield x,n,y,m

Z=N["language_figure5"]; A=Z["A_week24_LOCF"]; L=A["totals_fig4"]
low=candidates_rates(A["low"],L);high=candidates_rates(A["high"],L)
pairs=[(a,b) for a in low for b in high if [a[1]+b[1],a[3]+b[3]]==L]
assert len(pairs)==1
lo_row,hi_row=pairs[0]
for row,key in zip(pairs[0],["low","high"]):
    x,n,y,m=row;rd=rate(y,m)-rate(x,n)
    assert digit_hit(rd,A[key]["rd_print"],1) and digit_hit(100/rd,A[key]["nnt_print"],1)
nb=out["nakamura"]["language_figure5"]={
  "A_LOCf_totals":L,"A_candidates_before_sum":[len(low),len(high)],
  "A_paired_candidates":len(pairs),"A_LOCf_rows":[row_vals(lo_row),row_vals(hi_row)],"B_time_course":[],
}
for W in Z["B_time_course"]:
    N1,N0=W["totals_fig4_observed"]
    results=[]
    for apply_band in (False,True):
        matches=[]
        for n in range(1,lo_row[1]+1):
            for m in range(1,lo_row[3]+1):
                if N1-n>hi_row[1] or N0-m>hi_row[3]: continue
                low_candidates=list(candidate_summaries(n,m,W["low"],apply_band))
                if not low_candidates: continue
                for high_candidate in candidate_summaries(N1-n,N0-m,W["high"],apply_band):
                    for low_candidate in low_candidates:
                        matches.append((low_candidate,high_candidate))
        results.append(matches)
    assert len(results[1])==1
    nb["B_time_course"].append({"week":W["week"],"OC_totals":W["totals_fig4_observed"],
      "n_numeric_only_pairs":len(results[0]),"n_with_broad_plot_bands":len(results[1]),
      "pairs": [row_vals(x) for x in results[1][0]]})
w=Z["B_time_course"][-1]
nb["week24_B_using_same_LOCF_stratum_denominators_as_A"]={
 "low_admissible":len(list(candidate_summaries(lo_row[1],lo_row[3],w["low"],False))),
 "high_admissible":len(list(candidate_summaries(hi_row[1],hi_row[3],w["high"],False)))
}
out["2025_citations"]["ref26_post_hoc_RCT_aggregation"]=C["ref26_original"]
print(json.dumps(out,ensure_ascii=False,indent=2))
