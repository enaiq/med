#!/usr/bin/env python3
"""Verification of published aggregate claims. Standard library only, offline."""
import math,json,statistics
from pathlib import Path
from fractions import Fraction
I=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def betacf(a,b,x):
    """Continued fraction part of regularized incomplete beta."""
    tiny=1e-300
    def saf(v):
        return v if abs(v)>tiny else math.copysign(tiny,v)
    qab,qap,qam=a+b,a+1,a-1
    c=1.
    d=1./saf(1.-qab*x/qap)
    h=d
    for m in range(1,10001):
        m2=2*m
        v=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1./saf(1.+v*d)
        c=saf(1.+v/c)
        h*=d*c
        v=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1./saf(1.+v*d)
        c=saf(1.+v/c)
        z=d*c
        h*=z
        if abs(z-1)<4e-15:
            return h
    raise ArithmeticError("incomplete beta did not converge")

def ibeta(a,b,x):
    if x<=0: return 0.
    if x>=1: return 1.
    z=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x < (a+1)/(a+b+2):
        return z*betacf(a,b,x)/a
    return 1-z*betacf(b,a,1-x)/b

def pt(t,df):
    return ibeta(df/2,.5,df/(df+t*t))

def half(s):
    return .5*10**(-len(s.split(".")[-1])) if "." in s else .5

def printed_p_band(s):
    if s.startswith("<"):
        return 0.,float(s[1:])
    return float(s)-half(s),float(s)+half(s)

def overlaps(a,b):
    return a[0]<=b[1] and b[0]<=a[1]

def tails_stat(s,p,fn):
    a=abs(float(s))
    bounds=[fn(a+half(s)),fn(max(0,a-half(s)))]
    return {"statistic":s,"printed_P":p,"P_at_printed_stat":round(fn(a),10),
            "P_possible_bounds":[round(x,10) for x in bounds],
            "matches_with_rounding":overlaps(bounds,printed_p_band(p))}
def norm(z):
    return math.erfc(z/math.sqrt(2))

T1={key:tails_stat(z,p,norm) for key,z,p in I["zhang_table1"]["rows"]}
q=I["zhang_table2"]
T2={lab:{t:tails_stat(s,p,norm) for t,(s,p) in zip(q["phases"],dat)} for lab,*dat in q["rows"]}

q=I["zhang_table3"]
n=q["n"]
df0=n-len(q["covariates"])-2
T3={}
common=set(range(1,n-1))
aggregate={}
for lab,rs,ps in q["rows"]:
    T3[lab]={}
    for feature,r,p in zip(q["features"],rs,ps):
        def rho_p(a,df):
            return pt(a*math.sqrt(df/(1-a*a)),df)
        cand=[df for df in range(1,n-1)
              if tails_stat(r,p,lambda a:rho_p(a,df))["matches_with_rounding"]]
        it=tails_stat(r,p,lambda a:rho_p(a,df0))
        it["possible_df_at_most_unadjusted_df"]=cand
        it["P_using_df_unadjusted_n_minus_2"]=round(rho_p(abs(float(r)),n-2),10)
        T3[lab][feature]=it
        common &= set(cand)
        for df in cand:
            aggregate[df]=aggregate.get(df,0)+1

def frac_rate_matches(s,n):
    p=Fraction(s)
    h=Fraction(1,2*10**len(s.split(".")[-1]))
    return [k for k in range(n+1) if p-h<=Fraction(100*k,n)<=p+h]

H=I["hong_report"]
S=I["shen_report"]
case_normal,s_case_mci,s_case_ad=S["n_groups_nc_mci_ad"]
Q=S["copy_immediate_delayed_auc"]
D={
    "zhang_table1_normal_tail":T1,
    "zhang_table1_z_equivalent_to_reported_simplified_copy_P":round(statistics.NormalDist().inv_cdf(1-float(T1["简化临摹"]["printed_P"])/2),9),
    "zhang_table2_control":{"rows":T2,"compatible_rows":sum(r["matches_with_rounding"] for c in T2.values() for r in c.values()),"total_rows":sum(len(x) for x in T2.values())},
    "zhang_table3_partial_correlation":{"n":n,"conditional_df":df0,"compatible_cells_by_df":aggregate,
        "single_df_for_all_cells":sorted(common),"total_cells":sum(len(x) for x in T3.values()),
        "discordant_at_adjusted_n_minus_5":[[lab,f] for lab,inner in T3.items() for f,x in inner.items() if not x["matches_with_rounding"]],
        "rows":T3},
    "hong_total_score_integer_controls":{"sensitivity_ad":frac_rate_matches(H["printed_sensitivity_percent"],H["n_ad"]),
        "specificity_normal_plus_confusable":frac_rate_matches(H["printed_specificity_percent"],H["n_normal"]+H["n_confusable"]),
        "specificity_normal_only":frac_rate_matches(H["printed_specificity_percent"],H["n_normal"]),
        "identical_rate_pair_distinct_published_score_role":[H["source_cutoff_field"],H["consensus_2026_endpoint"]]},
    "shen_mci_normal_copy_minus_delay_auc":str(Fraction(Q["MCI_vs_NC"][0])-Fraction(Q["MCI_vs_NC"][2])),
    "prevalence_numeric_comparison":{"zhang_values_match_ADI_values_ignoring_text_qualifier":I["prevalence"]["zhang_intro_china_millions"]==I["prevalence"]["ADI2019_global_millions"],
        "zhang_5000_over_Jia_1507_ratio_populations_differ":round(50/I["prevalence"]["Jia2020_age60plus_China_dementia_millions"],9)},
    "kim_transfer":{"abs_body_caption_r_delta":round(abs(float(I["kim_vs_zhang"]["Kim_conventional_simplified_copy_corr_results"])-float(I["kim_vs_zhang"]["Kim_conventional_simplified_copy_corr_caption"])),9),
        "matching_fields":[x for x in ("Kim_conventional_simplified_copy_corr_results","Kim_conventional_simplified_copy_corr_caption") if I["kim_vs_zhang"][x]==I["kim_vs_zhang"]["Zhang_ref10_discussion"]]}
}
print(json.dumps(D,ensure_ascii=False,indent=2,sort_keys=True))
