#!/usr/bin/env python3
"""Offline audit of published margins, conventional rounded Wald reports and FFP."""
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist
from math import ceil, floor, erfc, log, sqrt, comb
import json

DATA = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
Z95 = NormalDist().inv_cdf(.975)
HALF = .005

def rnd(x): return round(x, 9)
def p1(k,n):
    return float((Decimal(k*100)/Decimal(n)).quantize(Decimal(".1"),rounding=ROUND_HALF_UP))

def mf(x): return Decimal(str(x))

def inverse(n,p):
    t=int(mf(p)*10)
    return [k for k in range(n+1) if (2*t-1)*n <= 2000*k < (2*t+1)*n]

def quantile_ranks(p,n):
    # Hyndman–Fan types 1–9, exact rank support from each definition.
    zero=n*p
    floor0=floor(zero)
    if zero.denominator==1:
        asym=[(int(zero),),(int(zero),int(zero)+1)]
    else:
        asym=[(ceil(zero),),(ceil(zero),)]
    x=zero-Fraction(1,2)
    j=floor(x)
    asym.append((j if x.denominator==1 and j%2==0 else j+1,))
    for m in [Fraction(0),Fraction(1,2),p,1-p,(p+1)/3,p/4+Fraction(3,8)]:
        h=zero+m
        j=floor(h)
        asym.append((j,) if h.denominator==1 else (j,j+1))
    return [[max(1,min(t,n)) for t in s] for s in asym]

def rank_bin(k,counts):
    total=0
    for i,n in enumerate(counts):
        total+=n
        if k<=total: return i
    raise ValueError(k)

def value_bin(v,limits):
    return 0 if v<limits[0] else 2 if v>limits[1] else 1

def pvalue(z): return erfc(z/sqrt(2))

def interval_min_max_abs_log(point):
    a,b=log(point-HALF),log(point+HALF)
    return (0.0 if a<=0<=b else min(abs(a),abs(b))), max(abs(a),abs(b))

def wald_set(h,l,u,printed_p,binary):
    a,b,d,e=l-HALF,l+HALF,u-HALF,u+HALF
    c_low,c_high=sqrt(a*d),sqrt(b*e)
    p_l,p_u=(0.0,float(printed_p[1:])) if printed_p.startswith("<") else (float(printed_p)-.0005,float(printed_p)+.0005)
    s_low,s_high=log(d/b)/(2*Z95),log(e/a)/(2*Z95)
    znum_min,znum_max=interval_min_max_abs_log(h)
    zlo,zhi=znum_min/s_high,znum_max/s_low
    w_p_l,w_p_h=pvalue(zhi),pvalue(zlo)
    expected_event_min=ceil(4/s_high**2) if binary else None
    excludes_null=(l-HALF>1 or u+HALF<1)
    contains_null=(l+HALF<1<u-HALF)
    assert excludes_null or contains_null
    below_threshold=(p_u<.05)
    assert below_threshold or p_l>.05
    return {"point_HR":h,"CI95":[l,u],"printed_P":printed_p,
            "printed_interval_excludes_1_beyond_rounding":excludes_null,
            "P_CI_5pct_decision_split":excludes_null!=below_threshold,
            "logWald_center_range": [rnd(c_low),rnd(c_high)],
            "logWald_center_compatible": h-HALF < c_high and c_low < h+HALF,
            "logWald_width_only_P_interval": [w_p_l,w_p_h],
            "possible_Wald_width_only_P_overlap":max(p_l,w_p_l)<min(p_u,w_p_h),
            "minimum_events_from_CI_if_ordinary_binary_Cox_Wald":expected_event_min}

def exact_mcnemar(b,c):
    n=b+c
    return min(Fraction(1),Fraction(2*sum(comb(n,i) for i in range(min(b,c)+1)),2**n))

def main():
    a=DATA["hainan"];N=a["n"]; out={}
    probs=[Fraction(1,4),Fraction(1,2),Fraction(3,4)]
    ranks=[quantile_ranks(p,N) for p in probs]
    envelop=[[min(sum(z,[])),max(sum(z,[]))] for z in ranks]
    assert envelop==[[21,22],[42,43],[63,65]]
    # At the median, conventional samples with odd n use rank 43. In the
    # Hyndman–Fan family type 4 interpolates between 42 and 43, both in the same bin.
    assert all(ranks[1][k]==[43] for k in [0,1,4,5,6,7,8])
    qrows=[]
    for source in a["table1"]:
        ct=source["counts"]
        assert sum(ct)==N
        bins=[[rank_bin(k,ct) for k in ab] for ab in envelop]
        assert all(x==y for x,y in bins)
        fl=[value_bin(x,source["cut"])==b[0] for x,b in zip(source["printed"],bins)]
        qrows.append({"key":source["key"],"n":N,"counts":ct,"cutpoints":source["cut"],
                      "printed_Q1_M_Q3":source["printed"],"rank_bins_0_1_2":[b[0] for b in bins],
                      "compatible_in_same_bins":fl})
    assert sum(v for r in qrows for v in r["compatible_in_same_bins"])==2
    out["table1_ranks"]={"ranks_per_Hyndman_Fan_type":ranks,"rank_envelopes":envelop,"usual_odd_sample_middle_rank":43,
                         "rows":qrows,"outside_same_printed_strata":7}
    u=a["urinary"]
    assert all(sum(u[k])==N for k in ["prose_baseline","table2_baseline","table2_early","table2_late"])
    pre_pos=N-u["table2_baseline"][0]
    assert pre_pos==20
    body=u["body_preexisting_stable_early"]+u["body_prose_new_early"]
    ts=N-u["table2_early"][0]
    assert body==pre_pos-u["body_recovered_both"]+u["body_prose_new_early"]==21 and ts==19
    exact_all=[str(exact_mcnemar(pre_pos-i,ts-i)) for i in range(max(0,pre_pos+ts-N),min(pre_pos,ts)+1)]
    assert len(exact_all)==20 and set(exact_all)=={"1"}
    out["urinary"]={"early_any_grade_prose_sum":body,"early_any_grade_table_sum":ts,"baseline_any_grade":pre_pos,
                    "baseline_grade1_2_prose":u["prose_baseline"][1:3],"baseline_grade1_2_table":u["table2_baseline"][1:3],
                    "paired_baseline_to_early_count_change_prose":body-pre_pos,
                    "paired_baseline_to_early_count_change_table":ts-pre_pos,
                    "exact_mcnemar_all_feasible_margins_completions":len(exact_all),"distinct_exact_p_using_table_margins":sorted(set(exact_all))}
    f=a["efficacy"];k=f["relapse_within_responders_prose"];nr=f["responders"]
    assert p1(k,N)==f["printed_pct_relapse"] and p1(k,nr)==42.9
    controls=[inverse(N,p) for p in f["five_year_values"]]
    assert controls==[[61],[73],[76],[81]]
    out["efficacy"]={"conditional_pct_rounded":p1(k,nr),"all85_pct_rounded":p1(k,N),
                     "conditional_minus_all85_pp":rnd(100*k/nr-100*k/N),
                     "five_year_crude_rational_fingerprint_not_event_inference":controls}
    w=[]
    for table in ["cox4","cox5"]:
        for v,b,*z in a[table]:
            for outcome,dat in zip(a["endpoints"],z):
                w.append({"printed_table":table[-1],"covariate":v,"outcome":outcome,
                          **wald_set(*dat,b)})
    s1=sum(z["P_CI_5pct_decision_split"] for z in w)
    s2=sum(not z["logWald_center_compatible"] for z in w)
    above=[z["minimum_events_from_CI_if_ordinary_binary_Cox_Wald"] for z in w if (z["minimum_events_from_CI_if_ordinary_binary_Cox_Wald"] or 0)>N]
    assert s1==10 and s2==21 and above==[142,88,135,158,161,123]
    out["cox"]={"rows":w,"same_5pct_convention_splits":s1,"logWald_CI_center_splits":s2,
                "minimum_events_greater_than_full_n":above,"full_n":N}
    s=DATA["spport"];A,B,C=map(mf,s["final_5y_ffp"])
    d=list(map(float,[B-A,C-A,C-B]))
    assert sum(s["randomized"])==1792 and sum(s["eligible_analysis"])==1716
    assert d==s["final_report_pair_differences"]
    assert s["asco_post_paired_differences"]==[d[1],d[0],d[2]]
    assert s["china_guide_rates"]==s["final_5y_ffp"]
    assert s["interim_3v2_p"]>s["interim_threshold_one_sided"]
    out["spport"]={"randomized_total":sum(s["randomized"]),"eligible_total":sum(s["eligible_analysis"]),
                   "excluded_after_randomization":[x-y for x,y in zip(s["randomized"],s["eligible_analysis"])],
                   "final_differences_pp":d,"asco_post_paired_differences":s["asco_post_paired_differences"],
                   "rounding_guaranteed_separation_first_two_pp": [rnd(abs(a-b)-.1) for a,b in zip(d[:2],s["asco_post_paired_differences"])],
                   "midterm_3v2_exceeds_p_boundary":s["interim_3v2_p"]>s["interim_threshold_one_sided"]}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
