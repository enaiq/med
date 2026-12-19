#!/usr/bin/env python3
"""Reproduce effect-menu, denominators and direction checks (standard library)."""
import json
import math
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist as ND

D=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
z=ND().inv_cdf(.975)

def ci(n,m,s):
    a,b=n
    x,y=m
    sd0,sd1=s
    d=x-y
    se=math.sqrt(sd0*sd0/a+sd1*sd1/b)
    return [d, d-z*se,d+z*se]

def dosage_check():
    u=D["rafii_primary2011"]; q=D["plos2013"]
    n=u["actual_safety_arm_n"]; a=u["ADAS_Cog_high_dose_secondary"]
    arms={"primary_n":n["placebo"]+n["200_microgram_BID"],
          "high_dose_n":n["placebo"]+n["400_microgram_BID"]}
    d11=a["week11_changes"][0]-a["week11_changes"][1]
    d16=a["week16_changes"][0]-a["week16_changes"][1]
    assert round(d11,2)==q["ADAS_Cog_11w_rafii_only"]["MD_CI"][0]
    assert round(d16,2)==q["ADAS_Cog_16w_rafii_only"]["MD_CI"][0]
    assert q["ADAS_Cog_11w_rafii_only"]["n"]==q["ADAS_Cog_16w_rafii_only"]["n"]==arms["high_dose_n"]
    assert arms["primary_n"]!=arms["high_dose_n"]
    return {"nominal_actual_arm_sums":arms,"high_dose_MDs":[d11,d16],
            "primary_week16_P":u["prespecified_primary"]["P"],"high_dose_2nd_P":[a["P11"],a["P16"]],
            "Chinese_target_total_daily_microgram":400,"US_primary_total_daily_microgram":400,
            "US_secondary_high_total_daily_microgram":800}

def round_percent(s,nmax,truncate=False):
    i=F(s); h=F(1,200)
    lo,hi=((i,i+2*h) if truncate else (i-h,i+h))
    return [[j,n] for n in range(1,nmax+1) for j in range(n+1) if lo<=100*F(j,n)<hi]

def percent_counts(n,s):
    p=len(s.split(".")[1]) if "." in s else 0
    v=F(s); e=F(1,2*10**p)
    return [i for i in range(n+1) if v-e<=100*F(i,n)<v+e]

def fisher(t,N,c,M):
    total=t+c
    low=max(0,total-M)
    high=min(N,total)
    den=math.comb(N+M,total)
    probs={x:math.comb(N,x)*math.comb(M,total-x) for x in range(low,high+1)}
    return sum(v for v in probs.values() if v<=probs[t])/den

def event_or(t,N,c,M):
    out=t*(M-c)/((N-t)*c)
    s=math.sqrt(1/t+1/(N-t)+1/c+1/(M-c))
    return [out,math.exp(math.log(out)-z*s),math.exp(math.log(out)+z*s)]

def odds(t,p):
    t,p=F(str(t)),F(str(p))
    return float((t/(100-t))/(p/(100-p)))

def odds_bounds(t,p):
    a,b=F(str(t)),F(str(p)); e=F(1,20)
    return [odds(a-e,b+e),odds(a+e,b-e)]

def cibi_check():
    q=D["review2025"]; co=D["cochrane"]["CIBIC_12w_OR_CI_forest"]
    x,y=q["CIBIC_1_to_3_pct"]
    main=odds(x,y); xx=odds_bounds(x,y)
    o=odds(*q["ADAS_noncog_pct"]); oo=odds_bounds(*q["ADAS_noncog_pct"])
    assert xx[1]<co[1]
    adl=D["zhang2002"]["abstract"]["ADL_at_least_10pct_treatment_pct"]
    r=round_percent(adl,100); t=round_percent(adl,100,True)
    assert r==[] and t==[[19,58]]
    ca=D["zhang2002"]; a=ca["abstract"]; n=ca["randomized"]; m=D["cochrane"]["ADAS_Cog_12w"]["n"]
    tables={}
    for k in ("later_CIBIC_1_to_3_percent", "later_ADAS_noncog_gt0_percent","later_ADAS_Cog_4point_percent","later_ADL_response_pct"):
        tables[k]={"using_randomized_denoms":[percent_counts(N,s) for N,s in zip(n,a[k])],
                   "using_Cochrane_ADAS_Cog_denoms":[percent_counts(N,s) for N,s in zip(m,a[k])]}
    assert tables["later_CIBIC_1_to_3_percent"]["using_Cochrane_ADAS_Cog_denoms"]==[[58],[39]]
    f,d=D["cochrane"]["forest_CIBIC_counts"]
    forest=event_or(*f,*d)
    assert [round(x,2) for x in forest]==co
    return {"rounded_same_source_denominator_candidates":tables,
            "Cochrane_forest_CIBIC_event_OR_recomputed":forest,
            "if_58_of_98_vs_39_of_96_late_abstract":event_or(58,98,39,96),
            "if_58_of_98_vs_39_of_96_fisher_P":fisher(58,98,39,96),
            "review_CIBIC_implied_OR":main,"review_CIBIC_literal_point_range":xx,
            "review_ADAS_nonCog_implied_OR":o,"review_ADAS_nonCog_literal_point_range":oo,
            "source_CIBIC_OR_CI":co,"ADL_nearest_integer_cmpt":r,"ADL_truncation_cmpt":t,
            "treatment_patient_denominator_max":100}

def main():
    q=D["cochrane"]["ADAS_Cog_12w"]
    n1=q["n"]; n2=D["zhang2002"]["randomized"]
    s,m=q["sd"],q["means"]
    calc1=ci(n1,m,s); calc2=ci(n2,m,s)
    assert [round(v,2) for v in calc1]==q["MD_CI"]
    assert [round(v,2) for v in calc2]==D["plos2013"]["ADAS_Cog_12w_zhang_only"]["MD_CI"]
    p=D["plos2013"]
    assert p["ADAS_Cog_6w_pooled"]["MD_CI"][1]<0<p["ADAS_Cog_6w_pooled"]["MD_CI"][2]
    assert p["ADAS_Cog_12w_zhang_only"]["MD_CI"][2]<0
    alt=p["ADAS_Cog_12w_zhang_only"]["n"]+p["ADAS_Cog_11w_rafii_only"]["n"]
    assert alt==p["ADAS_Cog_6w_pooled"]["n"]
    xo=D["xu_original1995"]; nn=sum(xo["n_by_arm"])
    assert nn==103 and D["review2025"]["xu_reported_n"]-nn==28
    print(json.dumps({
        "ADAS_12w_same_MD_SD":{"Cochrane_n":n1,"Cochrane_recomputed":calc1,
                               "randomized_n":n2,"randomized_recomputed":calc2},
        "ADAS_6w_vs_12w_2013":p,
        "dosage_scope":dosage_check(),
        "label_checks":cibi_check(),
        "Xu1995":{"actual_n":nn,"review_claim_n":D["review2025"]["xu_reported_n"],
                  "actual_weeks":xo["weeks"],"review_claim_weeks":D["review2025"]["xu_reported_weeks"]},
    },indent=2,sort_keys=True))
if __name__=="__main__":
    main()
