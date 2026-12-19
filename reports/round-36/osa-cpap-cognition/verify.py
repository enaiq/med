#!/usr/bin/env python3
"""Exact integer score feasibilities, printed t replay and shared-reference bound."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from itertools import combinations
import json, math
from pathlib import Path
from statistics import NormalDist

Q2=F(1,200)
Z95=NormalDist().inv_cdf(.975)
def ff(x):
    return F(str(x))
def rn(x,k=9):
    return round(float(x),k)
def printed(x, digits):
    d=Decimal(x.numerator)/Decimal(x.denominator) if isinstance(x,F) else Decimal(str(x))
    return d.quantize(Decimal(1).scaleb(-digits),rounding=ROUND_HALF_UP)

def integer_interval(lo,hi):
    return list(range(math.ceil(lo),math.ceil(hi)))

def mean_candidates(n,mean,step=F(1),score_max=30):
    m=ff(mean)
    return [s for s in integer_interval(n*(m-Q2)/step,n*(m+Q2)/step) if 0<=s<=score_max*n/step]

def q_interval(n,s,sd,ddof):
    u=ff(sd)
    baseline=F(s*s,n)
    return [baseline+(n-ddof)*(u-Q2)**2,baseline+(n-ddof)*(u+Q2)**2]

def q_candidates(n,s,sd,ddof):
    return [q for q in integer_interval(*q_interval(n,s,sd,ddof)) if (q-s)%2==0]

def witness(n,s,Q):
    # These are complete moment checks only when an example is returned;
    # a missing three-value witness is not a general infeasibility claim.
    for x,y,z in combinations(range(31),3):
        a,b=y-x,z-x
        c,d=y*y-x*x,z*z-x*x
        u,v=s-x*n,Q-x*x*n
        den=a*d-b*c
        i,j=u*d-b*v,a*v-u*c
        if den and i%den==0 and j%den==0:
            ny,nz=i//den,j//den
            nx=n-ny-nz
            if min(nx,ny,nz)>=0:
                assert nx*x+ny*y+nz*z==s and nx*x*x+ny*y*y+nz*z*z==Q
                return [[v,c] for v,c in zip((x,y,z),(nx,ny,nz)) if c]
    return None

def score(n,v):
    m,sd=v
    vals=mean_candidates(n,m)
    byn=[k for k in range(1,n+1) if mean_candidates(k,m)]
    ans={"n_printed":n,"mean_printed":m,"sd_printed":sd,"sum_window_left_inclusive_right_exclusive":[rn(n*(ff(m)-Q2)),rn(n*(ff(m)+Q2))],
         "integer_sums":vals,"all_compatible_smaller_or_equal_integer_n":byn}
    if vals:
        sets=[q_candidates(n,s,sd,1) for s in vals]
        ans["sample_SD_square_sum_candidate_sets_after_parity"]=sets
        ans["sample_SD_square_sum_windows"]=[[rn(q) for q in q_interval(n,s,sd,1)] for s in vals]
        ans["population_SD_square_sum_candidate_sets_after_parity"]=[q_candidates(n,s,sd,0) for s in vals]
        ans["population_SD_square_sum_windows"]=[[rn(q) for q in q_interval(n,s,sd,0)] for s in vals]
        ans["example_0_to_30_sample_score_histogram"]=next((g for s,qs in zip(vals,sets) for q in qs if (g:=witness(n,s,q))),None)
        if ans["example_0_to_30_sample_score_histogram"]:
            hist=ans["example_0_to_30_sample_score_histogram"]
            m0=F(sum(x*c for x,c in hist),n)
            s0=math.sqrt(sum((x-m0)**2*c for x,c in hist)/(n-1))
            assert printed(m0,2)==printed(m,2) and printed(s0,2)==printed(sd,2)
    return ans

def t_for(a,b,n,m):
    mu,s=a; mv,t=b
    pooled=((n-1)*s*s+(m-1)*t*t)/(n+m-2)
    return (abs(mu-mv)/math.sqrt(pooled*(1/n+1/m)),
            abs(mu-mv)/math.sqrt(s*s/n+t*t/m))

def cho_bound(c):
    x,y=c["ad_HR_surgery_vs_controls"],c["ad_HR_no_surgery_vs_controls"]
    se=lambda p:math.log(p[2]/p[1])/(2*Z95)
    direct_log=math.log(x[0]/y[0])
    smallest_se=abs(se(x)-se(y))
    ext_x_min=math.log((x[2]-.005)/(x[1]+.005))/(2*Z95)
    ext_y_max=math.log((y[2]+.005)/(y[1]-.005))/(2*Z95)
    largest_delta=math.log((y[0]+.005)/(x[0]-.005))
    rounded_corners_z=largest_delta/(ext_x_min-ext_y_max)
    assert smallest_se>0 and rounded_corners_z<Z95
    return {"point_ratio_of_reported_HR":rn(math.exp(direct_log)),
             "Wald_CI_implied_SE_surgery_and_no_surgery":[rn(se(x)),rn(se(y))],
             "min_direct_log_HR_SE_by_covariance_bound":rn(smallest_se),
             "max_absolute_z_at_printed_centers":rn(abs(direct_log)/smallest_se),
             "max_absolute_z_conservative_rounding_outer_bound":rn(rounded_corners_z)}

def audit(d):
    x,m,c,s=(d[key] for key in ("shi_chen_2022","memories_1","cho_2018","shanghai_2025"))
    n,nn=x["group_sizes"]
    rows=x["score_summaries"]
    integer={k:[score(n,a),score(nn,b)] for k,(a,b) in rows.items() if not k.startswith("LOTCA")}
    assert sum(not e["integer_sums"] for p in integer.values() for e in p)==6
    assert integer["MMSE_pre"][0]["example_0_to_30_sample_score_histogram"]==[[11,9],[22,23],[25,8]]
    assert integer["MoCA_post"][1]["sample_SD_square_sum_candidate_sets_after_parity"]==[[]]
    assert integer["MoCA_post"][1]["population_SD_square_sum_candidate_sets_after_parity"]==[[]]
    assert sum(bool(v["example_0_to_30_sample_score_histogram"]) for rr in integer.values() for v in rr if v["integer_sums"])==1
    assert not integer["MoCA_post"][0]["all_compatible_smaller_or_equal_integer_n"]
    first_n=next(i for i in range(1,250) if mean_candidates(i,25.01))
    halves=mean_candidates(n,25.01,F(1,2))
    assert first_n==67 and halves==[2001]
    values={}
    for label,(a,b) in rows.items():
        p,w=t_for(a,b,n,nn)
        assert printed(p,3)==printed(x["printed_t"][label],3)
        values[label]={"printed":x["printed_t"][label],"pooled_from_printed_values":rn(p),"Welch_from_printed_values":rn(w)}
    responders=[i for i in range(nn+1) if printed(F(i*100,nn),2)==printed(x["control_rounded_response_percent"],2)]
    assert responders==[27]
    assert m["full_adherent_n"]+m["full_nonadherent_n"]==54
    assert m["mild_adherent_n"]+m["mild_nonadherent_n"]==17
    assert all(v[1]<0<v[2] for v in m["full_adjusted_secondary_beta_ci"].values())
    assert c["osa_no_surgery"]+c["osa_surgery"]==125417
    assert s["MoCA_6m"][1]<0<s["MoCA_6m"][2]
    return {"score_integer_checks":integer,"MoCA_25_01_first_any_integer_n":first_n,
            "MoCA_25_01_example_if_individual_half_points_allowed_mean":rn(F(halves[0],2*n)),
            "t_statistic_replay":values,
            "Memories_1_adjusted_secondary_CI_crossing_zero":list(m["full_adjusted_secondary_beta_ci"]),
            "published_Cpap_responder_percentage_check":rn(F(sum(x["cpap_responder_component_counts"])*100,n)),
            "control_rounded_71_05_unique_count_at_n38":responders,
            "cho_2018_direct_contrast_assuming_same_Wald_summaries":cho_bound(c)}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    base=Path(__file__).resolve().parent
    out=json.dumps(audit(json.loads((base/"inputs.json").read_text())),ensure_ascii=False,sort_keys=True,indent=2)+"\n"
    if a.check:
        assert (base/"results.json").read_text()==out
        print("Reproduction matches results.json")
    else:
        print(out,end="")
