#!/usr/bin/env python3
"""Verify citation roles, count feasibility and Pearson bounds, offline."""
import json, math, itertools
from pathlib import Path
from fractions import Fraction
I=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
def r(x):
    return None if x is None else round(float(x),10)
def rr(xs):
    return [r(x) for x in xs]
def intersects(x,y):
    return max(x[0],y[0]) <= min(x[1],y[1]) + 1e-12
def band(x,half):
    return x-half,x+half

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
def pr(rho,n):
    if abs(rho)>=1:
        return 0. if abs(rho)==1 else None
    return pt(abs(rho)*math.sqrt((n-2)/(1-rho*rho)),n-2)


def frac_rate_matches(printed,n):
    q=Fraction(printed)
    digits=len(printed.split(".")[-1]) if "." in printed else 0
    h=Fraction(1,2*10**digits)
    return [k for k in range(n+1) if q-h <= Fraction(100*k,n) <= q+h]

def counts_on_source_endpoints():
    out=[]
    for x in I["source_endpoints"]:
        if x["n"] is None:
            continue
        ks=[frac_rate_matches(p,n) for p,n in zip(x["numerical"],x["n"])]
        out.append({"source":x["id"],"field":x["field"],"n_if_complete":x["n"],"printed_percent":x["numerical"],
                    "evidence_level":x["source_role"],"integer_numerators":ks,"exact_percent":[[r(100*k/n) for k in row] for row,n in zip(ks,x["n"])]})
    return out


def check_OS05_table():
    A=I["OS05_Table2"]; out=[]
    for nm, cut, *v in A["rows"]:
        for tag,n,st in [("all",A["methods_abstract_counts"],v[:3]),("MMSE_gt27",A["MMSE_gt27_counts"],v[3:])]:
            if st[0] is None:
                continue
            t,f=frac_rate_matches(str(st[0]),n[0]),frac_rate_matches(str(st[1]),n[1])
            a=frac_rate_matches(str(st[2]),sum(n))
            cs=[(x,y) for x in t for y in f if x+y in a]
            out.append({"tag":tag,"name":nm,"cutoff":cut,"paper_rates":st,"n_if_complete":n,"integer_case_control_successes_matching_all_three":cs})
    return out

def compare_claims():
    def nums(row):
        return None if row is None else tuple(Fraction(y) for y in row)
    matches=[]
    for y in I["published_guideline_claims"]:
        d=dict(y)
        pair=nums(y["numbers"])
        if pair is not None:
            candidates=[(x["id"],x["field"],x["source_role"]) for x in I["source_endpoints"] if pair==nums(x["numerical"])]
            attached=[(x["field"],x["numerical"]) for x in I["source_endpoints"] if x["id"]==y["ref_id"]]
            d["candidate_rows_by_exact_pair"]=candidates
            d["attached_reference_printed_pairs_in_audit"]=attached
            d["same_pair_in_attached_reference_rows"]=None if y["ref_id"] is None else any(pair==nums(row) for _,row in attached)
        elif y["edition"]==2024:
            H=I["instrument_roles"]["Hsieh2007_Smith_SDMT"]
            G=I["instrument_roles"]["Galvin2020_NSCT"]
            d["identical_direction_and_range"]=all(H[k]==G[k] for k in ("digit_min","digit_max","directions","ceiling"))
            d["shared_duration_s"]=H["duration_s"] if H["duration_s"]==G["duration_s"] else None
        matches.append(d)
    return matches

def pk_reported_cluster_scenarios():
    d=I["PK14_narrative"]
    G=d["clusters"]
    low=d["low_performance_cluster"]
    n=sum(map(sum,G))
    out=[]
    for eq, printed in zip(d["endpoint_positive_indices"],d["printed_percentages"]):
        ic=[sum(row[c] for c in eq) for row in G]
        t=sum(ic[i] for i in low)
        f=sum(ic)-t
        p=sum(sum(G[i]) for i in low)-t
        k=n-t-f-p
        # Conditional cluster reconstruction: surviving low-performance cluster
        # is the positive call. Other cognitive categories or healthy-only
        # comparison are shown separately, not inferred to be the actual rows.
        healthy=sum(x[0] for x in G)
        healthy_tn=healthy-sum(G[i][0] for i in low)
        out.append({"target_labels":[d["categories"][i] for i in eq],"reported_cluster_sizes":[sum(x) for x in G],
                    "all_other_categories_as_negative":{"aggregate_TP_FN_TN_FP":[t,f,k,p],"rates_percent":[r(100*t/(t+f)),r(100*k/(k+p))],
                    "fits_printed_whole_percent":[t in frac_rate_matches(str(printed[0]),t+f), k in frac_rate_matches(str(printed[1]),k+p)]},
                    "healthy_only_comparison":{"negative_count":healthy,"true_negative_count":healthy_tn,"specificity_percent":r(100*healthy_tn/healthy)},
                    "printed_pairs":printed})
    return out

def integer_compatible(n,m,s,K):
    # Necessary aggregate moments for a rounded mean/ordinary sample SD.
    # Range constraints, discrete square/sum parity, no simulated participant rows.
    H=Fraction(1,200)
    Slo=math.ceil((m-H)*n); Shi=math.floor((m+H)*n)
    opts=[]
    for S in range(max(Slo,0),min(Shi,n*K)+1):
        x,b=divmod(S,n)
        Qlo=(n-b)*x*x+b*(x+1)**2
        t,u=divmod(S,K)
        Qhi=t*K*K+u*u
        f=Fraction(S*S,n)
        lo=max(Qlo,math.ceil(f+(n-1)*(s-H)**2))
        hi=min(Qhi,math.floor(f+(n-1)*(s+H)**2))
        if lo+(S-lo)%2 <= hi:
            opts.append(S)
    return list(range(Slo,Shi+1)) if Shi>=Slo else [],opts

def h_r_bounds():
    H=I["Hsieh07"]; N=H["paper_N"]
    h=.005
    rho=abs(H["lowest_reported_age_r"])
    strong=rho+h; weak=rho-h
    pmin=pr(strong,N); pmax_at_n=pr(weak,N)
    low=3; hi=20000
    while low<hi:
        mid=(low+hi)//2
        if pr(strong,mid)/2 >= H["alpha"]: low=mid+1
        else: hi=mid
    least_one=low
    low=3; hi=20000
    while low<hi:
        mid=(low+hi)//2
        if pr(strong,mid) >= H["alpha"]: low=mid+1
        else: hi=mid
    K=I["instrument_roles"]["Hsieh2007_Smith_SDMT"]["ceiling"]
    ss=[]
    for x in H["sdmt_descriptives"]:
        m=Fraction(x["mean"]); s=Fraction(x["sd"])
        n=x["n_established"]; nhtml=H["young_Table1_HTML_token_in_M_column"]
        if n:
            means,moments=integer_compatible(n,m,s,K)
            ss.append({"stratum":x["stratum"],"n_labeled":n,"compatible_integer_sums_by_mean":means,"compatible_necessary_moment_sums":moments})
        else:
            xN,yN=integer_compatible(nhtml,m,s,K)
            ss.append({"stratum":x["stratum"],"n_hypothesis_not_a_paper_n_label":nhtml,"conditioned_sum_interval":rr([(m-Fraction(1,200))*nhtml,(m+Fraction(1,200))*nhtml]),"compatible_integer_sums_by_mean":xN,"compatible_necessary_moment_sums":yN})
    both=[n for n in range(2,H["age_group_nominal_n"][0]+1) if all(integer_compatible(n,Fraction(x["mean"]),Fraction(x["sd"]),K)[1] for x in H["sdmt_descriptives"][:2])]
    return {"age_group_n_sum":sum(H["age_group_nominal_n"]),"max_n":N,"stated_alpha":H["alpha"],
            "smallest_printed_age_correlation_domain":H["age_r_domain"],"smallest_printed_age_r":H["lowest_reported_age_r"],
            "abs_r_rounding_bounds":rr([weak,strong]),"full_n_at_printed_r_two_sided_p":r(pr(rho,N)),
            "p_two_sided_at_max_n_and_rounding_bounds":rr([pmin,pmax_at_n]),"absolute_min_two_sided_p_with_n_at_most_max":r(pmin),"absolute_min_one_sided_p_with_n_at_most_max":r(pmin/2),
            "min_n_to_pass_p_01_if_abs_r_at_upper_endpoint_two_sided":low,"min_n_to_pass_p_01_if_abs_r_at_upper_endpoint_one_sided":least_one,
            "sdmt_mean_and_sd_checks":ss,"possible_common_young_n_under_published_integer_score_and_sample_SD":both}
def main():
    res={"guideline_edges":compare_claims(),"rounded_rates":counts_on_source_endpoints(),
         "WTMT_text_aggregate_controls":pk_reported_cluster_scenarios(),"Hsieh2007":h_r_bounds(),"O_Sullivan_table2":check_OS05_table()}
    assert [x["same_pair_in_attached_reference_rows"] for x in res["guideline_edges"] if x["edition"]==2022]==[None,False,False]
    assert not res["guideline_edges"][-1]["identical_direction_and_range"]
    assert res["WTMT_text_aggregate_controls"][0]["all_other_categories_as_negative"]["fits_printed_whole_percent"]==[True,True]
    assert res["Hsieh2007"]["absolute_min_one_sided_p_with_n_at_most_max"]>.05
    assert all(bool(x["compatible_necessary_moment_sums"])==(j>=2) for j,x in enumerate(res["Hsieh2007"]["sdmt_mean_and_sd_checks"]))
    assert len(res['O_Sullivan_table2'])==15 and all(len(x['integer_case_control_successes_matching_all_three'])==1 for x in res['O_Sullivan_table2'])
    print(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2))
if __name__=="__main__":
    main()
