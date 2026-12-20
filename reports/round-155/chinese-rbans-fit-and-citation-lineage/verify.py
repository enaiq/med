#!/usr/bin/env python3
"""Offline arithmetic of publicly printed cohort summaries and fit metrics."""
import json
from decimal import Decimal as X, localcontext
from fractions import Fraction as Q
from math import ceil, floor, sqrt, exp, lgamma, sin, cos, asin, pi, log
from pathlib import Path

data=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def qb(s):
    radius=Q(1,2*10**len(s.partition(".")[2]))
    return Q(s)-radius,Q(s)+radius

def xb(s):
    a,b=qb(s)
    return X(a.numerator)/X(a.denominator),X(b.numerator)/X(b.denominator)

def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def pearson_one_tail(r,n):
    # t=sqrt(df)*tan(theta), theta=asin(abs(r)); integrate the t-density right tail in theta.
    df=n-2
    lo=asin(abs(float(r)))
    high=pi/2
    count=8192
    h=(high-lo)/count
    f=lambda i:cos(lo+i*h)**(df-1)
    integral=(f(0)+f(count)+4*sum(f(i) for i in range(1,count,2))+2*sum(f(i) for i in range(2,count,2)))*h/3
    return integral*exp(lgamma((df+1)/2)-lgamma(df/2)-log(pi)/2)

def fmt(x,digits=9):
    return round(float(x),digits)

def arr(x,digits=9):
    return [fmt(a,digits) for a in x]

def rmsea(a):
    n=a["n"]
    v=Q(a["chi_square_df"])
    a0,a1=qb(a["chi_square_df"])
    r0,r1=qb(a["rmsea"])
    implied=[1+(a0-1)/r1**2,1+(a1-1)/r0**2]
    return {"n":n,"point_n_minus_1":sqrt(float((v-1)/(n-1))),
            "point_n":sqrt(float((v-1)/n)),
            "rounded_range_n_minus_1":[sqrt(float((a0-1)/(n-1))),sqrt(float((a1-1)/(n-1)))],
            "rounded_min_n":sqrt(float((a0-1)/n)),
            "printed_interval":arr([r0,r1]),
            "effective_n_continuous_if_n_minus_one_def":arr(implied),
            "effective_n_integers_if_n_minus_one_def":[ceil(implied[0]),floor(implied[1])]}

def cfi(a,tname):
    c0,c1=qb(a["cfi"])
    t0,t1=qb(a[tname])
    assert c1<1 and t1<1
    p=[(1-c1)/(1-t0),(1-c0)/(1-t1)]
    return {"cfi_interval":arr([c0,c1]),"tli_interval":arr([t0,t1]),
            "df_target_over_df_baseline_if_same_standard_inputs":arr(p),
            "df_ratio_box_intersects_0_to_1":overlap(p,[Q(0),Q(1)])}

def lpa(mdd):
    n=mdd["n_cases"]
    nmax=n+mdd["n_control"]
    assert sum(mdd["class_counts"])==n
    with localcontext() as ctx:
        ctx.prec=48
        log_n=X(n).ln()
        log_adj=(X(n+2)/24).ln()
        adj=log_n-log_adj
        out={}
        for k,(A,B,C) in mdd["criterion_cells"].items():
            ab,bb,cb=[xb(a) for a in [A,B,C]]
            d=[bb[0]-cb[1],bb[1]-cb[0]]
            ps=list(range(ceil(d[0]/adj),floor(d[1]/adj)+1))
            assert len(ps)==1
            p=ps[0]
            b_shift=p*(log_n-2)
            c_shift=p*(log_adj-2)
            from_b=[q-b_shift for q in bb]
            from_c=[q-c_shift for q in cb]
            both=[max(from_b[0],from_c[0]),min(from_b[1],from_c[1])]
            assert both[0]<=both[1]
            out[k]={"p_candidate":p,"printed_aic_box":arr(ab),
                    "two_bic_based_aic_box":arr(both),"aic_compatible":overlap(ab,both),
                    "aic_point_from_bic":fmt(X(B)-b_shift),
                    "aic_point_from_adjusted_bic":fmt(X(C)-c_shift),
                    "bic_minus_adj_bic_printed":fmt(X(B)-X(C)),
                    "bic_minus_adj_bic_recomputed":fmt(p*adj)}
        A,B,C=mdd["criterion_cells"]["2"]
        ab,bb,cb=[xb(a) for a in [A,B,C]]
        minimum_p=ceil((bb[0]-ab[1])/(X(nmax).ln()-2))
        # For any n>=1, 24*n/(n+2)>=8. This bound grants all study arms and any integer p.
        lower=minimum_p*X(8).ln()
        upper=bb[1]-cb[0]
        assert lower>upper
        assert [k for k,y in out.items() if y["aic_compatible"]] == ["3","4","5"]
        assert [y["p_candidate"] for y in out.values()]==[16,22,28,34]
        return {"common_n":n,"rows":out,"n_upper_bound_sensitivity":{"n_max":nmax,"p_min_from_BIC_minus_AIC":minimum_p,
             "BIC_minus_adjusted_BIC_min":fmt(lower),"printed_BIC_minus_adjusted_BIC_max":fmt(upper)}}

def moment_groups(ng,means,sd):
    n=sum(ng); k=len(ng); qmeans=list(map(Q,means)); qsd=list(map(Q,sd))
    mi=[qb(m) for m in means]; si=[qb(s) for s in sd]
    m=sum(p*v for p,v in zip(ng,qmeans))/n
    mb=[sum(p*v[j] for p,v in zip(ng,mi))/n for j in (0,1)]
    b=sum(p*(v-m)**2 for p,v in zip(ng,qmeans))
    bw=[Q(0),Q(0)]
    for i in range(k):
        for j in range(i+1,k):
            a,c=mi[i];d,e=mi[j]
            lo,hi=a-e,c-d
            mn=Q(0) if lo<=0<=hi else min(abs(lo),abs(hi))
            mx=max(abs(lo),abs(hi))
            factor=Q(ng[i]*ng[j],n)
            bw[0]+=factor*mn**2; bw[1]+=factor*mx**2
    w=sum((p-1)*v*v for p,v in zip(ng,qsd))
    ww=[sum((p-1)*v[j]**2 for p,v in zip(ng,si)) for j in (0,1)]
    df_w=n-k;df_b=k-1
    return {"n":n,"mean":fmt(m),"mean_box":arr(mb),"within_ss":fmt(w),"between_ss":fmt(b),
            "within_ss_box":arr(ww),"between_ss_box":arr(bw),"f_if_sd":fmt((b/df_b)/(w/df_w)),
            "f_if_sd_width":[fmt((bw[0]/df_b)/(ww[1]/df_w)),fmt((bw[1]/df_b)/(ww[0]/df_w))],
            "sd_if_total_under_group_sd":sqrt(float((b+w)/(n-1)))}

def urban(a):
    q=a["partitions"]["age"]; n=a["n"]
    assert sum(q["n"])==n
    mm=moment_groups(q["n"],q["mmse_mean"],q["mmse_parenthesis"])
    rb=moment_groups(q["n"],q["rbans_mean"],q["rbans_parenthesis"])
    ctrl=a["partitions"]["sex"]
    gender=moment_groups(ctrl["n"],ctrl["rbans_mean"],ctrl["rbans_parenthesis"])
    stated=q["mmse_f"]
    b=mm["between_ss"];df_b=len(q["n"])-1;df_w=n-len(q["n"])
    mse=b/df_b/float(stated)
    se=[sqrt(mse/i) for i in q["n"]]
    se_match=[float(qb(x)[0])<=v<=float(qb(x)[1]) for x,v in zip(q["mmse_parenthesis"],se)]
    recomposed=sqrt((b+mse*df_w)/(n-1))
    eta=float(stated)*df_b/(float(stated)*df_b+df_w)
    assert all(se_match) and overlap([recomposed]*2,arr(qb(a["overall"]["mmse_sd"])))
    assert overlap([eta]*2,arr(qb(q["mmse_eta_sq"])))
    rmean=arr(qb(a["overall"]["rbans_mean"]))
    rF=arr(qb(q["rbans_f"]))
    assert not overlap(rb["mean_box"],rmean) and not overlap(rb["f_if_sd_width"],rF)
    assert overlap(gender["mean_box"],rmean)
    assert overlap([rb["sd_if_total_under_group_sd"]]*2,arr(qb(a["overall"]["rbans_sd"])))
    return {"mmse_age_assuming_parentheses_sd":mm,
            "mmse_age_common_mse_sourced_from_printed_f_candidate":{"mse":fmt(mse),"group_se":arr(se),
             "all_rounded_compatible":all(se_match),"recomposed_total_sd":fmt(recomposed),"eta":fmt(eta)},
            "rbans_age_assuming_parentheses_sd":rb,"rbans_total_mean_printed_box":rmean,
            "rbans_age_f_printed_box":rF,"rbans_sex_partition_positive_control":gender}

def main():
    bj=data["beijing08"];sh=data["shanghai11"];n=bj["n_criterion"]
    published_min,published_max=map(Q,bj["criterion_r_range"])
    a,b=qb(bj["criterion_r_range"][0])
    tails=[(pearson_one_tail(b,i),i) for i in range(3,n+1)]
    pbound,n_at_bound=min(tails)
    assert n_at_bound==97 and pbound>float(bj["criterion_p_upper"])
    min_one=next(i for i in range(n+1,400) if pearson_one_tail(b,i)<.01)
    min_two=next(i for i in range(n+1,400) if 2*pearson_one_tail(b,i)<.01)
    rp=rmsea(bj)
    cp=cfi(bj,"nnfi")
    assert rp["rounded_range_n_minus_1"][0]>rp["printed_interval"][1]
    assert rp["rounded_min_n"]>rp["printed_interval"][1]
    assert not cp["df_ratio_box_intersects_0_to_1"]
    dial=data["dialysis25"]
    d=rmsea(dial)
    z=cfi(dial,"tli")
    assert overlap([d["point_n_minus_1"]]*2,d["printed_interval"]) and z["df_ratio_box_intersects_0_to_1"]
    y=sh["mmse_pearson"]
    out={"beijing_criterion":{"best_tail_n_maximizing_r":n_at_bound,"r_rounding_interval":arr([a,b]),
         "one_tail_lower_bound":pbound,"two_tail_lower_bound":2*pbound,
         "p_two_tailed_at_printed_min":2*pearson_one_tail(published_min,n),
         "p_two_tailed_at_printed_max_positive_control":2*pearson_one_tail(published_max,n),
         "min_n_for_one_tail_lt_p01_at_r215":min_one,
         "min_n_for_two_tail_lt_p01_at_r215":min_two,
         "retest_lower_print_r_at_n41_p_two_tailed":2*pearson_one_tail(Q(bj["retest_r_range"][0]),bj["n_retest"])},
         "beijing_cfa":{"rmsea":rp,"cfi_vs_nnfi":cp},
         "shanghai_public_pearson_positive_control":{"n":sh["n"],"r":y,
            "p_two_tailed":2*pearson_one_tail(Q(y),sh["n"])},
         "dialysis_cfa_positive_control":{"rmsea":d,"cfi_vs_tli":z},
         "chinese_gp_lpa":lpa(data["mdd26"]),"urban_community":urban(data["urban21"])}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":main()
