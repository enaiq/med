#!/usr/bin/env python3
"""Recompute pre-specified checks from transcribed publication aggregates (offline)."""
import json
from math import ceil, floor, sqrt, erfc, isfinite
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

I=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))

def rr(*numbers):
    return [round(float(x),10) for x in numbers]

def bin_(s):
    s=str(s)
    x=Q(s)
    h=Q(1,2*10**(len(s.split(".")[1]) if "." in s else 0))
    return (x-h,x+h)

def overlap(w,z):
    return w[0]<=z[1] and z[0]<=w[1]

def possibilities(bounds):
    return range(ceil(bounds[0]),floor(bounds[1])+1)

def counts(n,printed,scale):
    a,b=bin_(printed)
    return [i for i in possibilities((a*n/scale,b*n/scale)) if 0<=i<=n]

def han():
    d=I["Han2012"]; n=d["n"]; time=[]; grids=[]; total_rate=[]
    for j,name in enumerate(d["labels"]):
        a,b,c=[Q(d["means"][i][j]) for i in (0,3,4)]
        t0,t1=bin_(d["means"][0][j]); p0,p1=bin_(d["means"][3][j]); q0,q1=bin_(d["means"][4][j])
        window=(t0-p1-q1,t1-p0-q0)
        time.append({"category":name,"printed_total":float(a),"printed_two_parts":rr(b,c),
                     "printed_total_minus_parts":float(a-b-c),
                     "difference_compatible_interval":rr(*window),
                     "zero_within_interval":window[0]<=0<=window[1]})
    for i,k in enumerate(d["metrics"]):
        for j,cat in enumerate(d["labels"]):
            m=d["means"][i][j]; w=[x*n for x in bin_(m)]
            gs=list(possibilities(w))
            sd0,sd1=bin_(d["sds"][i][j])
            sq=[t for t in gs if any((z-t)%2==0 for z in possibilities((Q(t*t,n)+(n-1)*sd0*sd0,Q(t*t,n)+(n-1)*sd1*sd1)))]
            grids.append({"category":cat,"metric":k,"sum_rounding_bounds":rr(*w),
                          "integer_sums":gs,"sum_candidates_with_sample_sd_integral_second_moment":sq})
            se=d["table2_se"][j][i]; sp=d["table2_sp"][j][i]
            se_display=str(se) if "." in se else se+".00"
            sp_display=str(sp) if "." in sp else sp+".00"
            total_rate.append({"metric":k,"category":cat,
                "Se_compatible_n16_count":counts(d["n_stroke"],se_display,1),
                "Sp_compatible_n42_count":counts(n,sp_display,1)})
    pn=d["n_stroke"]; sn=d["any_low_stroke"]; tn=n-d["any_low_healthy"]
    rates=(Q(sn,pn),Q(tn,n),Q(sn+tn,n+pn))
    return {"time_partition":time,"integer_checks_at_n42":grids,
            "all_30_table2_rates_have_single_integer_counts":all(len(x["Se_compatible_n16_count"])==len(x["Sp_compatible_n42_count"])==1 for x in total_rate),
            "table2_rate_checks":total_rate,"any_flag_support":rr(*rates),
            "any_flag_from_published_counts_matches_all_three":all(lo<=v<=hi for v,(lo,hi) in zip(rates,map(bin_,d["printed_overall"])))}

def pooled_bounds(rows, column, all_):
    ns=[r[1] for r in rows]; N=sum(ns)
    x=[r[column+2][0] for r in rows]; s=[r[column+2][1] for r in rows]
    m=[Q(g) for g in x]; sd=[Q(g) for g in s]; mx=[bin_(i) for i in x]; sx=[bin_(i) for i in s]
    wm=lambda a:sum(w*g for w,g in zip(ns,a))/N
    pm=wm(m); cm=[wm([i[j] for i in mx]) for j in (0,1)]; ms=[]
    ws=sum((w-1)*g*g for w,g in zip(ns,sd))
    b=sum(w*(g-pm)**2 for w,g in zip(ns,m))
    wlow=sum((w-1)*v[0]**2 for w,v in zip(ns,sx)); whigh=sum((w-1)*v[1]**2 for w,v in zip(ns,sx))
    blow=bhigh=0
    for i,j in combinations(range(len(rows)),2):
        lo,hi=mx[i][0]-mx[j][1],mx[i][1]-mx[j][0]
        a,c=Q(0) if lo<=0<=hi else min(lo*lo,hi*hi),max(lo*lo,hi*hi)
        blow+=Q(ns[i]*ns[j],N)*a
        bhigh+=Q(ns[i]*ns[j],N)*c
    bs=[sqrt((wlow+blow)/(N-1)),sqrt((whigh+bhigh)/(N-1))]
    sdb=bin_(all_[1])
    return {"n_partition_sum":N,
            "pooled_mean":rr(pm)[0],"pooled_mean_interval":rr(*cm),"matches_printed_total_mean_under_rounding":overlap(cm,bin_(all_[0])),
            "pooled_sample_sd":rr(sqrt((ws+b)/(N-1)))[0],"conservative_pooled_sample_sd_interval":rr(*bs),
            "matches_printed_total_sd_under_conservative_rounding":overlap(bs,sdb),
            "printed_total":all_}

def pearson_2by2(m):
    a,b=m[0]; c,d=m[1]; n=a+b+c+d
    return float(Q(n*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d)))

def chuang():
    f=I["ChuangFuh2026"]; pooled={}
    for name in ["healthy_age","healthy_sex","healthy_education","mci_sex"]:
        pooled[name]={c:pooled_bounds(f[name],j,f["mci_total" if name=="mci_sex" else "healthy_total"][j]) for j,c in enumerate(f["columns"])}
    x=pearson_2by2([[r[1] for r in f[name]] for name in ("healthy_sex","mci_sex")])
    n=f["total_healthy"]+f["total_mci"]
    p=erfc(sqrt(x/2)); v=sqrt(x/n)
    _,hi=bin_(f["sex_test_printed"]["statistic"])
    plow=erfc(sqrt(float(hi)/2))
    vhigh=sqrt(float(hi)/n)
    er=Q(f["regression_demographic_centers"]["education"])
    ecb=bin_(f["regression_demographic_centers"]["education"])
    roc=f["fruit_roc"]; se=counts(f["total_mci"],roc["se"],100); sp=counts(f["total_healthy"],roc["sp"],100)
    pr=Q(roc["assumed_prevalence"])
    a=Q(roc["se"])/100
    b=Q(roc["sp"])/100
    pp=lambda a,b:pr*a/(pr*a+(1-pr)*(1-b))
    np=lambda a,b:(1-pr)*b/((1-pr)*b+pr*(1-a))
    ap=Q(se[0],f["total_mci"]); bp=Q(sp[0],f["total_healthy"])
    return {"strata":pooled,"formula_center_education":float(er),
            "center_education_compatible_strata":[j for j,z in pooled.items() if j!="mci_sex" and overlap(z["education"]["pooled_mean_interval"],ecb)],
            "sex_verification":{"pearson_df1":1,"chi2":round(x,10),"p":round(p,10),"cramer_v":round(v,10),
                 "smallest_p_if_chi2_printed_one_rounded_nearest_whole":round(plow,10),"largest_v_if_chi2_printed_one_rounded_nearest_whole":round(vhigh,10)},
            "ROC_positive_control":{"se_count_from_n360":se,"sp_count_from_n245":sp,
                                    "recovered_ppv_npv_using_printed_rates_pct":rr(100*pp(a,b),100*np(a,b)),
                                    "recovered_ppv_npv_using_exact_count_rates_pct":rr(100*pp(ap,bp),100*np(ap,bp)),
                                    "p_reported_ppv_npv_pct":[float(roc["ppv"]),float(roc["npv"])]},
            "partial_eta_square_if_printed_F_and_df":rr(Q(f["fruit_group_f_1_601"][0])/(Q(f["fruit_group_f_1_601"][0])+601))[0]}

def sutin():
    d=I["Sutin2019"]
    conv=lambda triples:[[float(100*(1-Q(p))),float(100*(1-Q(y))),float(100*(1-Q(x)))] for p,x,y in triples]
    a,b,c=d["model3_age_HR_table2"]
    age_gap=bin_(a)[0]-bin_(c)[1]; age_g=sqrt(float(Q(b)*Q(c)))
    n=d["APOE_n_total"]; n1=d["APOE_incident_n_results"]; n0=n-n1
    v0=counts(n0,d["APOE_pct_table1"][0],100)
    v1=counts(n1,d["APOE_pct_table1"][1],100)
    bounds=(Q(v0[0]+v1[0],n),Q(v0[-1]+v1[-1],n))
    return {"relative_hazard_reduction_table2_point_lower_upper_pct":conv(d["fluency_HR_table2"]),
            "relative_hazard_reduction_table3_point_lower_upper_pct":conv(d["fluency_HR_table3"]),
            "age_estimate_excess_above_upper_even_after_rounding":float(age_gap),"age_ci_log_center":rr(age_g)[0],
            "APOE_pooled_if_same_genetic_groups_pct":rr(*(100*z for z in bounds)),
            "APOE_published_total_pct_interval":rr(*bin_(d["APOE_pct_table1"][2])),
            "enumeration_population":d["n_table1"]}

def radanovic():
    r=I["Radanovic2007"]
    role=[]
    for t in ("source_cdr0_to_05","source_cdr0_to_1"):
        w=r[t]; c,p=w["n"]; a,b=w["se"],w["sp"]
        possible_n=[i for i in range(1,p+1) if counts(i,a,100)]
        role.append({"comparison":t,"full_counts_compatible":[counts(p,a,100),counts(c,b,100)],
                     "possible_positive_sample_size_with_closed_rounding_up_to_nominal":possible_n})
    ac=[Q(100*(A[0][0]+A[1][1]),sum(sum(q) for q in A)) for A in r["source_table4_matrices"]]
    se=[Q(100*A[1][1],sum(A[1])) for A in r["source_table4_matrices"]]
    return {"same_cambridge_and_original_numeric_block":r["cambridge_transferred_values"]==r["source_cdr0_to_05"],
            "original_fruit_table3_checks":role,"table4_original_accuracy_recomputed":rr(*ac),
            "table4_printed_accuracy_compatible":[lo<=v<=hi for v,(lo,hi) in zip(ac,map(bin_,r["source_table4_accuracy"]))],
            "table4_printed_case_accuracy_compatible":[lo<=v<=hi for v,(lo,hi) in zip(se,map(bin_,r["source_table4_case_correct"]))]}

def guo():
    d=I["Guo2007"]; a,b=d["conventional_pair"]; a2,b2=d["non_zodiac_pair"]
    c,c2=counts(d["n_AD"],a,100),counts(d["n_AD"],a2,100)
    d1,d2=counts(d["n_cont"],b,100),counts(d["n_cont"],b2,100)
    return {"possible_case_count_conventional":c,"possible_case_count_no_zodiac":c2,
            "possible_control_correct_count_bounds_conventional":[d1[0],d1[-1]],
            "possible_control_correct_count_bounds_no_zodiac":[d2[0],d2[-1]],
            "case_counts_delta_min_max":[min(c2)-max(c),max(c2)-min(c)]}

if __name__=="__main__":
    x={"Han2012":han(),"ChuangFuh2026":chuang(),"Sutin2019":sutin(),"Guo2007":guo(),"Radanovic2007":radanovic()}
    assert [v["zero_within_interval"] for v in x["Han2012"]["time_partition"]]==[False,False,True,False,True]
    assert x["Han2012"]["all_30_table2_rates_have_single_integer_counts"] and x["Han2012"]["any_flag_from_published_counts_matches_all_three"]
    cc=x["ChuangFuh2026"]["strata"]
    assert all(not cc[k]["education"]["matches_printed_total_mean_under_rounding"] and not cc[k]["education"]["matches_printed_total_sd_under_conservative_rounding"] for k in ("healthy_age","healthy_sex"))
    assert all(cc[k]["age"]["matches_printed_total_mean_under_rounding"] and cc[k]["age"]["matches_printed_total_sd_under_conservative_rounding"] for k in ("healthy_age","healthy_sex"))
    assert x["Sutin2019"]["relative_hazard_reduction_table2_point_lower_upper_pct"][0][0]==40
    print(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2))
