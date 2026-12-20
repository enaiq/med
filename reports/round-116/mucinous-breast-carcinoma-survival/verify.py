#!/usr/bin/env python3
"""Offline audit of published mucinous-breast-carcinoma aggregate summaries."""
import json
from math import ceil, erfc, exp, lgamma, log, pi, sqrt

Z95=1.959963984540054

def student_two_sided(t,df):
    # Composite Simpson integration for the small published t values checked here.
    chunks=4096
    c=exp(lgamma((df+1)/2)-lgamma(df/2))/sqrt(df*pi)
    x=abs(t)
    h=x/chunks
    values=[c*(1+(h*i)**2/df)**(-(df+1)/2) for i in range(chunks+1)]
    auc=h*(values[0]+values[-1]+4*sum(values[1:-1:2])+2*sum(values[2:-1:2]))/3
    return 1-2*auc

def counts_pearson(r,s):
    assert len(r)==len(s)
    totals=[a+b for a,b in zip(r,s)]
    a=sum(r); b=sum(s); n=a+b
    v=sum((x-m*a/n)**2/(m*a/n)+(y-m*b/n)**2/(m*b/n) for x,y,m in zip(r,s,totals))
    df=len(r)-1
    if df==1: p=erfc(sqrt(v/2))
    elif df==4: p=exp(-v/2)*(1+v/2)
    else: raise ValueError("Unsupported degrees of freedom")
    return {"df":df,"cells":[r,s],"pearson_chi2":round(v,12),"p":round(p,12)}

def ci_wald(hr,lo,hi,hr_half,lo_half,hi_half):
    se=log(hi/lo)/(2*Z95)
    smallest=log((hi-hi_half)/(lo+lo_half))/(2*Z95)
    largest=log((hi+hi_half)/(lo-lo_half))/(2*Z95)
    betas=sorted((abs(log(hr-hr_half)),abs(log(hr+hr_half))))
    if hr-hr_half<=1<=hr+hr_half: betas[0]=0
    return {"printed_hr":hr,"lower":lo,"upper":hi,"se_nominal":round(se,12),
            "se_outer_max":round(largest,12),
            "wald_p_nominal":round(erfc(abs(log(hr))/(sqrt(2)*se)),12),
            "wald_p_min_in_outer_rounding_envelope":round(erfc(betas[1]/(sqrt(2)*smallest)),12),
            "wald_p_max_in_outer_rounding_envelope":round(erfc(betas[0]/(sqrt(2)*largest)),12)}

def lin2022():
    n,m=100,100
    s1,s2=12.6,15.6
    x=s1*s1/n
    y=s2*s2/m
    t=2.6/sqrt(x+y)
    dfw=(x+y)**2/(x*x/(n-1)+y*y/(m-1))
    pooled=student_two_sided(t,n+m-2)
    welch=student_two_sided(t,dfw)
    assert round(t,3)==1.297 and .19<pooled<.20 and .19<welch<.20
    div=counts_pearson([54,13,12,8,13],[43,9,7,19,22])
    surg=counts_pearson([48,21,7,15,9],[32,15,9,40,4])
    assert round(div["pearson_chi2"],3)==10.086 and round(surg["pearson_chi2"],3)==17.737
    D=12
    d=2
    floor_ordinary=2/sqrt(D)
    floor_score=1/sqrt(d*(D-d)/D)
    rows=(
     ("subtype_unadjusted",.32,.14,.75,.008),
     ("subtype_adjusted",.26,.10,.63,.003),
     ("stage_II_unadjusted",1.80,.66,4.92,.252),
     ("hist_grade_2_unadjusted",.42,.16,1.10,.078)
    )
    intervals={}
    for k,hr,lo,hi,p in rows:
        q=ci_wald(hr,lo,hi,.005,.005,.005)
        assert q["se_outer_max"] < floor_ordinary
        intervals[k]={**q,"printed_p":p,
            "minimum_deaths_from_binary_max_information_with_rounded_ci":ceil(4/q["se_outer_max"]**2)}
    return {"original_group_sizes":[100,100],"reported_lost":[3,11],"followed":186,
            "reported_OS_deaths":[d,D-d],"ordinary_binary_SE_min_D12":round(floor_ordinary,12),
            "ordinary_binary_finite_Cox_score_SE_min_D12_and_d2":round(floor_score,12),
            "table4_examples":intervals,
            "table2_age_means":[50.5,47.9],"table2_age_sds":[s1,s2],"printed_t":1.297,"printed_p":"<0.001",
            "age_t":round(t,12),"pooled_two_sided_p":round(pooled,12),
            "welch_df":round(dfw,12),"welch_two_sided_p":round(welch,12),
            "positive_controls":{"molecular_category":div,"operation_category":surg}}

def pan2016():
    candidate=[
      ("chemotherapy",.420,.070,2.517,.082,"age at diagnosis"),
      ("radiotherapy",1.051,.095,11.576,.070,"surgery"),
      ("anti_HER2",.078,.004,1.629,.466,"tumor size"),
      ("endocrine",8.401,.402,175.734,.218,"lymph node status")
    ]
    natural=[
      ("age at diagnosis",.258,.056,1.186,.082),
      ("tumor size",.358,.023,5.662,.466),
      ("lymph node status",5.666,.358,89.609,.218),
      ("TNM",2.546,.083,78.191,.593),
      ("Ki67",58.722,1.889,1825.766,.020),
      ("surgery",.077,.005,1.227,.070)]
    checks={}
    for k,hr,lo,hi,p in natural:
        q=ci_wald(hr,lo,hi,.0005,.0005,.0005)
        checks[k]={**q,"printed_p":p}
        lo_p,hi_p=q["wald_p_min_in_outer_rounding_envelope"],q["wald_p_max_in_outer_rounding_envelope"]
        assert p-.0005 <=hi_p and lo_p<=p+.0005
    rows={}
    for k,hr,lo,hi,p,match in candidate:
        q=ci_wald(hr,lo,hi,.0005,.0005,.0005)
        lo_p,hi_p=q["wald_p_min_in_outer_rounding_envelope"],q["wald_p_max_in_outer_rounding_envelope"]
        assert p+.0005<lo_p or hi_p<p-.0005
        assert p==checks[match]["printed_p"]
        rows[k]={**q,"printed_p":p,"other_table5_row_with_identical_printed_p":match}
    assert 244-28-19==117+80==197
    return {"selection":{"ascertained":244,"focal_excluded":28,"followup_excluded":19,
                         "analyzed":197,"pure_mixed":[117,80],"published_OS_deaths":[1,1],
                         "published_DFS_recurrence_or_metastasis":[11,7]},
            "table5_pure_DFS_wald_compatible_controls":checks,
            "table5_four_DFS_rows":rows,
            "table6_mixed_DFS_TNM_as_printed":{"HR":3154,"lower":.032,"upper":3126,"p":.170,
                                                "point_minus_upper":3154-3126}}

def gao2023():
    D,d=8,1
    score_bound=1/sqrt(d*(D-d)/D)
    q=ci_wald(8.13,1.00,66.17,.005,.005,.005)
    assert q["se_outer_max"]>=score_bound and q["se_nominal"]>=score_bound
    assert 76+63==139
    return {"pure_mixed":[76,63],"observed_deaths_pure_mixed":[d,D-d],
            "minimum_SE_with_ordinary_finite_cox_score":round(score_bound,12),
            "published_unadjusted_subtype_interval":q,
            "adjusted_N3_HR":9.78,"adjusted_N3_interval":[.98,97.90],"adjusted_N3_p":.052}

def main():
    kin={"Lin_2022":lin2022(),"Pan_2016":pan2016(),"Gao_2023":gao2023(),
         "Xuzhou_2019_group_label_control":{"total":88,"pure_mixed":[64,24],
            "chinese_comparator_subject":["mixed","pure"],"english_comparator_subject":["mixed","mixed"]}}
    print(json.dumps(kin,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))
if __name__=="__main__": main()
