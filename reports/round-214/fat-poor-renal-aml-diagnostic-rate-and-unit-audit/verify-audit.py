"""Reproduce the audit from public group aggregates (Python 3 stdlib)."""
import json
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def rounded_band(text):
    d=len(text.partition(".")[2])
    half=F(1,2*10**d)
    return F(text)-half,F(text)+half

def fraction_hits(text,n):
    lo,hi=rounded_band(text)
    return [k for k in range(n+1) if lo<=100*F(k,n)<=hi]

def pearson(a,b,c,d):
    stat=F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))
    return float(stat),erfc(sqrt(float(stat)/2))

def fisher(a,b,c,d):
    m,n1,n=a+c,a+b,a+b+c+d
    def w(x):
        return F(comb(m,x)*comb(n-m,n1-x),comb(n,n1))
    p0=w(a)
    return float(sum(w(x) for x in range(max(0,n1-(n-m)),min(n1,m)+1) if w(x)<=p0))

def stats(table):
    t,p=pearson(*table)
    return {"chi2":t,"p":p,"two_sided_Fisher_probability_order":fisher(*table)}

def chen(a):
    r,m=a["cohort"]["RCC"],a["cohort"]["fpAML"]
    totals=a["summary"]
    t=a["table1"]
    case_r,case_m=t["RCC"],t["fpAML"]
    printed=[case_r["male"],case_r["female"],case_m["male"],case_m["female"]]
    male,female=totals["male"],totals["female"]
    lo,hi=map(float,rounded_band(t["sex_p"]))
    hits=[]
    for first_male in range(max(0,male-m),min(male,r)+1):
        q=[first_male,r-first_male,male-first_male,m-male+first_male]
        _,pv=pearson(*q)
        if lo<=pv<=hi:
            hits.append({"RCC_male_female_and_fpAML_male_female":q,**stats(q)})
    assert len(hits)==1 and hits[0]["RCC_male_female_and_fpAML_male_female"]==[57,30,12,8]
    means=[float(case_r["age_mean"]),float(case_m["age_mean"])]
    deviations=[float(case_r["age_sd"]),float(case_m["age_sd"])]
    grand=(r*means[0]+m*means[1])/(r+m)
    std=sqrt(sum((n-1)*sd**2+n*(mu-grand)**2 for n,sd,mu in zip((r,m),deviations,means))/(r+m-1))
    assert round(grand,1)==float(totals["age_mean"]) and round(std,1)==float(totals["age_sd"])
    assert case_r["left"]+case_m["left"]==totals["side_left"]
    assert case_r["right"]+case_m["right"]==totals["side_right"]
    rocs={k:{"Se_n20":fraction_hits(z["Se"],m),"Sp_n87":fraction_hits(z["Sp"],r)} for k,z in a["roc_abstract"].items()}
    assert rocs=={"BMI":{"Se_n20":[15],"Sp_n87":[59]},"HDL":{"Se_n20":[14],"Sp_n87":[]},"SHR":{"Se_n20":[13],"Sp_n87":[55]}}
    hd=[(k,n) for n in range(1,r+1) for k in fraction_hits(a["roc_abstract"]["HDL"]["Sp"],n)]
    assert hd==[(23,32),(41,57),(46,64)]
    return {"printed_contingency_G1_male_female_G2_male_female":printed,
            "printed_table_totals_male_female":[printed[0]+printed[2],printed[1]+printed[3]],
            "abstract_totals_male_female":[male,female],
            "printed_contingency":stats(printed),
            "pearson_candidates_given_abstract_margins":hits,
            "roc_candidates_full_case_counts":rocs,
            "HDL_specificity_subsets_TN_n_at_most_87":hd,
            "HDL_sp_adjacent_percent_at_n87":[100*62/87,100*63/87],
            "controls_pooled_age_mean_sample_sd":[grand,std],
            "controls_side_totals":[case_r["left"]+case_m["left"],case_r["right"]+case_m["right"]],
            "rcc_subtype_sum":sum(t["rcc_subtypes"].values())}

def xie(a):
    q=a["methods_groups"]
    # The population-SD form gives a wider envelope than the sample-SD form.
    # For n values with mean m and population SD s, |x-m| <= s*sqrt(n-1).
    a0,r0=[q[k]["lesions"] for k in ("fpAML","ccRCC")]
    aml,rcc=[a["body_washout_ratio_percent"][k] for k in ("fpAML","ccRCC")]
    u1=float(rounded_band(aml["mu"])[1])+float(rounded_band(aml["dispersion"])[1])*sqrt(a0-1)
    l2=float(rounded_band(rcc["mu"])[0])-float(rounded_band(rcc["dispersion"])[1])*sqrt(r0-1)
    assert u1<l2
    assert sum(unit["people"] for unit in q.values())==a["summary_people"]
    assert sum(unit["lesions"] for unit in q.values())==a0+r0==83
    return {"abstract_sum_using_printed_people_label":sum(a["abstract_printed_group_people"].values()),
            "method_sum_people":sum(unit["people"] for unit in q.values()),
            "method_sum_lesions":sum(unit["lesions"] for unit in q.values()),
            "AML_upper_percent_Rcc_lower_percent":[u1,l2],
            "separation_gap_percentage_points":l2-u1,
            "U_if_AML_scored_as_higher_if_Rcc_scored_as_higher":[0,a0*r0],
            "illustrative_doubled_lower_tail_if_83_exchangeable_lesion_units":float(F(2,comb(a0+r0,a0))),
            "printed_p_for_washout_ratio":a["body_washout_ratio_percent"]["mann_whitney_two_sided_p"],
            "alternative_SD_percentage_points_if_decimal_fraction_units":[float(F(o["dispersion"])*100) for o in (aml,rcc)],
            "fpAML_other_standard_deviation_text_minus_table":{k:float(F(v["text_sd"])-F(v["table_sd"])) for k,v in a["fpAML_two_other_printed_sds"].items()}}

if __name__=="__main__":
    print(json.dumps({"chen":chen(DATA["chen"]),"xie":xie(DATA["xie"])},indent=2,ensure_ascii=False,sort_keys=True))
