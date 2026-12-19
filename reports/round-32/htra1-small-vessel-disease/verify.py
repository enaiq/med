#!/usr/bin/env python3
"""Aggregate diagnostic audit. No external package or person-level inputs."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
import json, math
from pathlib import Path
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/"inputs.json").read_text(encoding="utf-8"))

def fmt(x, digits):
    if isinstance(x,F): x=Decimal(x.numerator)/Decimal(x.denominator)
    return str(Decimal(str(x)).quantize(Decimal(10)**-digits,rounding=ROUND_HALF_UP))

def pct(a,n,d=1):
    return fmt(F(100*a,n),d)

def decimals(s):
    return len(s.partition(".")[2])

def nums(s,n):
    return [a for a in range(n+1) if pct(a,n,decimals(s))==s]

def dens(a,s,n):
    return [d for d in range(max(1,a),n+1) if pct(a,d,decimals(s))==s]

def count_pairs(s, min_n, max_n):
    return [(a,n) for n in range(min_n,max_n+1) for a in nums(s,n)]

def ps(a,n,b,m):
    a0,b0=n-a,m-b; tot=n+m
    div=n*m*(a+b)*(a0+b0)
    X=abs(a*b0-b*a0)
    def h(i): return math.comb(a+b,i)*math.comb(a0+b0,n-i)
    ff=sum(h(i) for i in range(max(0,n-a0-b0),min(n,a+b)+1) if h(i)<=h(a))
    f=ff/math.comb(tot,n)
    return {"Pearson":math.erfc(math.sqrt(tot*X*X/div/2)),
            "Yates":math.erfc(math.sqrt(tot*max(0,X-tot/2)**2/div/2)),
            "Fisher_two_sided":f}

def same_method(result, printed):
    if printed.startswith("<"): return [k for k,v in result.items() if v<float(printed[1:])]
    return [k for k,v in result.items() if fmt(v,decimals(printed))==printed]

def samples_stats(groups):
    n=sum(g[0] for g in groups)
    m=sum(k*u for k,u,s in groups)/n
    s=math.sqrt(sum((k-1)*s*s+k*(u-m)**2 for k,u,s in groups)/(n-1))
    return {"n":n,"mean":m,"sample_SD":s,"rounded_2":[fmt(m,2),fmt(s,2)]}

def output():
    w,z,b,c=[D[k] for k in ["wan_2022","zhang_2022","zhou_2022","independent_controls"]]
    n,m=w["asymptomatic"],w["symptomatic"]
    a,=nums(w["asymptomatic_family_positive_percent"],n)
    A,=nums(w["symptomatic_family_positive_percent"],m)
    u=w["family_record_unknown"]
    assert a+A==w["family_record_positive"] and n+m-a-A-u==w["family_record_negative"]
    c_pos=w["table1_family_positive_single_count"]+w["table1_family_positive_multi_count"]
    nc_pos=w["table1_family_positive_noncarrier_count"]
    c_neg=w["family_negative_group_carriers"]
    nc_neg=w["family_record_negative"]-c_neg
    no_printed=nums(w["discussion_asymptomatic_no_clear_family_percent"],n)
    no_range=[n-a-u,n-a]
    assert no_printed==[a] and a<no_range[0]
    inferred_c=dens(c_pos,w["body_family_positive_carrier_percent"],w["carriers"])
    inferred_nc=dens(nc_pos,w["table1_family_positive_noncarrier_percent"],w["noncarriers"])
    assert inferred_c==[144] and inferred_nc==[134]
    fi=ps(c_pos,*inferred_c,nc_pos,*inferred_nc)
    fc=ps(c_pos,c_pos+c_neg,nc_pos,nc_pos+nc_neg)
    f0=ps(c_pos,w["carriers"],nc_pos,w["noncarriers"])
    f1=ps(c_pos,w["carriers"],nc_pos,inferred_nc[0])
    tb={}
    for k,a1,a2,a3,printed in w["table1_other_binary_rows"]:
        pp=ps(a1+a2,w["carriers"],a3,w["noncarriers"])
        tb[k]={"cases":[a1+a2,w["carriers"],a3,w["noncarriers"]],"printed_p":printed,
              "values":pp,"rounding_methods":same_method(pp,printed)}
    n3=q=w["body_three_or_more_symptoms_count"]; p3=w["body_three_or_more_symptoms_percent"]
    h=w["htra1_people"]; nx=w["all"]-w["notch3_any_screen_variants_people"]
    assert not dens(q,p3,w["all"])
    z21=count_pairs(z["body_spine_percent"],z["body_spine_count"],z["all_clinical_htra1"])
    assert z21==[(21,22)] and not dens(z["body_spine_count"],z["body_spine_percent"],z["all_clinical_htra1"])
    cd=dens(b["male_counts"][0],b["male_capsule_group_percent"],b["heterozygous"])
    rv=dens(b["vascular_risk_counts"][0],b["vascular_risk_carrier_percent"],b["heterozygous"])
    assert cd==[] and rv==[77]
    def comparisons(rows):
        o={}
        for k,a,n,b,m,q in rows:
            p=ps(a,n,b,m)
            o[k]={"counts":[a,n,b,m],"printed":q,"p_values":p,"matching_methods":same_method(p,q)}
        return o

    return {
      "Wan_family_history":{
        "asymptomatic_positive":[a,n],"symptomatic_positive":[A,m],
        "asymptomatic_vs_symptomatic_test_using_full_group_label_as_denominator":ps(a,n,A,m),
        "asymptomatic_explicit_negative_counts_range":no_range,
        "asymptomatic_without_documented_positive":[n-a,n],
        "asymptomatic_discussion_reconstructed_counts_at_full_group":no_printed,
        "unambiguous_complete_cases":{"carrier":[c_pos,c_pos+c_neg],"noncarrier":[nc_pos,nc_pos+nc_neg],"p":fc},
        "nonmissing_records_by_variant_carrier_state":[c_pos+c_neg,nc_pos+nc_neg],
        "unknown_records_by_variant_carrier_state":[w["carriers"]-c_pos-c_neg,w["noncarriers"]-nc_pos-nc_neg],
        "pair_implied_by_reported_group_percent":{"carrier":[c_pos,*inferred_c],"noncarrier":[nc_pos,*inferred_nc],"p":fi,
                 "matching_methods":same_method(fi,w["body_family_carrier_comparison_p"])},
        "full_header_counts_p":f0,"one_group_observed_denominator_p":f1
      },
      "Wan_symptom_count": {"printed_count":n3,"denominators_printing_51_4_percent":dens(n3,p3,w["all"]),
                            "count_percent_in_symptomatic":pct(n3,m),"complement_count_percent_in_symptomatic":[m-n3,pct(m-n3,m)]},
      "Wan_age_controls":{
        "pool_carrier_subgroups":samples_stats(w["age_table1_single_multi_noncarrier"][:2]),
        "pool_all_by_carrier_state":samples_stats(w["age_table1_single_multi_noncarrier"]),
        "pool_all_by_symptoms":samples_stats(w["age_body_asymptomatic_symptomatic"])
      },
      "Wan_H_TRA1":{
        "carriers_all_percent":pct(h,w["all"],2),
        "carriers_asymptomatic":nums(w["htra1_asymptomatic_percent"],n),
        "carriers_symptomatic":nums(w["htra1_symptomatic_percent"],m),
        "carriers_family_history_negative_percent":pct(w["htra1_negative_family_cases"],w["family_record_negative"],1),
        "site_person_occurrences":sum(w["htra1_table2_per_locus_counts_anonymized"]),
        "excess_site_person_occurrences_if_same_definition":sum(w["htra1_table2_per_locus_counts_anonymized"])-h,
        "evaluable_NOTCH3_negative_if_all_reported_screen_variants_excluded":nx,
        "H_TRA1_counts_compatible_with_8_6_in_that_conditional_group":nums(w["reported_H_TRA1_in_NOTCH3_negative_percent"],nx)
      },
      "Wan_control_binary_table1":tb,
      "Zhang_selection":{
        "index_yield_percent":pct(z["htra1_positive_index"],z["all_index"],2),
        "body_spine_count_percent":pct(z["body_spine_count"],z["all_clinical_htra1"]),
        "matching_95_5_percent_count_n_pairs":z21,
        "conditional_same_endpoint_subset_count_minus_whole_reported_count":z["spine_comparison"][0]-z["body_spine_count"],
        "main_MRI_percent_reproduced":[pct(k,n)==q for k,n,q in z["main_MRI_rates"]],
        "comparisons":comparisons(z["comparisons"])
      },
      "Zhou_controls":{
        "printed_male_with_no_integer_denominator":[b["male_counts"][0],b["male_capsule_group_percent"],cd],
        "male_percent_at_header_n":pct(b["male_counts"][0],b["heterozygous"]),
        "male_p_recomputed_at_header_n":ps(b["male_counts"][0],b["heterozygous"],b["male_counts"][1],b["carasil"]),
        "risk_percent_at_header_n":pct(b["vascular_risk_counts"][0],b["heterozygous"]),
        "risk_percentage_implied_denominator":rv,
        "risk_p_if_implied_denominator":ps(b["vascular_risk_counts"][0],rv[0],b["vascular_risk_counts"][1],b["carasil"]),
        "risk_p_if_header_denominator":ps(b["vascular_risk_counts"][0],b["heterozygous"],b["vascular_risk_counts"][1],b["carasil"]),
        "comparisons":comparisons(b["comparisons"])
      },
      "Reference_primary_controls":{
        "Verdura_2015_percent":pct(*c["verdura_2015_H_TRA1_tested_additional_cohort"],2),
        "Lee_2018_full_percent":pct(*c["lee_2018_indices"],2),
        "Lee_2018_screened_percent":pct(*c["lee_2018_NOTCH3_negative_tested"],2),
        "Liu_2020_sex_p":ps(*c["liu_2020_sex"]),
        "Liu_2020_available_risk_denominator":dens(c["liu_2020_record_missing_example_positive"],c["liu_2020_record_missing_example_percent"],c["liu_2020_recessive_total"])
      }
    }

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    out=json.dumps(output(),ensure_ascii=False,indent=2,sort_keys=True)+"\n"
    if a.check:
        assert out==(HERE/"results.json").read_text(encoding="utf-8")
        print("HTRA1 clinical aggregate checks reproduced")
    else:
        print(out,end="")
