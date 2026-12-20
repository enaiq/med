#!/usr/bin/env python3
"""Offline calculations: published aggregate evidence only; Python standard library."""
import argparse
import json
import math
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

D = Decimal
Z95 = 1.959963984540054
def interval_candidates(n, percent):
    half=D(".05"); rate=D(str(percent))
    return [i for i in range(n+1) if rate-half <= D(100*i)/D(n) < rate+half]

def tests(a, n, b, m):
    k=a+b; N=n+m
    cells=[(x,math.comb(n,x)*math.comb(m,k-x)) for x in range(max(0,k-m),min(n,k)+1)]
    obs=dict(cells)[a]
    fisher=float(Fraction(sum(z for x,z in cells if z<=obs),math.comb(N,k)))
    prod=n*m*k*(N-k)
    delta=abs(a*(m-b)-(n-a)*b)
    survival=lambda c: math.erfc(math.sqrt(c/2))
    return {"fisher":fisher, "pearson":survival(delta*delta*N/prod) if prod else 1,
            "yates":survival(max(0,delta-N/2)**2*N/prod) if prod else 1}

def paired_p_set(a,b,n):
    cases=[]
    for both in range(max(0,a+b-n),min(a,b)+1):
        aa,bb=a-both,b-both
        count=aa+bb
        tail=2*sum(math.comb(count,k) for k in range(min(aa,bb)+1))
        cases.append(min(float(Fraction(tail,2**count)),1))
    return sorted(set(cases))

def solve(x):
    y=x["trials"]; count=sum(y["randomized"])
    assert count==541
    ren=y["egfr_n"]; lines=[]
    for thresh, rn_pct, pn_pct, printed, lower, upper in y["egfr_lines"]:
        i,j=interval_candidates(ren[0],rn_pct),interval_candidates(ren[1],pn_pct)
        assert len(i)==len(j)==1
        p,q=i[0]/ren[0],j[0]/ren[1]
        se=math.sqrt(p*(1-p)/ren[0]+q*(1-q)/ren[1])
        ci=[100*(p-q-Z95*se),100*(p-q+Z95*se)]
        assert [round(c,1) for c in ci]==[lower,upper]
        displayed=float(D(str(rn_pct))-D(str(pn_pct)))
        assert displayed==printed
        lines.append({"threshold":thresh,"unique_rn_pn_counts":[i[0],j[0]],"rd_full_pp":100*(p-q),
                      "rd_from_display_cells_pp":displayed,"ci_wald95_pp":ci,"published_rd_pp":printed})
    assert y["all_cause_deaths_total"]-sum(y["rcc_deaths"])==105
    z=y["css_synthesis_ci95"]
    c=y["os_hr_ci95"]
    se=math.log(c[1]/c[0])/(2*Z95)
    eortc={"rcc_deaths_in_trial":sum(y["rcc_deaths"]),"deaths_other_than_renal_cancer":y["all_cause_deaths_total"]-sum(y["rcc_deaths"]),
            "rcc_crude_event_check":tests(y["rcc_deaths"][0],y["randomized"][0],y["rcc_deaths"][1],y["randomized"][1]),
            "rn_minus_pn_ten_year_os_pp":float(D(str(y["ten_year_os_pct"][1]))-D(str(y["ten_year_os_pct"][0]))),
            "os_ci_log_se":se,"os_wald_p_from_reported_point":math.erfc(abs(math.log(y["os_hr_pn_over_rn"]))/(math.sqrt(2)*se)),
            "css_upper_bound_if_used_as_95_percent_noninferiority_bound":z[1],
            "os_noninferiority_p_published":y["os_noninferiority_p"],"egfr_lines":lines}
    n=x["national_numbers"]
    multipliers=[10*a/b for a,b in zip(n["review_case_per_10000_label"],n["ncc_crude_rates_per_100000"])]
    epidemiol={"count_at_displayed_precision":[int(D(str(i))*n["ncc_count_units"]) for i in n["ncc_count_units_numbers"]],
               "review_values_read_as_crude_rates_per_100000":[10*i for i in n["review_case_per_10000_label"]],
               "source_actual_crude_rates_per_100000":n["ncc_crude_rates_per_100000"],"literal_rate_ratio":multipliers}
    assert epidemiol["count_at_displayed_precision"]==[73700,24000]
    assert all(14<i<15 for i in multipliers)
    v=x["zhou"]
    rsi_before=tests(v["margins_before"][0],v["before_pn"],v["margins_before"][1],v["before_rn"])
    rsi=tests(v["margins_matched"][0],v["matched_pn"],v["margins_matched"][1],v["matched_rn"])
    alternative=tests(v["margins_before"][0],v["matched_pn"],v["margins_matched"][1],v["matched_rn"])
    assert all(round(rsi[t],3)==v["rsi_p_displayed"] for t in ("fisher","yates"))
    assert all(round(alternative[t],3)!=v["rsi_p_displayed"] for t in ("fisher","yates"))
    paired=paired_p_set(*v["margins_matched"],v["matched_pn"])
    assert not any(round(p,3)==v["rsi_p_displayed"] for p in paired)
    assert v["before_pn"]+v["before_rn"]==v["before_total"] and v["before_pn"]==v["matched_pn"]
    assert sum(v["alam_intervention_n"])==v["alam_n"]
    a,b=v["upstaged_cT1_before_by_arm"]
    vs={"rsi_before":rsi_before,"rsi_after_printed":rsi,"rsi_after_same_pn_count_sensitivity":alternative,
        "min_changed_pn_status_given_same_people":abs(v["margins_matched"][0]-v["margins_before"][0]),
        "paired_exact_p_values_at_published_matched_margins":paired,
        "stage_path_treatment_support_before":[[a,b],[v["before_pn"]-a,v["before_rn"]-b]],
        "stage_path_treatment_support_after":[[a,b],[v["matched_pn"]-a,v["matched_rn"]-b]],
        "bai_reported_count_from_1dp_pct":interval_candidates(v["bai_base_n"],v["bai_reported_pct"]),
        "zhou_quoted_fraction_pct":100*v["zhou_bai_quoted_n"]/v["bai_base_n"],
        "bai_original_fraction_pct":100*v["bai_true_n"]/v["bai_base_n"],
        "stage_near_table_controls":[tests(*q) for q in v["controls_baseline"]],
        "alam_rn_minus_pn_os_pp":float(D(str(v["alam_os_pct_pn_rn_ablation_as"][1]))-D(str(v["alam_os_pct_pn_rn_ablation_as"][0])))}
    assert vs["bai_reported_count_from_1dp_pct"]==[26]
    assert vs["stage_path_treatment_support_after"]==[[33,0],[0,33]]
    h=x["huang"]
    assert sum(h["body_arms_rn_pn"])==h["n"]
    huang={"abstract_total_from_arms":sum(h["abstract_arms_rn_pn"]),"abstract_excess_over_total":sum(h["abstract_arms_rn_pn"])-h["n"],
           "body_total_from_arms":sum(h["body_arms_rn_pn"]),"body_rn_pct":100*h["body_arms_rn_pn"][0]/h["n"],
           "body_pn_pct":100*h["body_arms_rn_pn"][1]/h["n"]}
    assert huang["abstract_excess_over_total"]==112
    return {"eortc_trial":eortc,"epidemiology":epidemiol,"pku_cohort_and_sources":vs,"separate_huang_comparator":huang}

def main():
    p=argparse.ArgumentParser(); p.add_argument("--data",default="source-values.json")
    o=p.parse_args(); x=json.loads(Path(o.data).read_text(encoding="utf-8"))
    print(json.dumps(solve(x),ensure_ascii=False,sort_keys=True,indent=2))
if __name__=="__main__":
    main()
