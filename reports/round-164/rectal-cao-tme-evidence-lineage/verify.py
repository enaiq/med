#!/usr/bin/env python3
"""Recompute source lineage using published group summaries only."""
import json
import math
from fractions import Fraction
from pathlib import Path

D = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
a,b = D["german_initial"],D["german_mature"]
pub=D["reported_citations"]
def delta(x):
    return round(x[0]-x[1],8)

def fisher_two_sided_exact(a,b,c,d):
    n=a+b+c+d
    r=a+b
    x=a+c
    lo=max(0,r-(n-x))
    hi=min(x,r)
    def weight(k):
        return math.comb(x,k)*math.comb(n-x,r-k)
    boundary=weight(a)
    return sum(weight(k) for k in range(lo,hi+1) if weight(k)<=boundary)/math.comb(n,r)

def pearson(a,b,c,d):
    n=a+b+c+d
    chi=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return chi,math.erfc(math.sqrt(chi/2.0))

def candidates(n, value):
    return [c for c in range(n+1) if (2*value-1)*n<=200*c<(2*value+1)*n]

def within_three_digits(x,pt):
    return pt-0.0005<=x<pt+0.0005

def subgroup_summary(n,rates,printed_p):
    all_rates=[]
    swaps_verified=0
    matches={"pearson":[],"fisher_two_sided":[]}
    for n1 in range(1,n):
        n2=n-n1
        for e1 in candidates(n1,rates[0]):
            for e2 in candidates(n2,rates[1]):
                table=(e1,n1-e1,e2,n2-e2)
                rd=Fraction(e1,n1)-Fraction(e2,n2)
                all_rates.append(rd)
                tests=(pearson(*table)[1],fisher_two_sided_exact(*table))
                swapped=table[2:]+table[:2]
                assert tests==(pearson(*swapped)[1],fisher_two_sided_exact(*swapped))
                swaps_verified+=1
                for k,p in zip(matches,tests):
                    if within_three_digits(p,printed_p):
                        matches[k].append([e1,n1,e2,n2,float(100*rd),p])
    def compact(x):
        return dict(number=len(x),ranges={
            "n_first":[min(r[1] for r in x),max(r[1] for r in x)] if x else [],
            "n_second":[min(r[3] for r in x),max(r[3] for r in x)] if x else [],
            "difference_pp":[min(r[4] for r in x),max(r[4] for r in x)] if x else []}
        )
    return dict(candidates_for_rounded_rates=len(all_rates),swap_invariant_p_verified=swaps_verified,any_possible_rd_pp=[float(100*min(all_rates)),float(100*max(all_rates))],
         p_compatible={k:compact(v) for k,v in matches.items()})

eligible=[u-v for u,v in zip(a["randomized"],a["omitted_for_eligible_set"])]
reassigned=[eligible[i]-a["cross_out"][i]+a["cross_out"][1-i] for i in (0,1)]
assert eligible==a["eligible_reported"] and reassigned==a["as_treated"]
assert sum(a["randomized"])==823 and sum(eligible)==sum(reassigned)==sum(b["eligible_by_assignment"])==799
endpoint=b["survival10"]
assert (pub["hans_2023"]["attached_to_DFS_OS"],pub["hans_2023"]["p"])==(endpoint["distant_metastases"]["rates"],endpoint["distant_metastases"]["p"])
assert pub["chongqing_2023"]["os10_control"]==endpoint["OS"]["rates"]
assert pub["chongqing_2023"]["local10_control"]==endpoint["local_recurrence"]["rates"]
assert pub["hans_2018"]["ref17_doi"]==b["original_doi"]
assert pub["hans_2018"]["reference14_doi"]==D["nsabp_r03"]["original_doi"]
assert (pub["hans_2018"]["r03_DFS5"],pub["hans_2018"]["r03_DFS5_p"])==(D["nsabp_r03"]["DFS5"],D["nsabp_r03"]["DFS5_p"])
src=a["sphincter_subgroup"]
assert src["published_percent_secondary_confirmation"]==pub["chongqing_2023"]["sphincter_rates"][::-1]==pub["hans_2018"]["review_caos_sphincter_rates"][::-1]
one=subgroup_summary(src["size"],src["published_percent_secondary_confirmation"],src["p"])
assert one["any_possible_rd_pp"][0]>19 and one["p_compatible"]["pearson"]["number"]>1
acute=a["acute_grade_3_4_in_rt_recipients"]["rates"]
assert pub["csco_6468"]["acute_rates"]==pub["csco_6733"]["acute_rates"]==acute
assert pub["hans_2023"]["toxicity_rates"]==pub["chongqing_2023"]["toxicity_rates"]==[27,49]
dut=D["dutch_tme"]; dit=dut["subgroup"]; cs=pub["csco_6733"]
assert sum(dut["first_randomized"])==1861
assert (dit["OS10"],dit["p"])==(cs["dutch_survival_10"],cs["dutch_p"]) and dit["margin"]!=cs["dutch_margin"]
loc=a["survival5"]["local_recurrence"]
output={
    "german_role_flow":{"total_randomized":a["randomized"],"eligible_initial":eligible,"actual_initial":reassigned,
       "eligible_mature":b["eligible_by_assignment"],"mature_minus_initial":[v-u for u,v in zip(eligible,b["eligible_by_assignment"])]},
    "sphincter_rd_pp":{"confirmed_194_subgroup":delta(src["published_percent_secondary_confirmation"]),"hans2018_and_chongqing2023_in_stated_order":delta(pub["chongqing_2023"]["sphincter_rates"]),"csco_2015_6733":delta(cs["german_sphincter_rates"]),"conditional_count_check":one},
    "german_safety_rd_pp":{"actual_RT_recipients":delta(acute),"hans2023_and_chongqing2023":delta(pub["hans_2023"]["toxicity_rates"]),"expanded_includes_110_postop_without_RT":delta(a["expanded_acute_rates"]["rates"]),"gap_in_size_percentage_points":abs(delta(pub["hans_2023"]["toxicity_rates"])-delta(acute))},
    "german_outcome_fingerprints":{"hans2023_exact_three_distant_metastases_fields":True,"OS10":endpoint["OS"],"DFS5":a["survival5"]["DFS"],
       "local_recurrence_first_report_recorded_crude_pct":[100*c/n for c,n in zip(loc["recorded_counts"],eligible)],"local_recurrence_first_report_cumulative_5yr":loc["rates"]},
    "nsabp_r03":{"actual_reference_index":14,"attached_reference_index":17,"DFS5":D["nsabp_r03"]["DFS5"],"P":D["nsabp_r03"]["DFS5_p"]},
    "dutch_endpoint_roles":{"total_initial_randomized":sum(dut["first_randomized"]), "local_recurrence_rd_pp_10yr":delta(dut["local_recurrence_10"]),"margin_subgroup_OS_rd_pp_10yr":delta(dit["OS10"]),"margin_label":["阴性","阳性"]}
}
print(json.dumps(output,ensure_ascii=False,indent=2))
