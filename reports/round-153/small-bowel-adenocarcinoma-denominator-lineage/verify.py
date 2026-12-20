#!/usr/bin/env python3
"""Reproduce aggregate small-bowel/duodenal literature checks without network or records."""
import json
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt

def decimal(x):
    return float(f"{float(x):.12g}")

def within(x,text):
    t=F(text)
    d=len(text.partition(".")[2])
    return abs(x-t) <= F(1,2*10**d)

def rate(a,n):
    return F(100*a,n)

def chi2_row(table,yates=False):
    sums=list(map(sum,zip(*table)))
    n=sum(sums)
    stat=F(0)
    for row in table:
        r=sum(row)
        for x,cl in zip(row,sums):
            e=F(r*cl,n)
            d=abs(x-e)
            if yates:
                d=max(F(0),d-F(1,2))
            stat+=d*d/e
    return stat

def table2x2(a,n,b,m):
    return [[a,n-a],[b,m-b]]

def p_chi1(x):
    return erfc(sqrt(float(x)/2))

def two_tail_z(z):
    return erfc(abs(float(z))/sqrt(2))

def chisq_p1_precision(text):
    v=F(text)
    d=len(text.partition(".")[2])
    e=F(1,2*10**d)
    return [decimal(p_chi1(v+e)),decimal(p_chi1(v-e))]

def z_p_precision(text):
    v=abs(F(text))
    d=len(text.partition(".")[2])
    e=F(1,2*10**d)
    return [decimal(two_tail_z(v+e)),decimal(two_tail_z(v-e))]

symptoms={
 "overt_symptoms":(848,963,"8.78",".003"),
 "jaundice":(453,624,"31.47","<.001"),
 "abdominal_pain":(252,282,".11",".745"),
 "fever":(91,96,".02",".883"),
 "melena":(24,11,"5.29",".021"),
 "weight_loss":(16,103,"58.71","<.001"),
 "gastrointestinal_obstruction_control":(69,33,"16.09","<.001"),
}

def candidates(a,b,t):
    result=[]
    for miss_e in range(71):
        n,m=963-miss_e,1093-(70-miss_e)
        if n<a or m<b:
            continue
        for y in (False,True):
            v=chi2_row(table2x2(a,n,b,m),y)
            if within(v,t):
                result.append((n,m,y))
    return result

def matches_p(x,p):
    return x<float(p[1:]) if p.startswith("<") else within(F(x),p)

def findings_for_2056():
    rows={}
    for k,(a,b,t,p) in symptoms.items():
        z=chi2_row(table2x2(a,951,b,1035),True)
        full_x=chi2_row(table2x2(a,963,b,1093),False)
        ca=candidates(a,b,t)
        rows[k]={"numerators":[a,b],"printed_chi_squared":t,"printed_p":p,
            "full_group_header_percentages":[decimal(rate(a,963)),decimal(rate(b,1093))],
            "pearson_chi_squared_at_full_group_denominators":decimal(full_x),
            "yates_at_candidate_951_1035":{"statistic":decimal(z),"p":decimal(p_chi1(z)),
                                         "both_p_and_chi_squared_fit":within(z,t) and matches_p(p_chi1(z),p)},
            "admissible_denominator_test_combinations_for_printed_chi_squared":len(ca)}
    close=candidates(*symptoms["overt_symptoms"][:3])
    assert close==[(951,1035,True)]
    keys=[k for k in symptoms if not k.endswith("_control")]
    for k in keys:
        assert rows[k]["yates_at_candidate_951_1035"]["both_p_and_chi_squared_fit"]
    assert not rows["gastrointestinal_obstruction_control"]["yates_at_candidate_951_1035"]["both_p_and_chi_squared_fit"]
    bowel=candidates(*symptoms["gastrointestinal_obstruction_control"][:3])
    assert bowel==[(950,1036,True)]

    rank={}
    for nm,zt,p in [("age","-1.71",".087"),("bmi","-4.64",".798"),("cea","-7.92",".143"),("ca19_9","-8.07","<.001")]:
        rank[nm]={"printed_z":zt,"printed_p":p,"p_from_normal_z":decimal(two_tail_z(F(zt))),"p_envelope_for_z_rounding":z_p_precision(zt)}
    assert matches_p(two_tail_z(F("1.71")),".087")
    assert matches_p(two_tail_z(F("8.07")),"<.001")
    assert rank["bmi"]["p_envelope_for_z_rounding"][1]<.7975
    assert rank["cea"]["p_envelope_for_z_rounding"][1]<.1425
    prior_possible=[]
    for offset in range(3):
        n,m=1361-offset,695-(2-offset)
        left=[a for a in range(n+1) if within(rate(a,n),"11.5")]
        right=[b for b in range(m+1) if within(rate(b,m),"8.3")]
        prior_possible.extend((n,m,a,b) for a in left for b in right)
    assert prior_possible==[(1359,695,156,58)]
    full=[(a,b) for a in range(1362) for b in [215-a]
          if 0<=b<=695 and within(rate(a,1361),"11.5") and within(rate(b,695),"8.3")]
    assert full==[(157,58)]
    tm=[[365,321,277],[400,302,391]]
    tm_chi=chi2_row(tm)
    assert within(tm_chi,"13.47") and within(F(exp(-float(tm_chi)/2)),".001")
    return {
        "study_flow":{"screened":2510,"followup_eligible":2322,"lost":266,"final":2056,"location_group_n":[963,1093]},
        "positional_rank_z_arithmetic":rank,
        "symptom_table":{
           "full_group_headers":[963,1093],"published_symptom_observed_total":1986,
           "reconstructed_yates_group_denominators":list(close[0][:2]),
           "unobserved_counts_under_that_reconstruction":[963-close[0][0],1093-close[0][1]],
           "candidate_complete_symptom_percentages":[decimal(rate(848,951)),decimal(rate(963,1035))],
           "rows":rows,
           "common_yates_denominator_matches":len(keys),
           "different_obstruction_denominators_under_separate_reconstruction":list(bowel[0][:2]),
        },
        "clinically_relevant_postoperative_pancreatic_fistula":{
           "surgical_group_headers":[1361,695],"outcomes_observed":2054,"published_events":215,
           "compatible_total_events_using_only_observed_denominators":[a+b for _,_,a,b in prior_possible],
           "full_headers_can_fit_reported_event_total_and_percentages":bool(full),
           "p_from_printed_chi_squared":[{
                "printed_chi_squared":s,"printed_p":p,"recomputed_p":decimal(p_chi1(F(s))),
                "p_envelope_for_chi_squared_rounding":chisq_p1_precision(s)}
                for s,p in [(".45",".051"),(".77",".861")]],
        },
        "tnm_table_control":{"chi_squared":decimal(tm_chi),"two_df_p":decimal(exp(-float(tm_chi)/2))}
    }

def findings_for_241():
    count=[4,25,65,85,58]
    p=["1.7","10.4","28.3","35.4","24.2"]
    consistent=[n for n in range(1,242) if all(n>=count[i] and within(rate(count[i],n),p[i]) for i in (0,1,3,4))]
    se=[a for a in range(241) if within(rate(a,consistent[0]),p[2])]
    assert consistent==[240] and se==[68]
    assert sum(count)==237 and sum(count)+68-65==240 and sum(count[3:])==143
    return {
        "total":241,
        "reported_alive_and_dead_counts":[103,136],"sum_of_latest_status_counts":239,
        "stage_counts_as_printed":count,"stage_counts_sum_as_printed":sum(count),"stage_percentages_as_printed":p,
        "common_n_from_other_four_cells":consistent,"stage_two_count_compatible_at_that_n":se,
        "stage_three_and_four_counts_sum":sum(count[3:]),"stage_two_and_four_using_print_counts_sum":count[2]+count[4],
        "maximum_reported_followup_months":106,"ten_year_horizon_months":120,
        "months_past_observed_maximum_if_same_clock":14,
        "ten_year_printed_values_percent":{"os":16.9,"pfs":19.2},
    }

def exact_multicolumn(table):
    c=list(map(sum,zip(*table)))
    g=sum(c)
    n=sum(table[0])
    def w(a):
        v=1
        for q,b in zip(c,a):
            v*=comb(q,b)
        return v
    base=w(table[0]); tw=0
    for a in range(c[0]+1):
        for b in range(c[1]+1):
            z=n-a-b
            if 0<=z<=c[2]:
                k=w((a,b,z))
                if k<=base:
                    tw+=k
    return F(tw,comb(g,n))

def findings_for_98():
    var={
        "tumour_location":([[43,14,6],[15,15,5]],".046",False),
        "growth_type":([[28,20,7],[19,5,11]],".023",False),
        "differentiation":([[16,37,2],[11,22,2]],".805",True),
        "diameter_class":([[20,25,10],[22,11,2]],".034",False)
    }
    out={}
    for k,(tab,p,exact) in var.items():
        v=float(exact_multicolumn(tab)) if exact else exp(-float(chi2_row(tab))/2)
        assert within(F(v),p)
        out[k]={"analysed_group_sizes":list(map(sum,tab)),
                "method":"two-sided conditional exact" if exact else "Pearson, two df",
                "recomputed_p":decimal(v),"printed_p":p}
    return {"controls":out,"early_stage_deaths":13,"early_stage_denominator":39,
            "later_stage_deaths":34,"later_stage_denominator":59,
            "mortality_percent_recomputed":[decimal(rate(13,39)),decimal(rate(34,59))]}

if __name__=="__main__":
    print(json.dumps({"multicentre_duodenal_2056":findings_for_2056(),
                     "single_center_primary_small_bowel_241":findings_for_241(),
                     "zhengzhou_primary_small_bowel_98":findings_for_98()},indent=2))
