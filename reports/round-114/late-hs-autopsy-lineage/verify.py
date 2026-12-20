#!/usr/bin/env python3
"""Recompute published summary cells. No donor rows, images, or remote inputs."""
import json
from fractions import Fraction
from math import sqrt, erfc

# Wiley Wang et al., Table 1. Columns: age band, n, ADNC, PART, CVD, LATE, LBD, ARTAG.
AGE_ROWS = [
    ("<50",87,2,6,21,2,1,2),
    ("50-59",118,17,44,48,16,3,0),
    ("60-69",166,52,84,86,41,10,6),
    ("70-79",221,109,96,140,105,28,19),
    ("80-89",357,225,122,270,224,62,67),
    (">=90",193,141,48,149,134,45,45),
]

def aggregate(rows):
    return [sum(row[i] for row in rows) for i in range(1,8)]

def calc_pair(n,a,b,both):
    # a,b = positive margins; table is [[both, a-only], [b-only, neither]]
    y=a-both
    z=b-both
    v=n-a-b+both
    assert min(both,y,z,v)>=0
    phi=(both*v-y*z)/sqrt(a*b*(n-a)*(n-b))
    pearson_chi2=n*phi**2
    return {"n":n,"a_positive":a,"b_positive":b,"both":both,"only_a":y,"only_b":z,
            "neither":v,"phi":round(phi,12),"pearson_chisquare":round(pearson_chi2,12),
            "two_sided_phi_Pearson_p":float(f"{erfc(sqrt(pearson_chi2/2)):.12g}")}

def cmh_from_fixed_marginals(rows, overlap_sum):
    # Standard uncorrected one-df CMH score; the total overlap is enough because
    # each expected count and variance are determined by its public stratum marginals.
    e=Fraction(0)
    v=Fraction(0)
    for n,a,b in rows:
        e+=Fraction(a*b,n)
        v+=Fraction(a*b*(n-a)*(n-b),n*n*(n-1))
    x=float((overlap_sum-e)**2/v)
    return {"overlap_sum":overlap_sum,"null_expected_overlap_sum":round(float(e),12),
            "null_var_sum":round(float(v),12),"uncorrected_cmh_chisquare":round(x,12),
            "p":float(f"{erfc(sqrt(x/2)):.12g}")}

def mh_or_identification_interval(rows, overlap_sum):
    # For stratum i, the two off-diagonal counts yield B_i=(a_i-x_i)(b_i-x_i)/n_i.
    # The numerator minus denominator of the MH pooled odds ratio is fixed:
    # sum(x_i - a_i*b_i/n_i). No individual or unreported stratum intersection is output.
    extrema={0:(Fraction(0),Fraction(0))}
    expected=Fraction(0)
    for n,a,b in rows:
        expected += Fraction(a*b,n)
        options=[(x,Fraction((a-x)*(b-x),n)) for x in range(max(0,a+b-n),min(a,b)+1)]
        new={}
        for used,(lo,hi) in extrema.items():
            for x,q in options:
                if used+x>overlap_sum:
                    continue
                k=used+x
                L,H=lo+q,hi+q
                if k in new:
                    old_L,old_H=new[k]
                    new[k]=(min(old_L,L),max(old_H,H))
                else:
                    new[k]=(L,H)
        extrema=new
    lower_denom,upper_denom=extrema[overlap_sum]
    delta=overlap_sum-expected
    assert upper_denom>=lower_denom>0 and delta>0
    return {"MH_odds_ratio_min":round(float(1+delta/upper_denom),12),
            "MH_odds_ratio_max":round(float(1+delta/lower_denom),12),
            "conditions":"Fixed published age marginals and 397 joint positives; unknown integer stratum intersections."}

def dense_burden_check():
    # Wang Yuanyuan et al., Zhonghua Laonian Xinnao Xueguan Bing Zazhi, bilingual abstract.
    pathology={"CVD":15,"ADNC":9,"CAA":9,"LBD":8,"AGD":5,"PART":4,"LATE_NC":3,"HS":3}
    multiplicity={"exactly_2":3,"exactly_3":6,"exactly_4":4,"above_4":2}
    contributions_fixed=3*2+6*3+4*4
    highn=multiplicity["above_4"]
    memberships=sum(pathology.values())
    observed_n=sum(multiplicity.values())
    assert observed_n ==15 and memberships==56
    minimum=contributions_fixed+5*highn
    max8=contributions_fixed+8*highn
    max7=contributions_fixed+7*highn
    assert memberships==max8
    assert memberships-pathology["CAA"] < minimum
    assert memberships>max7
    return {"published_aggregate_n":observed_n,"diagnostic_agreement_counts":[7,2,6],
            "pathology_margins":pathology,"published_multiplicity":multiplicity,
            "consensus_boundary":"PART and low ADNC/possible PART depend on definition; strict exclusion is conditional.",
            "same_eight_labels":{
                "memberships_reported_via_margins":memberships,"fixed_contributions_from_2_3_4_groups":contributions_fixed,
                "minimum_memberships_if_top_means_five_or_more":minimum,
                "maximum_memberships_eight_per_donor":max8,
                "required_aggregate_number_of_memberships_in_top_group":memberships-contributions_fixed,
                "maximum_memberships_in_top_group":8*highn,
                "maximum_if_ADNC_and_PART_mutually_exclusive":max7},
            "same_labels_with_CAA_collapsed_into_CVD":{
                "remaining_memberships":memberships-pathology["CAA"],"multiplicity_implied_minimum":minimum}}

def main():
    n,ad,part,cvd,late,lbd,art=aggregate(AGE_ROWS)
    nold,aold,pold,*_=aggregate(AGE_ROWS[3:])
    nyoung,adyoung,pyoung,*_=aggregate(AGE_ROWS[:3])
    assert (n,ad,part,cvd,late,lbd,art)==(1142,546,400,714,522,149,139)
    assert (nold,aold,pold)==(771,475,266)
    full=calc_pair(n,ad,part,0)
    older=calc_pair(nold,aold,pold,0)
    younger=calc_pair(nyoung,adyoung,pyoung,0)
    assert round(full["phi"],2)==-.70 and round(older["phi"],2)==-.92
    ctrl={"CVD_LATE":calc_pair(n,cvd,late,397),"ADNC_LATE":calc_pair(n,ad,late,343),
          "LBD_LATE":calc_pair(n,lbd,late,106),"ARTAG_LATE":calc_pair(n,art,late,97),
          "CVD_ARTAG":calc_pair(n,cvd,art,116)}
    expected_rounded={"CVD_LATE":.26,"ADNC_LATE":.33,"LBD_LATE":.20,"ARTAG_LATE":.18,"CVD_ARTAG":.16}
    assert all(round(ctrl[k]["phi"],2)==v for k,v in expected_rounded.items())
    cmh=cmh_from_fixed_marginals([(r[1],r[4],r[5]) for r in AGE_ROWS],397)
    result={
        "Wang1142":{"totals":{"n":n,"ADNC":ad,"PART":part,"CVD":cvd,"LATE":late,"LBD":lbd,"ARTAG":art},
                    "ADNC_PART_phi":{"printed_for_ge70":-.70,"all_ages":full,"ge70":older,"lt70":younger,
                                    "age_bands":[{"band":r[0],**calc_pair(r[1],r[2],r[3],0)} for r in AGE_ROWS]},
                    "unadjusted_full_table_positive_controls":ctrl,
                    "CVD_LATE_coarse_age_adjustment_aggregate_score_only":cmh,
                    "CVD_LATE_coarse_age_OR_identification_interval":
                        mh_or_identification_interval([(r[1],r[4],r[5]) for r in AGE_ROWS],397),
                    "CVD_vs_LATE_relative_order_nonidentification":{
                        "both_observed_once_at_autopsy":397,
                        "mathematically_admissible_CVD_first_count_without_extra_onset_information":[0,397]},
                    "HS_discussion_denominator_ambiguity":{
                        "joint_positive_numerator_quoted_in_prose":30,
                        "unresolved_denominator_quoted_in_discussion":41,
                        "all_LATE_positive_table1_table2":522,
                        "pct_if_41_is_relevant_denominator":round(100*30/41,12),
                        "pct_if_30_is_full_LATE_joint_count_and_all_522_eligible":round(100*30/522,12)}},
        "Wang_Yuanyuan_2026_15_autopsies":dense_burden_check(),
        "Wu_610_boundary_control":{"n":610,"LATE_NC":341,"HS":46,
                                    "origin":"Chinese Academy of Medical Sciences/Peking Union Medical College brain bank",
                                    "overlap_with_Wang_1142_undetermined":True}}
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))

if __name__=="__main__":
    main()
