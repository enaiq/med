#!/usr/bin/env python3
"""Reproduce the public salivary MEC publication audit; aggregate data only."""
from fractions import Fraction as F
from math import ceil, comb, erfc, exp, log, sqrt
import json


def c(n,k):
    return comb(n,k) if 0<=k<=n else 0


def dec(x, digits=8):
    return round(float(x),digits)


def percent(k,n,digits=8):
    return dec(F(100*k,n),digits)


def rounded(k,n,digits):
    scale=10**digits
    return float(F(int(F(100*k*scale,n)+F(1,2)),scale))


def fisher2(rows):
    a,b,c0,d=(x for row in rows for x in row)
    r1,r2,m=a+b,c0+d,a+c0
    p=lambda x:c(r1,x)*c(r2,m-x)
    pmf=[p(x) for x in range(max(0,m-r2),min(r1,m)+1)]
    den=c(r1+r2,m)
    assert sum(pmf)==den
    return F(sum(v for v in pmf if v<=p(a)),den)


def fisher3(margins, yes):
    e=sum(yes)
    n=sum(margins)
    a,b,d=margins
    w0=c(a,yes[0])*c(b,yes[1])*c(d,yes[2])
    ways=[c(a,j)*c(b,k)*c(d,e-j-k)
          for j in range(max(0,e-b-d),min(a,e)+1)
          for k in range(max(0,e-j-d),min(b,e-j)+1)]
    den=c(n,e)
    assert sum(ways)==den
    return F(sum(w for w in ways if w<=w0),den)


def others2(rows):
    a,b,c0,d=(x for row in rows for x in row)
    n,r1,r2,m1,m2=a+b+c0+d,a+b,c0+d,a+c0,b+d
    numer=abs(a*d-b*c0)
    pm=lambda x: erfc(sqrt(n*x*x/(r1*r2*m1*m2)/2))
    expected=[r1*m1/n,r1*m2/n,r2*m1/n,r2*m2/n]
    lr=2*sum(x*log(x/t) for x,t in zip((a,b,c0,d),expected))
    w=abs(log(F(a*d,b*c0)))/sqrt(sum(F(1,x) for x in (a,b,c0,d)))
    return {"pearson":dec(pm(numer),10),"yates":dec(pm(max(0,numer-n/2)),10),
            "lr":dec(erfc(sqrt(lr/2)),10),"wald":dec(erfc(w/sqrt(2)),10)}


def dist(a,b):
    assert sum(a)==sum(b)
    return sum(abs(j-k) for j,k in zip(a,b))//2


def main():
    N=454
    G={"AFIP":[263,41,150],"Brandwein":[39,59,356],"Healey":[150,135,169],"MSK":[104,185,165]}
    printed={"AFIP":[57.9,9.0,33.0],"Brandwein":[8.6,13.0,78.4],
             "Healey":[22.9,40.7,36.3],"MSK":[22.9,40.7,36.3]}
    grade_rates={k:[rounded(n,N,1) for n in v] for k,v in G.items()}
    assert all(sum(v)==N for v in G.values())
    assert grade_rates["Healey"]==[33.0,29.7,37.2]
    assert grade_rates["MSK"]==printed["Healey"]==printed["MSK"]
    strata=["classical_recurrence","classical_other","nonclassical_recurrence","nonclassical_other"]
    healey=[[4,2,20],[90,90,94],[3,3,8],[53,40,47]]
    msk=[[2,4,20],[62,114,98],[2,5,7],[38,62,40]]
    assert list(map(sum,zip(*healey)))==G["Healey"]
    assert list(map(sum,zip(*msk)))==G["MSK"]
    grade_bounds=[dist(h,m) for h,m in zip(healey,msk)]
    assert grade_bounds==[2,28,2,22] and sum(grade_bounds)==54
    classic,variant=300,154
    # The printed cells reproduce the three systems' case totals, except the AFIP
    # classical lymph-node section. Treat all diagnostic labels as published.
    cnode={"AFIP":[[13,115],[0,26],[22,84]],"Brandwein":[[1,25],[1,32],[33,208]],
           "Healey":[[8,86],[5,87],[22,92]],"MSK":[[4,60],[9,109],[22,96]]}
    vnode={"AFIP":[[4,91],[0,15],[9,35]],"Brandwein":[[0,13],[3,23],[10,105]],
           "Healey":[[3,53],[1,42],[9,46]],"MSK":[[2,38],[2,65],[9,38]]}
    c_n={l:sum(map(sum,r)) for l,r in cnode.items()}
    v_n={l:sum(map(sum,r)) for l,r in vnode.items()}
    assert set(v_n.values())=={variant}
    assert c_n=={"AFIP":260,"Brandwein":300,"Healey":300,"MSK":300}
    assert set(sum(x[0] for x in r) for r in cnode.values())=={35}
    assert set(sum(x[0] for x in r) for r in vnode.values())=={13}
    afip_recurrence_classic=[[5,163],[1,25],[20,86]]
    afip_recurrence_other=[[7,88],[0,15],[7,37]]
    assert [sum(a)+sum(b) for a,b in zip(afip_recurrence_classic,afip_recurrence_other)]==G["AFIP"]
    corrected_low_node_negative=sum(afip_recurrence_classic[0])-cnode["AFIP"][0][0]
    assert corrected_low_node_negative==155 and classic-c_n["AFIP"]==40
    correct_node_p=fisher3([168,26,106],[13,0,22])
    printed_node_p=fisher3([128,26,106],[13,0,22])
    assert dec(correct_node_p,3)==.001 and dec(printed_node_p,3)==.004
    rec_table={"sex":[[172,242],[18,22]],"T1_T2_vs_T3_T4":[[357,57],[28,12]],
               "major_vs_alternate_bucket":[[186,228],[9,31]],"surgical_modality":[[301,113],[23,17]],
               "postoperative_management":[[296,118],[28,12]]}
    rec_print={"sex":.738,"T1_T2_vs_T3_T4":.011,"major_vs_alternate_bucket":.007,
               "surgical_modality":.046,"postoperative_management":.855}
    t2_check={}
    for k,m in rec_table.items():
        assert list(map(sum,m))==[414,40]
        t2_check[k]={"table_count_margins":list(map(sum,zip(*m))),
                     "printed_P":rec_print[k],"fisher_two_sided":dec(fisher2(m),10),
                     **others2(m)}
    assert sum(dec(t2_check[k]["fisher_two_sided"],3)==rec_print[k] for k in rec_table)==4
    # Both parent age means are given to different precision: fixed rounding boxes.
    x,y,n1,n2=F("55.3"),F("41.38"),414,40
    A,B=F("0.05"),F("0.005")
    overall=(F("42.645"),F("42.655"))
    pooled=lambda u,v: (n1*u+n2*v)/N
    factual=[pooled(x-A,y-B),pooled(x+A,y+B)]
    interchanged=[pooled(y-B,x-A),pooled(y+B,x+A)]
    assert factual[0]>overall[1] and interchanged[1]<overall[0]
    minimum_exclusions={str(floor):ceil((factual[0]-overall[1])*N/(x-A-floor))
                        for floor in (F(7),F("6.5"),F(0))}
    assert minimum_exclusions=={"7":108,"13/2":106,"0":94}
    major=sum([161,19,15]);jaw=sum([19,19]);minor=N-major-jaw
    assert major==195 and jaw==38 and minor==221
    assert list(map(sum,zip(*rec_table["major_vs_alternate_bucket"])))==[major,minor+jaw]
    node_total=35+13
    assert [rounded(node_total,N,1),rounded(19,N,1),rounded(21,N,1)]==[10.6,4.2,4.6]
    max_months=max(116,114)
    assert 120-max_months==4
    sub_n=[300,68,31,21,12,11,11]
    events=[26,9,1,0,2,2,0]
    assert sum(sub_n)==454 and sum(events)==40
    clear_9_15=[n for n in range(9,455) if rounded(9,n,0)==15]
    assert clear_9_15==[59,60,61,62]
    Stages=[229,156,33,36]
    assert sum(Stages)==N
    ret={
      "Wang_1_3_grade":{"printed_counts":G,"prose_percentages":printed,"counts_to_percent_one_decimal":grade_rates,
                        "same_published_cases_minimum_grade_difference_global_only":dist(G["Healey"],G["MSK"]),
                        "same_published_cases_minimum_grade_difference_using_four_public_strata":
                           dict(zip(strata,grade_bounds)),
                        "same_published_cases_minimum_grade_difference_total":sum(grade_bounds),
                        "same_case_strata_Healey":dict(zip(strata,healey)),
                        "same_case_strata_MSK":dict(zip(strata,msk))},
      "Wang_2_age":{"men_and_women_in_full_frame":[190,264],"prose_and_table1_overall_mean":42.65,
                      "table2_counts":[n1,n2],"table2_age_mean_printed":[55.3,41.38],
                      "weighted_mean":dec(pooled(x,y)),"same_frame_rounded_box":[dec(z) for z in factual],
                      "swapped_mean":dec(pooled(y,x)),"swapped_rounded_box":[dec(z) for z in interchanged],
                      "overall_mean_rounding_interval":[dec(z) for z in overall],
                      "min_omitted_if_means_sampled_and_unknown_ages_gte_7":minimum_exclusions["7"],
                      "min_omitted_if_unreported_ages_gte_6_5":minimum_exclusions["13/2"],
                      "min_omitted_if_unreported_ages_nonnegative":minimum_exclusions["0"]},
      "Wang_3_AFIP_node":{"classic_LNM_grades_yes_no_as_printed":cnode,
                          "nonclassic_LNM_grades_yes_no_as_printed":vnode,
                          "classic_totals_by_classification":c_n,"nonclassic_totals_by_classification":v_n,
                          "node_positive_totals_by_classic_and_nonclassic":[35,13],
                          "classical_AFIP_low_recurrence_block_margin":[5,163],
                          "classical_AFIP_low_node_block_margin":[13,115],
                          "AFIP_classical_low_node_negative_with_same_grade_margin":corrected_low_node_negative,
                          "fisher_classic_LNM_printed_AFIP":dec(printed_node_p,10),
                          "fisher_classic_LNM_fixed_single_cell":dec(correct_node_p,10),
                          "fisher_nonclassic_LNM_AFIP":dec(fisher3([95,15,44],[4,0,9]),10)},
      "Wang_1_2_other_fields":{"cystic_lt20_printed_n_percent":[347,24],
                             "cystic_printed_n_recomputed_percent":percent(347,N),
                             "cystic_complement_n_percent":[107,percent(107,N)],
                             "subtype_labels":["classic","clearcell","Warthin-like","oncocytic","sclerosing","unicystic","calcifying"],
                             "joint_subtype_counts":sub_n,"subtype_events":events,
                             "clearcell_9_over_68_recomputed_percent":percent(9,68),
                             "denominators_for_clearcell_9_printed_15pct":clear_9_15,
                             "location_table1_major_minor_jaw":[major,minor,jaw],
                             "location_table2_major_other":[major,minor+jaw],
                             "clinical_stage_counts":Stages,"stage_first_table1_printed_label":"I/II","stage_first_results_label":"I",
                             "table2_P_checks":t2_check},
      "Wang_followup":{"documented_group_count":[414,40],"printed_followup_month_ranges":[[1,116],[2,114]],
                       "combined_max_month_same_clock":max_months,"horizon_month":120,
                       "horizon_beyond_max_same_clock":120-max_months,"five_and_ten_year_RFS_percent":[91.9,82.5],
                       "local_recurrences_distant_metastasis_with_death_progression":[19,21,40]},
      "older_domestic_Luo2017":{"comparison":"lymph node metastasis status, binary in abstract",
                              "printed_logrank_value":8.57,"printed_P":.01,
                              "ordinary_chi2_df1_P":dec(erfc(sqrt(8.57/2)),10),
                              "sensitivity_chi2_df2_P":dec(exp(-8.57/2),10),
                              "at_df1_adjacent_control_10_03":dec(erfc(sqrt(10.03/2)),10)}
    }
    print(json.dumps(ret, ensure_ascii=False, sort_keys=True, indent=2))


if __name__=="__main__":
    main()
