#!/usr/bin/env python3
"""Re-run the published aggregate checks; standard library; no external inputs."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor
import json


def freq_vertices(n, mean, sd, limit, sample_sd):
    """All vertices after fixing integer first moment, relaxing frequencies to real."""
    mean, sd, half = Q(mean), Q(sd), Q("0.05")
    vertices = set()
    for s in range(ceil(n*(mean-half)), floor(n*(mean+half))+1):
        # Integer raw sums of squares and sums have the same parity for integer scores.
        qlo = ceil(Q(s*s,n)+(n-sample_sd)*(sd-half)**2)
        qhi = floor(Q(s*s,n)+(n-sample_sd)*(sd+half)**2)
        qlo += (s-qlo)%2
        qhi -= (qhi-s)%2
        if qlo > qhi:
            continue
        levels = range(limit+1)
        for i in levels:
            if n*i==s and qlo<=n*i*i<=qhi:
                vertices.add(((i,Q(n)),))
        for i,j in combinations(levels,2):
            y = Q(s-n*i,j-i)
            x = n-y
            if min(x,y)>=0 and qlo<=x*i*i+y*j*j<=qhi:
                vertices.add(tuple((v,w) for v,w in ((i,x),(j,y)) if w))
        for i,j,k in combinations(levels,3):
            for q in (qlo,qhi):
                rows = tuple((v,Q(q-(x+y)*s+x*y*n,(v-x)*(v-y)))
                             for v,x,y in ((i,j,k),(j,i,k),(k,i,j)))
                if all(w>=0 for _,w in rows):
                    vertices.add(tuple((v,w) for v,w in rows if w))
    return vertices


def half_win_total(a,b):
    # Twice [strictly higher case score + 0.5 tie], with fractional frequencies.
    return sum(x*y*(2*(i>j)+(i==j)) for (i,x),(j,y) in product(a,b))


def min_auc(n_case,n_control,case,control,limit,sample_sd):
    a=freq_vertices(n_case,*case,limit,sample_sd)
    b=freq_vertices(n_control,*control,limit,sample_sd)
    aa=min(half_win_total(x,y) for x,y in product(a,b))/(2*n_case*n_control)
    return {"case_vertex_count":len(a),"control_vertex_count":len(b),
            "AUC_lower_exact":str(aa),"AUC_lower":round(float(aa),12)}


def risk(score):
    return "0–17" if score<=17 else "18–24" if score<=24 else "25–32"


def make():
    domestic=(7,6,5,4,6,2,1,0)
    comparison=(7,6,5,4,3,2,1,0)
    rows=[(d,cn,co) for d,(cn,co) in enumerate(zip(domestic,comparison)) if cn!=co]
    assert rows==[(4,6,3)]
    sub=[a+b+c for a,b,c in product((0,5),range(0,11,2),range(11))]
    assert len(sub)==132 and set(sub)==set(range(26))
    changes={f"{i}->{j}":sorted({t for t in sub if risk(t+3)==i and risk(t+6)==j})
             for i,j in (("0–17","18–24"),("18–24","25–32"))}
    assert changes=={"0–17->18–24":[12,13,14],"18–24->25–32":[19,20,21]}
    controls={"supported_joint_values_of_other_three_inputs":len(sub),
              "joint_values_crossing_boundary":sum(risk(t+3)!=risk(t+6) for t in sub)}
    ans={"guideline_T1":{"d_to_admission_labels":[0,1,2,3,4,5,6,">=7"],
                         "Chinese_printed_scores":domestic,"parallel_table_scores":comparison,
                         "differing_day_cn_compare":rows,"other_score_subtotals_crossing_threshold":changes,
                         "synthetic_cartesian_count_not_prevalence":controls,
                         "agreement_other_components_rows":19,"agreement_other_time_rows":7}}
    cohorts=[(434,75),(199,46),(71,15)]
    ans["wuhan"]={"all_n":145,"mv_all_course_results_abstract_n":19,"mv_within_7d_results_n":15,
                   "mv_later_text_n":4,"mv_discussion_n":7,
                   "mv_earlier_later_sum":15+4,
                   "all_course_19_pct":round(1900/145,8),"discussion_7_if_same_pool_pct":round(700/145,8),
                   "first_week_15_if_shared_pool_pct":round(1500/145,8),
                   "absolute_19_minus_7":12,"r_P_AUC_as_printed":[.427,"<.001",.623],
                   "four_week_followed":65,"four_week_group_cannot_walk":25,
                   "four_week_group_can_walk":65-25,"six_month_followed":61,
                   "six_month_group_cannot_walk_Results":8,
                   "six_month_cannot_walk_Results_pct":round(800/61,8)}
    ans["four_week_mEGOS"]={"published_AUC":.655,"AUC_high_rounding_edge":.6555,
                           "case_and_control_moments":["5.1","2.2","2.4","1.7"],
                           "bounded_integer_score":[0,9],
                           "n_case_control":[25,40],
                           "population_sd_relaxation":min_auc(25,40,("5.1","2.2"),("2.4","1.7"),9,False),
                           "sample_sd_relaxation":min_auc(25,40,("5.1","2.2"),("2.4","1.7"),9,True)}
    assert ans["four_week_mEGOS"]["population_sd_relaxation"]["AUC_lower"]>.6555
    assert ans["four_week_mEGOS"]["sample_sd_relaxation"]["AUC_lower"]>.6555
    ans["jilin_public_aggregate"]={"cheng_earlier":{"n":252,"mv":31,"mv_pct":round(3100/252,8),"AUC":.861},
      "song_temporal_n_event":[{"n":n,"events":e,"pct":round(100*e/n,8)} for n,e in cohorts],
      "song_all_n":sum(x for x,_ in cohorts),"song_all_mv":sum(y for _,y in cohorts),
      "song_five_input_AUC":[.914,.953,.929],"song_refitted_three_input_AUC":[.860,.929,.902]}
    ans["xian_domestic_abstract"]={"n":323,"poor_12m":135,"good_12m_complement":188,
                                  "pct":round(13500/323,8),"abstract_AUC_and_C_index":[.899,.899],
                                  "methods_selected_variables":9,"abstract_results_independent_factors":6,
                                  "abstract_conclusion_listed_factors":5}
    return ans


print(json.dumps(make(), ensure_ascii=False, sort_keys=True, indent=2))
