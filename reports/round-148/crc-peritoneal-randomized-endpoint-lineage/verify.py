"""Offline arithmetic from published aggregation. Python standard library only."""
from datetime import date
from fractions import Fraction as F
from math import comb, erf, exp, log, sqrt
from pathlib import Path
import argparse
import json

D = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))


def fisher(a, n, b, m):
    total, size = a + b, n + m
    z = comb(size, total)
    weights = [comb(n, i) * comb(m, total-i)
               for i in range(max(0, total-m), min(total, n)+1)]
    obs = comb(n, a) * comb(m, b)
    return F(sum(w for w in weights if w <= obs), z)


def crude(a, n, b, m):
    rr = (a/n)/(b/m)
    se = sqrt(1/a - 1/n + 1/b - 1/m)
    determinant = a*(m-b)-b*(n-a)
    pearson_chi2 = (n+m)*determinant**2/(n*m*(a+b)*(n+m-a-b))
    return dict(rates_percent=[100*a/n, 100*b/m],
                Pearson_two_sided=1-erf(sqrt(pearson_chi2/2)),
                percent_point_difference=100*(a/n-b/m), crude_RR=rr,
                log_Wald_CI95=[exp(log(rr)+sgn*1.95996398454*se) for sgn in (-1,1)],
                Fisher_two_sided=float(fisher(a,n,b,m)))


def km(r, c):
    """Extrema with all eligible at t0, cumulative censors, shared cut times.
    Within each interval, censor-first gives the minimum and event-first maximum.
    The extremal aggregate orderings do not identify any subject."""
    assert r[0] > 0 and c[0] == 0 and len(r) == len(c)
    a = b = F(1)
    cum = 0
    rows = []
    for n, next_n, prev_c, next_c in zip(r, r[1:], c, c[1:]):
        dc = next_c-prev_c
        de = n-next_n-dc
        if dc < 0 or de < 0:
            raise ValueError("negative interval change")
        assert n-dc >= next_n >= 0 and n > 0
        if n-dc == 0:  # no at-risk and no events for lower extreme
            assert de == 0
        else:
            a *= F(next_n,n-dc)
        b *= F(n-de,n)
        cum += de
        rows.append(dict(enter_at_risk=n, leave_at_risk=next_n, delta_censored=dc,
                         delta_event=de, cumulative_event=cum, min_KM=float(a),
                         max_KM=float(b), max_KM_exact=str(b), upper_bound_without_interim=1-cum/r[0]))
    return rows


def nearest_whole_range(p):
    return F(2*p-1,200), F(2*p+1,200)


def check_round_bounds(r, c, p, index):
    row = km(r,c)[index]
    lower, upper = nearest_whole_range(p)
    row.update(published_percent=p,
               overlaps_wide_rounding=row["max_KM"] >= float(lower)
                                      and row["min_KM"] <= float(upper))
    return row


def geometric_center_range(lo, hi, unit=.01):
    return [sqrt((lo-unit/2)*(hi-unit/2)),sqrt((lo+unit/2)*(hi+unit/2))]


def run():
    ca, q, g = (D[x] for x in ("CAIRO6","PRODIGE7","PROPHYLOCHIP"))
    x,y=ca["phase2_major_postoperative"]
    n,m=ca["phase2_analyzed"]
    ca2=crude(x,n,y,m)
    ca3=crude(ca["phase3_90d_major_postoperative"][0],ca["phase3_90d_population"][0],
              ca["phase3_90d_major_postoperative"][1],ca["phase3_90d_population"][1])
    assert [round(v) for v in ca2["rates_percent"]] == ca["phase2_major_postoperative_pub_percent"]
    assert ca["wcjd_phase2_reported_arm_order_percent"] == list(reversed(ca["phase2_major_postoperative_pub_percent"]))
    assert round(ca2["Pearson_two_sided"],2) == ca["phase2_pub_p"]
    assert round(ca2["crude_RR"],2) == ca["phase2_pub_RR"]
    assert [round(v,2) for v in ca2["log_Wald_CI95"]] == ca["phase2_pub_RR_CI"]
    assert [round(v) for v in ca3["rates_percent"]] == ca["phase3_90d_pub_percent"]
    rc=ca["radiologic_PCI"]
    resp=rc["classes"]
    assert sum(resp)==34 and sum(resp[:3])==rc["N"]
    assert sum(resp[:2])==rc["objective_response"]
    assert [round(100*k/rc["N"]) for k in resp] == rc["printed_percent"]
    assert round(100*sum(resp[:2])/rc["N"])==rc["pub_ORR_percent"]
    assert sum(ca["RECIST"]["classes_where_N_reported"])==ca["RECIST"]["N"]
    assert round(100*ca["pathology"]["major_response"]/ca["pathology"]["N"])==ca["pathology"]["pub_percent"]
    body=ca["phase2_table2_grade4_intra_abdominal_abscess"]
    nested=ca["phase2_table2_grade4_abscess_reoperations"]
    assert sum(body[:2])>body[2] and sum(nested[:2])==nested[2]
    ca_result={"phase2_severe_postoperative_morbidity":ca2,"phase3_90day_severe_postoperative_morbidity":ca3,
              "WCJD_printed_II_arm_percentages":ca["wcjd_phase2_reported_arm_order_percent"],
              "radiologic_PCI":{"class_count_sum":sum(resp),"first_three_count_sum":sum(resp[:3]),"evaluated":rc["N"],
                  "printed_percentage_sum":sum(rc["printed_percent"]),
                  "objective_percent":100*rc["objective_response"]/rc["N"],"objective_if_all_34":100*rc["objective_response"]/sum(resp)},
              "pathologic_major_percent":100*ca["pathology"]["major_response"]/ca["pathology"]["N"],
              "grade4_abscess":[sum(body[:2]),body[2]],"grade4_abscess_reoperations":[sum(nested[:2]),nested[2]]}

    p,u = q["Table2_PCI_counts"],q["Figure3_PCI_denominators"]
    d=q["Figure3_PCI_events"]
    arm=q["final_randomized"]
    assert p==list(reversed(u)) and p!=u
    assert list(map(sum,u))==arm and list(map(sum,p))==list(reversed(arm))
    assert list(map(sum,d))==q["final_deaths"]
    assert q["Table2_resection_counts"]==q["Figure3_resection_denominators"]
    assert list(map(sum,q["Table2_resection_counts"]))==arm
    lower,upper=geometric_center_range(*q["ASCO2018_RFS_CI"])
    assert lower>q["ASCO2018_RFS_HR"]+.005
    hist=q["systemic_oxaliplatin_history_counts"]
    pre=q["preoperative_oxaliplatin_counts"]
    q_result={"PCI_direct_matches":sum(a==b for left,right in zip(p,u) for a,b in zip(left,right)),
              "PCI_arm_swapped_matches":sum(a==b for left,right in zip(p,reversed(u)) for a,b in zip(left,right)),
              "PCI_table_sums":list(map(sum,p)),"PCI_figure_sums":list(map(sum,u)),"figure_death_sums":list(map(sum,d)),
              "resection_cross_location_control_matches":4,
              "p_contrast_inside_PCI_level_vs_whole_PCI_variable":{"subgroup_HR_CI":[q["Figure3_11_15_OS_HR"],*q["Figure3_11_15_OS_CI"]],"published_PCI_variable_p":q["Figure3_PCI_variable_p"]},
              "systemic_history_percent_from_all":[100*x/y for x,y in zip(hist,arm)],
              "preoperative_percent_using_treated":[100*x/y for x,y in zip(pre,q["preoperative_systemic_received"])],
              "preoperative_percent_using_randomized":[100*x/y for x,y in zip(pre,arm)],
              "ASCO2018_RFS_interval_geometric_center_range": [lower,upper],
              "ASCO2018_RFS_printed_point_rounding_range":[q["ASCO2018_RFS_HR"]-.005,q["ASCO2018_RFS_HR"]+.005],
              "recruitment_elapsed_days":(date.fromisoformat(q["publication_recruitment"][1])-date.fromisoformat(q["publication_recruitment"][0])).days}

    st=g["baseline_risk_strata_counts"]
    assert list(map(sum,st))==g["randomized"]
    metastases=[sum(x[1:]) for x in st]
    assert sum(metastases)==97
    assert g["macroscopic_positive"]-g["histology_positive"]==g["macroscopic_not_confirmed_by_pathology"]
    numerators=[g[x] for x in ("grade3_4_all","grade3_4_intra_abdominal","grade3_4_haematologic")]
    rates=[100*x/g["surgeries"] for x in numerators]
    assert [round(x) for x in rates]==g["body_pub_percent"]
    assert [y==round(x) for x,y in zip(rates,g["abstract_pub_percent"])]==[True,False,True]
    gt={"metastases_previously_resected_by_arm":metastases,"metastases_previously_resected_total":sum(metastases),
        "any_message_FOLFOX_or_XELOX":sum(g["FOLFOX_or_XELOX"]),"another_regimen_total":sum(g["other_adjuvant"]),
        "macroscopic_positive_percent":100*g["macroscopic_positive"]/g["surgeries"],
        "histology_positive_percent":100*g["histology_positive"]/g["surgeries"],
        "actual_HIPEC_vs_second_look": [g["actual_HIPEC"],g["surgeries"]],
        "grade3_4_postoperative_rates_percent":rates}
    for endpoint in ("DFS","OS"):
        for arm_i in (0,1):
            r = g[endpoint+"_risk"][arm_i]
            c = g[endpoint+"_parentheses"][arm_i]
            p3,p5 = [g[endpoint+"_"+time+"_published_percent"][arm_i] for time in ("36m","60m")]
            rows=km(r,c)
            gt[endpoint+"_arm"+str(arm_i)]={"intervals":rows,
                "three_year":check_round_bounds(r,c,p3,2),
                "five_year":check_round_bounds(r,c,p5,4)}
    for k in ("DFS_arm0","DFS_arm1","OS_arm0","OS_arm1"):
        assert gt[k]["three_year"]["overlaps_wide_rounding"]
        assert gt[k]["five_year"]["overlaps_wide_rounding"] == (k!="DFS_arm0")
    r,c=g["DFS_risk"][0],g["DFS_parentheses"][0]
    assert gt["DFS_arm0"]["five_year"]["cumulative_event"]==47
    gt["alternative_if_parentheses_were_single_interval_censor_counts"]= [r[0]-rr-sum(c[:i+1]) for i,rr in enumerate(r)]
    a=gt["alternative_if_parentheses_were_single_interval_censor_counts"]
    assert a[3:]==[31,23,17]
    # Hold every published 0..4 year field fixed; try all feasible ending cumulative censor counts.
    cands=[]
    for ending_cens in range(c[-2], c[-2]+r[-2]-r[-1]+1):
        cs=c[:-1]+[ending_cens]
        candidate=check_round_bounds(r,cs,g["DFS_60m_published_percent"][0],4)
        if candidate["overlaps_wide_rounding"]:
            cands.append([ending_cens,candidate])
    assert [e for e,row in cands]==[26]
    assert nearest_whole_range(53)[0] <= F(gt["DFS_arm0"]["intervals"][2]["max_KM_exact"]) <= nearest_whole_range(53)[1]
    assert nearest_whole_range(49)[0] <= F(cands[0][1]["max_KM_exact"]) <= nearest_whole_range(49)[1]
    gt["censor_candidate_if_only_last_cell_changes"]=cands
    return {"status":"PASS","CAIRO6":ca_result,"PRODIGE7":q_result,"PROPHYLOCHIP":gt}


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--compact",action="store_true")
    opt=ap.parse_args()
    print(json.dumps(run(),ensure_ascii=False,indent=None if opt.compact else 2,sort_keys=True))
