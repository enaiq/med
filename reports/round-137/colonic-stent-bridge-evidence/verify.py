#!/usr/bin/env python3
"""Offline consistency checks for published aggregate values."""
import json
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import atan, cos, erfc, exp, lgamma, log, pi, sqrt
from pathlib import Path


def bin_percent(a, n):
    return round(100.0 * a / n, 9)


def pct_count(n, printed):
    lo, hi = Fraction(str(printed)) - Fraction(1, 20), Fraction(str(printed)) + Fraction(1, 20)
    return [z for z in range(n + 1) if lo <= Fraction(100 * z, n) < hi]


def sample_denoms(k, printed, cap):
    return [n for n in range(max(k, 1), cap + 1) if k in pct_count(n, printed)]


def chisq(a, n, b, m):
    chi = (n + m) * (a * m - b * n)**2 / (n * m * (a + b) * (n + m - a - b))
    return [round(chi, 9), round(erfc(sqrt(chi / 2)), 10)]


def t_stat(x, y, n, m, pooled):
    a, s = x
    b, t = y
    if pooled:
        var = (((n - 1) * s*s + (m - 1) * t*t) / (n + m - 2)) * (1/n + 1/m)
    else:
        var = s*s/n + t*t/m
    return (a-b) / sqrt(var)


def t_round_bounds(x, y, n, m, pooled=True):
    f = [t_stat((a,s),(b,t), n, m, pooled)
         for a,s,b,t in product(*[(k-.005,k+.005) for k in (*x,*y)])]
    return [round(min(f), 9), round(max(f), 9)]


def student_tail(t, df):
    # Two-sided Student p: substitute theta=atan(t/sqrt(df)) into the tail integral.
    x = atan(abs(t)/sqrt(df))
    steps = 2048
    h = (pi/2 - x) / steps
    side = cos(x)**(df-1)
    for k in range(1, steps):
        side += (4 if k % 2 else 2)*cos(x+k*h)**(df-1)
    side += cos(pi/2)**(df-1)
    norm = 2 * exp(lgamma((df+1)/2)-lgamma(df/2))/sqrt(pi)
    return norm * h * side/3


def rr_iv(rows):
    pairs = []
    for r,l,h,*_ in rows:
        se=log(h/l)/(2*1.959963984540054)
        pairs.append((log(r),1/se**2))
    wt=sum(w for _,w in pairs)
    mu=sum(x*w for x,w in pairs)/wt
    return [round(exp(i),9) for i in (mu,mu-1.95996398454/sqrt(wt),mu+1.95996398454/sqrt(wt))]


def run(d):
    c,s,r=d["chaoyang"],d["shang"],d["trials"]
    old,new=c["head_82"],c["head_93"]
    event=c["stoma_counts_printed_93"]
    chi_82=chisq(event[0],old[0],event[1],old[1])
    chi_93=chisq(event[0],new[0],event[1],new[1])
    n_solve=[sample_denoms(k,v,cap) for k,v,cap in zip(event,c["stoma_rates_printed_93"],new)]
    wb={}; stat={}; p={}
    for label,ns in (("82",old),("93",new)):
        pstat=t_stat(*c["wait_group_m_sd"],*ns,True)
        stat[label]=[round(pstat,9),round(t_stat(*c["wait_group_m_sd"],*ns,False),9)]
        wb[label]=t_round_bounds(*c["wait_group_m_sd"],*ns)
        p[label]=student_tail(pstat,sum(ns)-2)
    assert n_solve==[[35],[47]]
    assert round(chi_82[0],3)==c["stoma_chi_printed_93"]
    assert round(chi_82[1],3)==c["stoma_p_printed_82"]
    assert wb["82"][0]<=c["wait_printed_t"]<=wb["82"][1]
    assert wb["93"][1]<c["wait_printed_t"]
    named=[n+m for _,n,m in s["table1_group_sizes"] if n is not None and m is not None]
    repeated=s["dutch_repeated"][1]+s["hong_kong_repeated"][1]+s["cui_shared"]
    assert (len(s["table1_group_sizes"]),len(named),sum(named),repeated)==(19,18,1042,126)
    missing=s["total_participant_entries"]-sum(named)
    assert missing==s["cost_analysis_n"]
    assert s["palliative_rr_ci_p"][0]<s["palliative_rr_ci_p"][1]<s["palliative_rr_ci_p"][2]
    assert s["total_recurrence"][:3]==s["curative_recurrence"][:3]
    assert s["total_recurrence"][3]!=s["curative_recurrence"][3]
    origin,excluded,kept=r["esco_initial"]
    assert origin-excluded==kept and pct_count(origin,r["esco_printed_exclusion_pct"])==[20]
    return {
      "chaoyang":{
          "stoma_integer_denominator_solutions":n_solve,
          "stoma_pct_82":[bin_percent(*a) for a in zip(event,old)],
          "stoma_pct_93":[bin_percent(*a) for a in zip(event,new)],
          "stoma_82_pearson_chi2_P":chi_82,"stoma_93_pearson_chi2_P":chi_93,
          "waiting_pooled_welch_t":stat,"waiting_pooled_t_rounding_interval":wb,
          "waiting_two_sided_pooled_p":p,
          "postoperative_stay_pooled_t_positive_control":{str(sum(ns)):round(t_stat(*c["stay_group_m_sd"],*ns,True),9) for ns in (old,new)},
          "laparoscopy_93_pearson_chi2_P":chisq(c["lap_93"][0],new[0],c["lap_93"][1],new[1]),
          "early_complications_93_pearson_chi2_P":chisq(c["complication_93"][0],new[0],c["complication_93"][1],new[1]),
      },
      "meta":{
          "known_rows":len(named),"all_rows":len(s["table1_group_sizes"]),"known_people_entries":sum(named),
          "subtotal_from_17_reports_plus_named_splits":s["official_count_statements"][0]+s["named_split_reports"],
          "implied_row_residual":missing,"documented_repeated_entries":repeated,
          "distinct_participant_upper_known_rows":sum(named)-repeated,
          "distinct_participant_upper_conditional_all_printed_total":s["total_participant_entries"]-repeated,
          "conditional_distinct_ceiling_if_cost_study_is_missing_row":s["total_participant_entries"]-repeated-s["cost_analysis_n"],
          "palliative_CI_geometric_center":round(sqrt(s["palliative_rr_ci_p"][1]*s["palliative_rr_ci_p"][2]),9),
          "recurrence_conditional_combined_log_iv":rr_iv([s["palliative_recurrence"],s["curative_recurrence"]]),
          "crest_curative_ER_table_one_difference":s["crest_rows"][0][1]-r["creST_curative"][1],
      },
      "trial_controls":{
          "ESCO_excluded_pct":bin_percent(excluded,origin),
          "ESCO_13_9_pct_numerators":[*pct_count(origin,r["esco_printed_exclusion_pct"])],
          "CREST_relief_of_attempted":bin_percent(r["creST_relieved"],r["creST_attempted"]),
          "CREST_relief_of_randomized_stent_arm":bin_percent(r["creST_relieved"],r["creST_final_randomized"][0]),
          "CREST_stoma_pearson_chi2_P":chisq(*r["creST_stomas"][0],*r["creST_stomas"][1]),
      }
    }


if __name__ == "__main__":
    p=ArgumentParser()
    p.add_argument("--source-values",type=Path,default=Path(__file__).parent/"source-values.json")
    a=p.parse_args()
    print(json.dumps(run(json.loads(a.source_values.read_text(encoding="utf-8"))),indent=2,sort_keys=True))
