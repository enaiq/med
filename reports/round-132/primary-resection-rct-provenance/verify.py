#!/usr/bin/env python3
"""Recompute directly from transcribed published aggregates (Python standard library)."""
import json
from math import ceil, comb, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

Z = NormalDist().inv_cdf(.975)

def meta(rows, random=False):
    effects = [row[1] for row in rows]
    ses = [row[2] for row in rows]
    w = [1 / s**2 for s in ses]
    sw = sum(w)
    m = sum(a * b for a, b in zip(w, effects)) / sw
    q = sum(a * (b - m)**2 for a, b in zip(w, effects))
    df = len(rows) - 1
    den = sw - sum(a * a for a in w) / sw
    tau2 = max(0, (q - df) / den) if random else 0
    ws = [1 / (s * s + tau2) for s in ses]
    sws = sum(ws)
    pooled = sum(a * b for a, b in zip(ws, effects)) / sws
    s = 1 / sqrt(sws)
    return {"hr_ci":[exp(pooled), exp(pooled - Z*s), exp(pooled + Z*s)],
            "w_pct":{row[0]:100*a/sws for row,a in zip(rows,ws)},
            "Q":q,"tau2":tau2,"df":df,
            "p_two_sided":2*NormalDist().cdf(-abs(pooled/s))}

def fisher(x,y,nx,ny):
    total = nx+ny
    deaths = x+y
    den = comb(total,deaths)
    num = lambda k: comb(nx,k)*comb(ny,deaths-k)
    observed = num(x)
    return sum(num(k) for k in range(max(0,deaths-ny),min(deaths,nx)+1)
               if num(k) <= observed) / den

def compute(d):
    p = d["park"]
    delta = .5 * 10**(-p["display_digits"])
    mx = p["reported_se"] + delta
    mx_ci = (log(p["ci"][1]+delta)-log(p["ci"][0]-delta))/(2*Z)
    rs = sum(p["randomized"])
    an = sum(p["evaluated"])
    park = {"rand_n":rs,"analysis_n":an,"SE_min_rand":2/sqrt(rs),
            "SE_min_analysis":2/sqrt(an),"SE_round_high":mx,
            "min_events_rounded_se":ceil(4/mx**2),
            "SE_max_after_ci_rounding":mx_ci,"min_events_rounded_ci":ceil(4/mx_ci**2),
            "max_information_randomized":rs/4,"min_information_rounded_se":1/mx**2}
    assert (park["min_events_rounded_se"],park["min_events_rounded_ci"]) == (106,108)
    assert mx < park["SE_min_rand"] and mx_ci < mx
    os_rows,pfs_rows = d["forest_os"],d["forest_pfs"]
    os = meta(os_rows,True)
    pfs = meta(pfs_rows)
    keep = lambda rows:[row for row in rows if not row[0].startswith("Ferrand")]
    pfs_without,os_without = meta(keep(pfs_rows)),meta(keep(os_rows),True)
    mr = d["printed_zh_meta"]
    assert [round(x,2) for x in os["hr_ci"]] == mr["os"]
    assert [round(x,2) for x in pfs["hr_ci"]] == mr["pfs"]
    assert [round(os["w_pct"]["Ferrand 2013"],1),round(pfs["w_pct"]["Ferrand 2013"],1)] == mr["ferrand_weights"]
    assert (round(os["Q"],2),round(pfs["Q"],2)) == (18.55,3.77)

    ip, hu, sy, ca, re = [d[k] for k in ("ipacs","huang","sync","cairo","recut")]
    ip_n = [sum(a) for a in ip["meta_sex"]]
    assert ip_n == list(reversed(ip["meta_n"])) and [sum(a) for a in ip["control_sex"]] == ip["meta_n"]
    assert sum(ip["not_in_safety"])==sum(ip["not_given_specified_chemotherapy"])+ip["not_resected_in_ptr"]
    hu_a, hu_b = [sum(hu[k]) for k in ("abstract_reasons","text_reasons")]
    hu_r = sum(hu["randomized"])
    assert (hu_a,hu_b,hu["enrolled"]-hu_r) == (54,52,54)
    assert sum(sy["arms"]) == 393 and sy["abstract_start_end"] != sy["final_start_end"]

    ec, nc = ca["early_control"]
    ep, np = ca["early_ptr"]
    ea, na = ca["ae_34_control"]
    eb, nb = ca["ae_34_ptr"]
    fprob=fisher(ec,ep,nc,np)
    fprob_ae=fisher(ea,eb,na,nb)
    a,b,c,e=ea,na-ea,eb,nb-eb
    n=a+b+c+e
    yates=n*max(0,abs(a*e-b*c)-n/2)**2/((a+b)*(c+e)*(a+c)*(b+e))
    yates_p=erfc(sqrt(yates/2))
    assert round(fprob,2)==.03 and round(yates_p,2)==.33
    assert sum(ca["final_randomized"])==206 and sum(ca["final_analyzed"])==204
    assert [round(100*ea/na),round(100*eb/nb)]==[72,65]
    return {
      "park_precision":park,
      "zh_figure2_os_printed_inputs_DL":os,
      "zh_figure3_pfs_printed_inputs_fixed":pfs,
      "os_delete_FFCD_keep_other_fig2_inputs":os_without,
      "pfs_delete_FFCD_keep_other_fig3_inputs":pfs_without,
      "zh_rct_table_label_n":sum(mr["rct_labeled_ns"]),
      "zh_rct_table_label_n_excluding_FFCD":sum(mr["rct_labeled_ns"])-d["ferrand"]["synchronous"],
      "ipacs":{"meta_sex_sum":ip_n,"correct_arm_counts":ip["meta_n"],"interim_event_share_pct":100*ip["interim_deaths"][0]/ip["interim_deaths"][1],
               "safety_total":sum(ip["randomized"])-sum(ip["not_in_safety"]),"randomized_total":sum(ip["randomized"])},
      "huang":{"abstract_reasons_total":hu_a,"results_reasons_total":hu_b,"flow_from_randomized":hu["enrolled"]-hu_r,
               "printed_reasons_gap":hu_a-hu_b,"randomized_total":hu_r},
      "sync":{"rand_n":sum(sy["arms"]),"both_med_os":sy["med_os"],"conference_window":sy["abstract_start_end"],"article_window":sy["final_start_end"]},
      "cairo":{"early_mortality_pct":[100*ec/nc,100*ep/np],
               "early_fisher_p":fprob,"grade_3_4_ae_fisher_p":fprob_ae,"grade_3_4_ae_yates_p":yates_p,
               "grade_3_4_ae_pct":[100*ea/na,100*eb/nb],
               "early_mortality_difference_pp":100*(ep/np-ec/nc),
               "median_os_versions_PTR_then_control":[ca["os_meeting_initial"],ca["os_meeting_corrected"],ca["os_final"]]},
      "recut_n":sum(re["its"])
    }

def main():
    values = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    print(json.dumps(compute(values),ensure_ascii=False,indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
