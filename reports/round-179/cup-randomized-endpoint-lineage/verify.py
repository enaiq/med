#!/usr/bin/env python3
"""Only aggregate printed clinical numbers. No external packages, access or input beyond the companion JSON."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import ceil, comb, exp, sqrt
from pathlib import Path
from statistics import NormalDist


def bin(s):
    d = Decimal(s)
    delta = (Decimal(10) ** d.as_tuple().exponent) / 2
    return float(d-delta), float(d+delta)


def poss(n, pct):
    d = Decimal(pct)
    step = Decimal(10) ** d.as_tuple().exponent
    return [k for k in range(n+1)
            if (Decimal(100*k)/n).quantize(step, rounding=ROUND_HALF_UP) == d]


def out_float(x, digits=8):
    return round(x, digits)


def root(fn, target, hi, increasing=False):
    lo = 0.0
    for _ in range(75):
        mid = (lo+hi)/2
        if (fn(mid) < target) == increasing:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def pois_cdf(k, lam):
    if k < 0:
        return 0.0
    v = exp(-lam)
    s = v
    for i in range(1, k+1):
        v *= lam/i
        s += v
    return s


def poisson_lambdas(k):
    hi = max(30, 2*(k+10))
    return (0.0 if not k else root(lambda x: pois_cdf(k-1,x), .975, hi),
            root(lambda x: pois_cdf(k,x), .025, hi))


def cp(n,k):
    def cdf(top,p):
        return sum(comb(n,j) * p**j * (1-p)**(n-j) for j in range(top+1))
    return (0.0 if not k else root(lambda p: cdf(k-1,p),.975,1.0),
            1.0 if k == n else root(lambda p: cdf(k,p),.025,1.0))


def intersection(intervals):
    return max(i[0] for i in intervals), min(i[1] for i in intervals)


def infer_time(vals, factors):
    printed_t, n, point, ll, ul = vals
    constraints = [bin(printed_t)]
    for printed, events in zip((point,ll,ul), (n,*factors)):
        a,b = bin(printed)
        if a*b <= 0:
            return {"compatible": False, "reason": "row boundary interval includes zero"}
        if a*events < 0 and b*events < 0:
            return {"compatible": False, "reason": "opposite signs"}
        constraints.append(tuple(sorted((100*events/a,100*events/b))))
    low,high = intersection(constraints)
    return {"compatible":low < high,"time_intersection_or_gap":[out_float(low),out_float(high)]}


def verify(a):
    hp = a["hayashi2019"]
    f = a["fudan"]
    g = a["gefca"]
    c = a["cupisco"]
    fl = c["flow"]
    er = c["eudract_response"]
    d = {}
    d["trial_lineage"] = {
        "hayashi_efficacy_total":sum(hp["n_efficacy"]),
        "hayashi_randomized_minus_efficacy":hp["n_randomized_with_sufficient_material"]-sum(hp["n_efficacy"]),
        "hayashi_p_swap_exact":hp["jco_p"][::-1] == hp["china_oncology_2023_p"],
        "hayashi_china_2024_and_bjcancer_2019_p_positive_controls":
            hp["jco_p"] == hp["china_oncology_2024_p"] == hp["pku_cancer_2019_p"],
        "gefcapi_randomized":sum(g["randomized"]),
        "gefcapi_start_precedes_fudan":g["start"] < f["start"],
        "gefcapi_central_pfs_in_site_specific_then_empirical_order":g["central_pfs"][::-1],
        "fudan_randomized":sum(f["randomized"]),
        "fudan_safety_total":sum(f["safety"]),
        "fudan_safety_severity_percent":[out_float(100*k/n) for k,n in zip(f["severity_counts"],f["safety"])]
    }
    d["cupisco_flow_percent"] = {
        "enrolled_of_screened":out_float(100*fl["enrolled"]/fl["screened"]),
        "completed_of_enrolled":out_float(100*fl["completed_induction"]/fl["enrolled"]),
        "control_of_completed":out_float(100*fl["disease_control"]/fl["completed_induction"]),
        "control_of_enrolled":out_float(100*fl["disease_control"]/fl["enrolled"]),
        "randomized_of_enrolled":out_float(100*fl["randomized"]/fl["enrolled"]),
        "gap_percentage_points_control_completed_vs_enrolled":out_float(100*fl["disease_control"]*
           (1/fl["completed_induction"]-1/fl["enrolled"])),
        "randomized_from_arms":sum(fl["randomized_arms"]),
        "gap_between_control_and_randomized":fl["disease_control"]-fl["randomized"]
    }
    d["eudract_version_totals"] = [{
        "version":v["v"],
        "total_from_category1_plus_category2":sum(v["pfs_n"])+v["cat2_display"],
        "same_as_display_total":sum(v["pfs_n"])+v["cat2_display"] == v["total_display"],
        "os_number_analysed_display_total":sum(v["os_analyzed_display"]),
        "pfs_number_analysed_total":sum(v["pfs_n"]),
        "labelled_pfs_minus_os_analysis_count":sum(v["pfs_n"])-sum(v["os_analyzed_display"]),
        "pfs_medians":v["pfs_medians"],"os_medians":v["os_medians"]
    } for v in c["eudract_rows"]]
    d["response_grid_positive_control"] = []
    for j,n in enumerate(er["denominators"]):
        hits = {l:poss(n,p) for l,p in zip(er["labels"],er["by_group"][j])}
        assert all(len(x)==1 for x in hits.values())
        ks = {l:x[0] for l,x in hits.items()}
        n_or = sum(ks[l] for l in ("CR","PR"))
        n_dc = sum(ks[l] for l in ("CR","PR","SD","NA"))
        d["response_grid_positive_control"].append({
            "arm":j,"denominator":n,"integer_counts":ks,"count_sum":sum(ks.values()),
            "orr_count":n_or, "orr_rate":out_float(100*n_or/n),"orr_is_dor_n":n_or==er["dor_denominators"][j],
            "dcr_count":n_dc,"dcr_integer_candidates":poss(n,er["dcr"][j]),"dcr_rate":out_float(100*n_dc/n),
            "dcr_equal_tail_binomial_percent":[out_float(100*x) for x in cp(n,n_dc)],
            "dcr_printed_ci":er["dcr_ci"][j],
            "dcr_without_NA_percent":out_float(100*(n_dc-ks["NA"])/n)
        })
    z = NormalDist().inv_cdf(.975)
    rows = []
    for label,*arms in a["table2_first_occurrence"]:
        for j,vals in enumerate(arms):
            ts,k,point,l,u=vals
            scale = 100/float(ts)
            q = poisson_lambdas(k)
            r = {"id":label,"arm":j,"printed":vals,"rate_per_100py_at_printed_time":out_float(scale*k),
                 "equal_tail_poisson_at_printed_time":[out_float(scale*v) for v in q]}
            if k>0:
                w = k-z*sqrt(k),k+z*sqrt(k)
                r.update({"wald_at_printed_time":[out_float(scale*v) for v in w],
                          "wald_joint_rounding":infer_time(vals,w),
                          "equal_tail_poisson_joint_rounding":infer_time(vals,q)})
            rows.append(r)
    scored = [r for r in rows if r["printed"][1]>0]
    d["incidence_intervals"]={"cells":len(rows),"n_nonzero_scored":len(scored),
        "wald_joint_rounding_compatible":sum(r["wald_joint_rounding"]["compatible"] for r in scored),
        "equal_tail_poisson_joint_rounding_compatible":
          sum(r["equal_tail_poisson_joint_rounding"]["compatible"] for r in scored),"rows":rows}
    assert d["trial_lineage"]["hayashi_p_swap_exact"]
    assert d["trial_lineage"]["hayashi_china_2024_and_bjcancer_2019_p_positive_controls"]
    assert all(r["count_sum"]==r["denominator"] and r["orr_is_dor_n"] and r["dcr_integer_candidates"]==[r["dcr_count"]] for r in d["response_grid_positive_control"])
    assert all(v["same_as_display_total"] for v in d["eudract_version_totals"])
    return d


if __name__ == "__main__":
    a=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    print(json.dumps(verify(a),sort_keys=True,indent=2))
