#!/usr/bin/env python3
"""Recompute public aggregate-table checks; Python 3 standard library only."""
import json
import math
from fractions import Fraction
from pathlib import Path

here = Path(__file__).resolve().parent
D = json.loads((here / "inputs.json").read_text())
z95 = 1.959963984540054


def ci(m, se):
    return [m-z95*se, m+z95*se]


def iv(pairs):
    """Fixed inverse variance and Cochran Q on given contrasts/variances."""
    w = [1/v for _, v in pairs]
    sw = sum(w)
    m = sum(k[0]*wi for k, wi in zip(pairs, w))/sw
    se = 1/math.sqrt(sw)
    q = sum(wi*(k[0]-m)**2 for k, wi in zip(pairs, w))
    c = sw - sum(wi**2 for wi in w)/sw
    tau2_dl = max(0.0, (q-(len(w)-1))/c) if c > 0 else 0.0
    return {"estimate":m, "se":se, "ci":ci(m,se), "q":q, "df":len(w)-1,
            "tau2_dl":tau2_dl, "weight_pct":[100*wi/sw for wi in w]}


def single(s):
    n1, m1, sd1, n0, m0, sd0 = s["data"]
    return m1-m0, sd1**2/n1 + sd0**2/n0


rows = D["silva_figure5"]
pairs = list(map(single, rows))
all_rows = iv(pairs)
all_rows["q_p"] = math.erfc(math.sqrt(all_rows["q"]/2)) + \
    math.sqrt(2*all_rows["q"]/math.pi)*math.exp(-all_rows["q"]/2)
groups = {block:iv([single(s) for s in rows if s["block"] == block])
          for block in ("combined_tau", "low_medium_tau")}
a,b = groups.values()
subgroup_q = (a["estimate"]-b["estimate"])**2/(a["se"]**2+b["se"]**2)
subgroup_p = math.erfc(math.sqrt(subgroup_q/2))
assert round(all_rows["estimate"], 2) == D["figure_printed"]["estimate"]
assert [round(v, 2) for v in all_rows["ci"]] == D["figure_printed"]["ci"]
assert round(all_rows["q_p"], 2) == D["figure_printed"]["q_p"]
assert round(subgroup_p, 2) == D["figure_printed"]["subgroup_p"]
assert all_rows["tau2_dl"] == 0
assert [round(v,1) for v in all_rows["weight_pct"]] == [s["printed_weight_pct"] for s in rows]
assert rows[0]["data"] == rows[2]["data"]
assert [sum(s["data"][i] for s in rows) for i in (0,3)] == D["figure_printed"]["n"]

mintun = D["mintun_primary"]
sims = D["sims_primary"]["combined_tau"]
published_width = mintun["ci"][1]-mintun["ci"][0]
fit_width = ci(pairs[0][0], math.sqrt(pairs[0][1]))
unique_people = sum(mintun["n"])+sum(sims["week76_observed_n"])
duplicate_n = sum(D["figure_printed"]["n"])-unique_people
assert duplicate_n == sum(D["sims_primary"]["low_medium_tau"]["week76_observed_n"]) + sum(mintun["n"])
like_primary = iv([(t["contrast"],t["contrast_se"]**2) for t in (mintun,sims)])

a,n,c,m = D["headache"]["sims"]
rr = (a/n)/(c/m)
se = math.sqrt(1/a-1/n+1/c-1/m)
log_rr = math.log(rr)
headache = {"rr":rr, "ci":[math.exp(x) for x in ci(log_rr,se)],
            "p_two_sided_log_wald":math.erfc(abs(log_rr/se)/math.sqrt(2)),
            "interdrug_meta_regression_p":D["headache"]["tonagawa_interdrug_p"]}
assert [round(v,2) for v in [rr,*headache["ci"]]] == D["headache"]["tonagawa_within_donanemab_rr_ci"]
aria = []
for row in D["aria"]:
    a,n,c,m = row["counts"]
    rd = Fraction(a,n)-Fraction(c,m)
    r = {"outcome":row["outcome"],"ard_pp":float(rd*100), "rd_exact":str(rd),"reciprocal_risk_difference":float(1/rd)}
    if "hta_ard_pp" in row:
        assert round(r["ard_pp"],1) == row["hta_ard_pp"]
        r["hta_nnh"] = row["hta_nnh"]
        assert math.ceil(1/rd) != row["hta_nnh"]
    aria.append(r)
out = {"forest_per_row":[{"estimate": m, "independent_se_using_printed_sd":math.sqrt(v),
                          "ci":ci(m,math.sqrt(v))} for m,v in pairs],
       "forest_as_printed":all_rows,"forest_subgroups":groups,"forest_between_subgroup_q":subgroup_q,
       "forest_between_subgroup_p":subgroup_p,
       "mintun_ci_width_ratio_registered_over_forest":published_width/(fit_width[1]-fit_width[0]),
       "mintun_duplicate_weight_pct":all_rows["weight_pct"][0]+all_rows["weight_pct"][2],
       "forest_n_audit":{"row_entry_n":sum(D["figure_printed"]["n"]),
                         "distinct_trials_with_full_trial_forest_row_n":unique_people,
                         "overlap_entries":duplicate_n,"overlap_entry_fraction":duplicate_n/sum(D["figure_printed"]["n"])},
       "illustrative_iv_of_two_nonoverlapping_registered_combined_contrasts":like_primary,
       "headache":headache, "aria":aria,
       "hta": {"printed_sr_meta":D["hta_review_versions"]["printed_sr_meta"],
               "upper_bound_unique_version_families_after_one_verified_link":D["hta_review_versions"]["printed_sr_meta"]-1}}
print(json.dumps(out, ensure_ascii=False, indent=2, allow_nan=False))
