import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

DATA = json.loads((Path(__file__).resolve().parent / "source-values.json").read_text(encoding="utf-8"))
D = Decimal

def iter_delta(a, b):
    return [str(D(x)-D(y)) for x,y in zip(a,b)]

def window(s):
    x = D(s)
    rad = (D(10) ** x.as_tuple().exponent)/2
    return x-rad, x+rad

def compatible(a, b):
    lo, hi = window(a)
    lo2, hi2 = window(b)
    return max(lo,lo2) < min(hi,hi2)

def comparison_grid(target, choices):
    return {name: [compatible(a,b) for a,b in zip(target, row)] for name,row in choices.items()}

q = DATA["gog252"]
sgo, fig, cn, primary, comment = map(q.get, ("sgo_2016","figo_2018","cn_2019","jco_trial_2019","jco_comment_2019"))
assert len({tuple(sgo["whole_itt_median_pfs"]),tuple(fig["whole_itt_median_pfs"]),tuple(cn["whole_itt_median_pfs"])}) == 1
stageiii = [int(D(x).quantize(D(1), rounding=ROUND_HALF_UP)) for x in sgo["iii_no_visible_residual_median_pfs"]]
assert [min(stageiii),max(stageiii)] == list(map(int,fig["iii_no_gross_residual_approx"]))
assert fig["iii_no_gross_residual_approx"] == cn["iii_no_gross_residual_approx"]
assert cn["subgroup_endpoint_label"] != fig["endpoint_label"]
assert (comment["printed_pfs_hr"],comment["printed_pfs_ci"],comment["printed_median_os"]) == (primary["whole_itt_pfs_hr"],primary["whole_itt_pfs_ci"],primary["whole_itt_median_os"])
assert all(D(lo) < 1 < D(hi) for lo,hi in primary["whole_itt_pfs_ci"])
options = {
  "2016_whole":sgo["whole_itt_median_pfs"],
  "2016_II_III_limited":sgo["ii_iii_limited_residual_median_pfs"],
  "2016_III_no_visible_residual":sgo["iii_no_visible_residual_median_pfs"],
  "2019_whole":primary["whole_itt_median_pfs"],
  "2019_II_III_limited":primary["ii_iii_limited_median_pfs"],
  "2019_II_III_no_visible_residual":primary["ii_iii_no_gross_residual_median_pfs"]
}
grid = comparison_grid(comment["printed_median_pfs"], options)
assert grid["2019_whole"] == [True, False, False]
assert grid["2019_II_III_limited"] == [False, True, True]
assert not any(all(row) for row in grid.values())
assert sgo["total"] == primary["total"]
updates = q["figo_updates"]
assert updates["opening_subgroup_n_gt"] == fig["opening_subgroup_n_gt"] and updates["quoted_endpoint_label"] == fig["endpoint_label"]
figo_min_gap = fig["opening_subgroup_n_gt"] + 1 - primary["ii_iii_limited_residual"]
assert figo_min_gap == 121
g = DATA["gog172"]; g0,g1,g2 = map(g.get,("trial_2006","figo_2018","cn_2019"))
assert g0["randomized"] > g0["eligible"]
assert g0["include_equal_at_upper"] and g1["include_equal_at_upper"]
assert g0["residual_upper_cm"] == g2["included_residual_strict_less_cm"]
for key in ("median_pfs","median_os","pfs_p","os_p","experimental_completion_percent"):
    assert g0[key] == g2[key]

out = {
  "gog252":{
     "matched_2016_full_medians_in_cn_and_figo":True,
     "2019_minus_2016_full_pfs_median_months":iter_delta(primary["whole_itt_median_pfs"],sgo["whole_itt_median_pfs"]),
     "2016_III_R0_medians_nearest_integer":stageiii,
     "comment_match_by_same_named_arm_and_precision":grid,
     "comment_minus_2019_whole_months":iter_delta(comment["printed_median_pfs"],primary["whole_itt_median_pfs"]),
     "comment_minus_2019_II_III_limited_months":iter_delta(comment["printed_median_pfs"],primary["ii_iii_limited_median_pfs"]),
     "comment_hr_and_os_match_2019_whole":True,
     "each_whole_pfs_ci_contains_1":True,
     "full_minus_II_III_limited":primary["total"]-primary["ii_iii_limited_residual"],
     "figo_subgroup_wording_minimum_minus_2019_subgroup":figo_min_gap,
     "full_reported_progression_or_death_percent":round(100*primary["events_any_progression_or_death"]/primary["total"],6)
  },
  "gog172":{
     "randomized_minus_eligible":g0["randomized"]-g0["eligible"],
     "upper_1cm_original_includes_tie_zh_strict_label_excludes":True,
     "median_pfs_delta_months":str(D(g0["median_pfs"][0])-D(g0["median_pfs"][1])),
     "median_os_delta_months":str(D(g0["median_os"][0])-D(g0["median_os"][1]))
  }
}
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
