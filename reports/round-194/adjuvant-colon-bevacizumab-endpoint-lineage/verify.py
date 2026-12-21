import itertools
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

x = json.loads((Path(__file__).resolve().parent / "source-values.json").read_text(encoding="utf-8"))
D = Decimal

def window(value):
    v = D(value)
    radius = D(10) ** v.as_tuple().exponent / 2
    return v - radius, v + radius

def nearest(value, decimals):
    return str(D(value).quantize(D(10) ** -decimals, rounding=ROUND_HALF_UP))

def rate(a, b):
    return nearest(D(100) * a / b, 2)

q = x["quasar2"]
cs, meeting, final, bj = map(q.get, ("csco", "congress", "lancet", "bjcancer"))
count = final["n_control"] + final["n_exp"]
assert count == cs["quoted_n"] == meeting["described_randomized"] == bj["assessable"] == 1941
assert final["enrolled"] == bj["enrolled"] == 1952
assert (cs["mss_hr"], cs["msi_hr"], cs["msi_p"]) == (meeting["mss_hr"], meeting["msi_hr"], meeting["msi_p"])
assert (meeting["dfs_hr"], meeting["dfs_p"]) == (final["dfs_hr"], final["dfs_p"]) == (bj["dfs_hr"], bj["dfs_p"])
assert final["dfs_3yr"] == bj["dfs_3yr"]
quasar_gap = window(cs["dfs_hr"])[0] - window(meeting["dfs_hr"])[1]
quasar_lancet_upper_gap = window(cs["dfs_hr"])[0] - window(final["dfs_ci"][1])[1]
mss_p_gap = window(meeting["mss_p"])[0] - window(cs["mss_p"])[1]
assert quasar_gap == D("0.485") and quasar_lancet_upper_gap == D("0.295")
assert mss_p_gap == D("0.00395")

a = x["avant"]
ao, tab, meta, late = map(a.get, ("original", "oki", "meta", "s_avant"))
n = dict(zip("ABC", ao["stage_iii"]))
assert len(set(n.values())) == 3
maps = []
for p in itertools.permutations("ABC"):
    if all(row[2] == n[k] for row, k in zip(tab["rows"], p)):
        maps.append(dict(zip((row[1] for row in tab["rows"]), p)))
assert maps == [{"B":"A","C":"B","A":"C"}] and all(k != v for k,v in maps[0].items())
assert {row[0]: tuple(row[1:]) for row in meta["rows"]} == {
    maps[0][row[1]]: tuple(row[2:]) for row in tab["rows"]
}
assert tab["dfs_printed_a_vs_c_hr"] == ao["dfs_hr"][0]
assert nearest(tab["dfs_printed_a_vs_c_p"], 2) == ao["dfs_p"][1]
assert nearest(tab["dfs_printed_a_vs_c_p"], 2) != ao["dfs_p"][0]
assert (tab["os_hr"], tab["os_p"]) == (ao["os_hr"][0], ao["os_p"][0])
assert ao["stage_iii"] == late["stage_iii"]
assert sum(late["deaths"]) == late["overall_deaths"]
psep = window(tab["dfs_printed_a_vs_c_p"])[0] - window(ao["dfs_p"][0])[1]
assert psep == D("0.3675")
# A conservative interval using the conventional log-Wald endpoint-to-SE formula.
hr_l, hr_u = map(float, window(ao["dfs_hr"][0]))
lo_l, lo_u = map(float, window(ao["dfs_ci"][0][0]))
hi_l, hi_u = map(float, window(ao["dfs_ci"][0][1]))
se_min = (math.log(hi_l)-math.log(lo_u))/(2*1.959963984540054)
se_max = (math.log(hi_u)-math.log(lo_l))/(2*1.959963984540054)
p_bounds = (math.erfc(math.log(hr_u)/(se_min*math.sqrt(2))), math.erfc(math.log(hr_l)/(se_max*math.sqrt(2))))
assert p_bounds[1] < float(window(tab["dfs_printed_a_vs_c_p"])[0])

c = x["c08"]
ce, cy, st, cr, cq = map(c.get, ("early_jco","later_jco","safety_2009","csco","chongqing_consensus"))
assert sum(st["randomized"]) == cr["enrolled"]
assert cr["early_hr"] == ce["early_dfs_hr"] and cr["early_ci"] == ce["early_dfs_ci"]
assert (ce["dfs_hr"],ce["dfs_ci"],ce["dfs_p"]) == (cq["ref_18_dfs_hr"],cq["ref_18_dfs_ci"],cq["ref_18_dfs_p"])
assert cy["analyzed"] - ce["analyzed"] == 1

out = {
    "quasar2":{
      "enrolled_minus_assessable":final["enrolled"] - count,
      "arm_total_assessable":count,
      "dfs_hr_difference":str(D(cs["dfs_hr"])-D(meeting["dfs_hr"])),
      "dfs_hr_rounding_gap":str(quasar_gap),
      "csco_point_vs_lancet_ci_upper_rounding_gap":str(quasar_lancet_upper_gap),
      "mss_reported_p_ratio":format(D(meeting["mss_p"])/D(cs["mss_p"]), "f"),
      "mss_p_rounding_gap":str(mss_p_gap),
      "lancet_vs_meeting_armwise_3yr_percentage_point_delta":[str(D(v)-D(w)) for v,w in zip(final["dfs_3yr"],meeting["dfs_3yr"])]
    },
    "avant":{
      "original_map":n, "unique_oki_printed_regimen_to_original_arm_by_n":maps[0],
      "oki_printed_letter_to_original_arm_by_n":{r[0]:maps[0][r[1]] for r in tab["rows"]},
      "original_stage_iii_sum":sum(n.values()),"original_other_itt_count":ao["itt"]-sum(n.values()),
      "safety_total_different_population":sum(ao["safety"]),
      "dfs_p_rounded_oki_to_2dp":nearest(tab["dfs_printed_a_vs_c_p"],2),
      "dfs_p_same_label_rounding_gap":str(psep),
      "dfs_p_conditional_log_wald_range":[round(p,6) for p in p_bounds],
      "s_avant_deaths_sum":sum(late["deaths"]),
      "s_avant_crude_death_percentages":[rate(d,k) for d,k in zip(late["deaths"],late["stage_iii"])]
    },
    "c08":{
      "randomized":sum(st["randomized"]), "phase_iii_first_efficacy":ce["analyzed"],
      "phase_iii_long_efficacy":cy["analyzed"],
      "randomized_minus_first_efficacy":sum(st["randomized"])-ce["analyzed"],
      "randomized_minus_long_efficacy":sum(st["randomized"])-cy["analyzed"],
      "same_early_hr_digits":cr["early_hr"] == ce["early_dfs_hr"]
    }
}
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
