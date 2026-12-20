#!/usr/bin/env python3
"""Restore group order and check distinct printed aggregate publication fields."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

raw = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
d = Decimal
w, b = raw["PRO22"], raw["SYSU19"]
o, e, u = raw["I98"], raw["I23"], raw["I05"]

def ordered(field):
    m = dict(zip(field["group_order"], field["os_pct"]))
    assert set(m)=={"T","R"}
    return [m["T"],m["R"]]

def gap(ordered_arm_results):
    return str(d(ordered_arm_results[0])-d(ordered_arm_results[1]))

def integer_round(values):
    return [str(d(a).quantize(d("1"),rounding=ROUND_HALF_UP)) for a in values]

def no_overlap(a, b):
    a,b = d(a),d(b)
    return str(max(d(0),abs(a-b)-d("0.55")))

m = w["NPC9902"]
cp = raw["NPC9902"]
prose, tbl = ordered(m["prose"]), ordered(m["table"])
p1, t1 = ordered(w["NPC9901"]["prose"]), ordered(w["NPC9901"]["table"])
assert m["n_mother"]==cp["original_n"]==189 and cp["original_mother_group_count"]==4
assert m["prose"]["os_pct"]==m["table"]["os_pct"]==["87","83"]
assert m["prose"]["group_order"]!=m["table"]["group_order"]
assert prose==["83","87"] and tbl==["87","83"]
assert tbl==[cp["independent_2018_pair"][k] for k in ("T","R")]
assert tbl[0]==cp["independent_lee_2018_table"]["same_stratum"]["T"]
assert m["table"]["p"]==cp["independent_lee_2018_table"]["same_stratum"]["p"]
assert p1==t1==["68","64"]
ch = raw["Chan05"]
assert w["Chan05"]["n"]==ch["n"]==350
assert b["Chan05"]["os_pct"]==ch["os_pct"]
assert b["Chan05"]["os_p"]==ch["os_adjusted_p"]
assert integer_round(ch["os_pct"])==["70","59"]
assert [no_overlap(a,b) for a,b in zip(w["Chan05"]["os_pct"],ch["os_pct"])]==["1.15","0"]
assert sum(o["primary_eligible_arms"])==147
assert 147<o["secondary_os_n"]<o["registered"]
assert w["I98_row"]["year_label"]==b["I98_row"]["year_label"]==1998
assert w["I98_row"]["time_years"]==b["I98_row"]["time_years"]==u["time_years"]==5 and o["time_years"]==3
assert w["I98_row"]["os_pct"]==b["I98_row"]["os_pct"]==u["os_pct"]
assert b["I98_row"]["pfs_labeled_pct"]==u["dfs_pct"]
assert o["primary_os_p"]==e["primary_os_p"]=="0.005"
print(json.dumps({
 "output_group_order":["T","R"],
 "NPC9902_prose_os_pct":prose,
 "NPC9902_table_and_independent_os_pct":tbl,
 "NPC9902_contrasts_percentage_points": { "prose":gap(prose),"table":gap(tbl),
     "table_minus_prose":str(d(gap(tbl))-d(gap(prose)))},
 "NPC9901_adjacent_positive_control_prose_and_table_ordered_pct":[p1,t1],
 "NPC9901_contrast_percentage_points_both":gap(t1),
 "Chan_350":{
     "printed_PRO22_os":w["Chan05"]["os_pct"],"Chan_and_SYSU19_os":ch["os_pct"],
     "ordinary_integer_rounding_of_Chan_os":integer_round(ch["os_pct"]),
     "print_interval_gaps_percentage_points":[no_overlap(a,b) for a,b in zip(w["Chan05"]["os_pct"],ch["os_pct"])]
 },
 "Intergroup_0099_original_registered":o["registered"],
 "Intergroup_0099_original_eligible_for_primary":sum(o["primary_eligible_arms"]),
 "Intergroup_0099_original_secondary_survival":o["secondary_os_n"],
 "Intergroup_0099_primary_three_year_p_in_both_jco_versions":o["primary_os_p"],
 "Intergroup_0099_reported_follow_up_five_year_os":u["os_pct"],
 "Intergroup_0099_five_year_dfs_and_later_pfs_column_share_values":u["dfs_pct"]
}, indent=2, ensure_ascii=False))
