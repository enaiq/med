#!/usr/bin/env python3
"""Reproduce public mixed-register comparisons without patient-level data."""
from json import loads
from pathlib import Path
from math import log
from statistics import NormalDist

data = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
v = data["public_values"]
g = v["global_pfs"]
w = v["whole_body_pfs_with_brain_history"]
u = v["whole_body_pfs_without_brain_history"]
d = v["cn_brain_statement"]
i = v["interim_os"]
j = v["final_os"]
k = v["final_icpfs_history"]
s = v["final_os_by_history"]
def fingerprint(a):
    return a["hr"],tuple(a["ci"])
def cols(*arrays):
    return [sum(xs) for xs in zip(*arrays)]
assert data["trial"]["n"] == [429,429,216] and sum(data["trial"]["n"]) == 1074
assert cols(w["n"],u["n"]) == g["n"]
assert cols(w["events"],u["events"]) == g["events"]
assert fingerprint(d) == fingerprint(u) != fingerprint(w)
assert d["p"] == u["p_reported_by_sponsor"]
assert g["n"] == cols(s["with_history"]["n"],s["without_history"]["n"])
assert k["n"] == s["with_history"]["n"] and k["n"] != w["n"]
assert fingerprint(k) not in (fingerprint(w),fingerprint(u),fingerprint(s["without_history"]))
assert fingerprint(v["cn_annual_os_statement"]) == fingerprint(i)
assert i["ci"][0] < 1 < i["ci"][1] and i["p_esmo"] > 0.05
assert j["ci"][1] < 1 and j["p"] < j["alpha_two_sided"]
def approx_2s_wald(row):
    lo,hi = map(log,row["ci"])
    z = abs(log(row["hr"]))/( (hi-lo)/(2*NormalDist().inv_cdf(.975)) )
    return 2*NormalDist().cdf(-z)
print("Early whole-body PFS: n by history",w["n"],"and",u["n"],"events union",cols(w["events"],u["events"]))
print("Pub. label fingerprint",fingerprint(d),"matches only the no-history PFS row in that comparison")
print("History and no history medians, month:",w["med"],u["med"])
print("Interim and final full-group OS; P shown:",i["p_esmo"],j["p"])
print("Illustrative Wald P from rounded HR and CIs (not protocol tests):",*[round(approx_2s_wald(a),6) for a in (i,j)])
print("Later intracranial PFS, hist. n:",k["n"],"guess-free printed HR/CI",fingerprint(k))
