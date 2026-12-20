#!/usr/bin/env python3
"""KEYNOTE-811 primary-site arithmetic and published p-column cross-reference."""
import json
from fractions import Fraction as F
from pathlib import Path

d = json.loads(Path(__file__).with_name("supplement-eac-evidence.json").read_text(encoding="utf-8"))

def pct(k, n):
    return F(100*k, n)

def displays(value, printed):
    target = F(str(printed))
    return target-F(1,20) <= value < target+F(1,20)

trial = d["keynote811"]
ia1 = trial["ia1"]
n_t, n_c = ia1["n_total_by_arm"]
r_t, r_c = ia1["response_total_by_arm"]
a, b = ia1["gej"], ia1["stomach"]
assert a["n"]+b["n"] == n_t+n_c and a["response"]+b["response"] == r_t+r_c
solutions = []
for gn_t in range(1,a["n"]):
    gn_c = a["n"]-gn_t
    sn_t, sn_c = n_t-gn_t, n_c-gn_c
    if min(sn_t,sn_c) <= 0:
        continue
    for gr_t in range(gn_t+1):
        gr_c = a["response"]-gr_t
        sr_t, sr_c = r_t-gr_t, r_c-gr_c
        if not (0 <= gr_c <= gn_c and 0 <= sr_t <= sn_t and 0 <= sr_c <= sn_c):
            continue
        gd = pct(gr_t,gn_t)-pct(gr_c,gn_c)
        sd = pct(sr_t,sn_t)-pct(sr_c,sn_c)
        if displays(gd,a["difference_pp"]) and displays(sd,b["difference_pp"]):
            solutions.append((gr_t,gn_t,gr_c,gn_c,sr_t,sn_t,sr_c,sn_c))
assert solutions == [(26,37,18,42,73,96,50,89)]
gt,gn,gc,gm,st,sn,sc,sm = solutions[0]
for label,i,n,j,m in [("GEJ",gt,gn,gc,gm),("stomach",st,sn,sc,sm),("IA1 overall",r_t,n_t,r_c,n_c)]:
    x,y = pct(i,n),pct(j,m)
    print(f"{label}: {i}/{n}={float(x):.6f}%, {j}/{m}={float(y):.6f}%; Δ={float(x-y):.6f} pp")
p2 = trial["reference_phase2_coincidence"]
assert (gt,gn)==(p2["pfs_6mo_binary"],p2["group_size"])
cell = d["review"]["current_keynote811_row"]
ia2 = trial["ia2"]
assert cell["orr_percent"] == ia1["orr_reported_pct"] != ia2["orr_percent"]
assert (cell["os_median"],cell["os_p"]) == (ia2["os_median"],ia2["os_p"])
assert (cell["pfs_median"],cell["pfs_p"]) == (ia2["pfs_median"],ia2["pfs_p"])
a2, a3, final = [trial[k] for k in ("ia2","ia3","final")]
assert a2["cutoff"]<a3["cutoff"]<final["cutoff"] and final["os_p"]<final["os_alpha_boundary"]
for k in d["table_p_cells"]:
    assert k["printed_pfs_p"] == k["source_pfs_hr"]
    print(f"{k['trial']} PFS column: printed p={k['printed_pfs_p']}; source HR={k['source_pfs_hr']}; source p: {k['source_pfs_p_text']}")
