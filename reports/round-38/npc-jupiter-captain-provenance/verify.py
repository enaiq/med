#!/usr/bin/env python3
"""Reproduce the published, aggregate NPC trial provenance checks."""
from decimal import Decimal, ROUND_HALF_UP
import json
import sys
from hashlib import sha256
from urllib.request import Request, urlopen
from math import comb, erfc, exp, hypot, log, sqrt
from pathlib import Path

e=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
src=e["sources"]

# Reference identity by publication, design and ClinicalTrials.gov ID.
mapping={i["caca_id"]:i for i in src["reference_map"]}
assert src["caca_2023"]["attached_references"] == [107,108]
assert [mapping[i]["phase"] for i in (107,108,97,98)] == [2,2,3,3]
assert mapping[108]["registration"] != mapping[97]["registration"]
assert mapping[108]["single_arm_n"] == 156
assert sum(mapping[97]["randomized"]) == 263
assert sum(mapping[98]["randomized"]) == 289
assert src["fdareview"]["event_fraction"]["actual"] == sum(src["fdareview"]["interim_birc_pfs_events"]) == 128
assert sum(src["jupiter_jama"]["final_os_events"]) == 133

rv=src["jupiter_registry"]
assert "ORR" in rv["target_name"] and "QLQ-H&N35" in rv["described_measures"]
nr=src["jupiter_jama"]["orr_birc_recipients"]
ns=src["jupiter_jama"]["itt_denominators"]

def pct_round(q,k):
    return float(Decimal(str(100*q)).quantize(Decimal(10)**-k,rounding=ROUND_HALF_UP))

def tail(p,x,n):
    return sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(x,n+1))

def solve(func,y):
    lo,hi=0.,1.
    for _ in range(60):
        p=(lo+hi)/2
        if func(p)<y:lo=p
        else:hi=p
    return (lo+hi)/2

def exact_ci(x,n):
    return solve(lambda prob: tail(prob,x,n),.025), solve(lambda prob: tail(prob,x+1,n),.975)

for j,(count,d) in enumerate(zip(nr,ns)):
    pr=pct_round(count/d,1); ci=[pct_round(q,2) for q in exact_ci(count,d)]
    assert pr == rv["result_percent"][j],pr
    assert ci == rv["result_ci95_percent"][j],ci
    print(f"JUPITER BIRC ORR {count}/{d}: {pr:g}% (exact 95% CI {ci[0]:.2f}–{ci[1]:.2f})")
print(f"JUPITER BIRC ORR unadjusted difference {100*(nr[0]/ns[0]-nr[1]/ns[1]):.4f} pp (JAMA reports a distinct stratified difference).")
assert pct_round(mapping[108]["published_tumor_response_count"]/mapping[108]["single_arm_n"],1)==28.2

es,fg=src["esmo669_abstract"],src["esmo669_forest"]
assert fg["recurrent"]["n"]+fg["metastatic"]["n"]==es["overall_n"]==289
d=e["derived_checks"]
assert round(es["median_os_months"][0]-es["median_os_months"][1],1)==d["overall_median_os_difference_months"]
assert round(100*(1-es["hr"]))==d["overall_hazard_reduction_percent_at_displayed_precision"]
z_95=1.959963984540054
def se(rec):
    return log(rec["ci95"][1]/rec["ci95"][0])/(2*z_95)
met,rec=fg["metastatic"],fg["recurrent"]
ratio=met["hr"]/rec["hr"]
ser=hypot(se(met),se(rec))
ci=[exp(log(ratio)-z_95*ser),exp(log(ratio)+z_95*ser)]
p=erfc(abs(log(ratio)/ser)/sqrt(2))
assert abs(ratio-d["metastatic_vs_recurrent_ratio_of_hr_approximation"])<1e-10
assert max(abs(a-b) for a,b in zip(ci,d["metastatic_vs_recurrent_ratio_of_hr_ci95_approximation"]))<1e-10
print(f"Metastatic/recurrent HR ratio (approx.) {ratio:.5f}, 95% CI {ci[0]:.5f}–{ci[1]:.5f}, p={p:.6f}. Slide interaction p={fg['p_interaction_display']}, from the presenters' analysis.")
print(f"2025 pooled median OS difference {es['median_os_months'][0]-es['median_os_months'][1]:.1f} months; displayed HR {es['hr']:.2f} implies a {d['overall_hazard_reduction_percent_at_displayed_precision']}% relative hazard reduction.")

if "--live" in sys.argv:
    with urlopen(Request(rv["url"], headers={"User-Agent":"Mozilla/5.0"}), timeout=20) as h:
        b=h.read()
    assert sha256(b).hexdigest()==rv["sha256"],"Obtain a frozen snapshot or compare the new registry version."
    remote=json.loads(b)
    reg1=next(x for x in remote["protocolSection"]["outcomesModule"]["secondaryOutcomes"] if x["measure"]==rv["target_name"])
    reg2=next(x for x in remote["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if x["title"]==rv["target_name"])
    for x in (reg1,reg2):
        assert "HRQoL" in x["description"] and "QLQ-H&N35" in x["description"].replace(chr(92),"")
    m={x["groupId"]:x for c in reg2["classes"] for s in c["categories"] for x in s["measurements"]}
    for j,id in enumerate(rv["result_table_arm_keys"]):
        assert float(m[id]["value"])==rv["result_percent"][j]
        assert [float(m[id]["lowerLimit"]),float(m[id]["upperLimit"])]==rv["result_ci95_percent"][j]
    for key, hashkey in (("caca_2023","pdf_sha256"),("esmo669_forest","sha256")):
        src_url=src[key]["version_pdf"] if key=="caca_2023" else src[key]["url"]
        headers={"User-Agent":"Mozilla/5.0","Referer":src["esmo669_forest"]["public_reprint_url"]} if key=="esmo669_forest" else {"User-Agent":"Mozilla/5.0"}
        with urlopen(Request(src_url,headers=headers),timeout=20) as h:
            assert sha256(h.read()).hexdigest()==src[key][hashkey],key
    print("Published registry content and two primary/reprinted source assets match their frozen fingerprints.")
