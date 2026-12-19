#!/usr/bin/env python3
"""Reproduce the PORT-C publication audit from public aggregate rows."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent


def categorical(rows):
    """Return statistic and tail probability for 2x2 Yates or 3x2 Pearson."""
    n = sum(map(sum, rows))
    r_tot = list(map(sum, rows))
    c_tot = [sum(c) for c in zip(*rows)]
    k = len(rows)
    assert k in (2, 3) and all(len(r) == 2 for r in rows)
    correction = .5 if k == 2 else 0.
    ss = 0.
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            e = r_tot[i]*c_tot[j]/n
            ss += max(0., abs(v-e)-correction)**2/e
    return ss, math.erfc(math.sqrt(ss/2)) if k == 2 else math.exp(-ss/2)


def fisher(a,n,b,m):
    """Conventional probability-ordered exact, fixed margins."""
    k = a + b
    ways = lambda x: math.comb(n,x)*math.comb(m,k-x)
    obs = ways(a)
    xs = range(max(0,k-m), min(n,k)+1)
    p = Fraction(sum(w for x in xs if (w := ways(x)) <= obs), math.comb(n+m,k))
    return float(p)


def rounded_center(lo, hi, unit=.005):
    return (math.sqrt((lo-unit)*(hi-unit)), math.sqrt((lo+unit)*(hi+unit)))


def offline(d):
    e, l = d["early_table1"], d["late_table1"]
    cp, co = l["n"]["mITT"]
    pp, po = l["n"]["PP"]
    assert [cp,co] == list(e["mITT"].values()) == [184,180]
    assert cp + co == 364 and pp + po == 310
    labels = {(a["name"],a["rows"][0]["label"]):a["rows"] for a in l["categories"]}
    loc = labels["Tumor location","Right lung"]
    left = loc[1]["values"]
    excess = [left[3]-left[1], left[4]-left[2]]
    assert excess == [18,26]
    assert all(loc[j]["values"][g+2] <= loc[1-j]["values"][g]
               for g in (1,2) for j in (0,1))
    print(f"PORT/observation PP left-lung excess: {excess}; swapping PP right/left permits nesting")

    age = labels["Age, years","≤60"]
    assert age[1]["values"][3:] == l["age_PP_gt60"] == [31,47]
    assert l["age_PP_IQR_reported"] == e["age_range_mITT"]
    assert l["age_PP_IQR_reported"][0][1] == 70
    upper_index = math.ceil(1 + .75*(pp-1))
    assert upper_index == 106 <= age[0]["values"][3] == 109
    print(f"PORT PP 75th percentile: adjacent ranks 105/106 lie within first 109 ages ≤60, printed Q3=70")

    hist = labels["Pathology","Non-SCC"]
    hn = [sum(row[i] for row in e["scc_nonScc"]) for i in (0,1)]
    assert hn == [180,184]
    assert [[x["values"][1],x["values"][2]] for x in reversed(hist)] == e["scc_nonScc"]
    assert [hist[0]["values"][4]+hist[1]["values"][4],
            hist[0]["values"][3]+hist[1]["values"][3]] == [170,140]
    assert hist[1]["values"][4] == 27 > hist[1]["values"][1] == 25
    print(f"SCC/non-SCC original row column sums: {hn}; potential block swap conflicts with PP control SCC 27 > 25")

    pln = labels["PLNs","1–3"]
    a,b = e["PLNs_1to3_ge4"]
    assert [row["values"][1:3] for row in pln] == [a,b]
    assert [x+y for x,y in zip(a,b)] == [195,169]
    assert [x+y for x,y in zip(a[::-1],b)] == [cp,co]
    assert [round(100*a[0]/co,1),round(100*a[1]/cp,1)] == e["PLN_1to3_pct"]
    assert [round(100*b[0]/cp,1),round(100*b[1]/co,1)] == e["PLN_ge4_pct"]
    assert pln[0]["values"][4] == 80 > a[1] == 71
    print(f"PLN mITT totals: 195,169; exchanging 1–3 cells yields {cp},{co} and exact printed percentages")

    pp_hits = mitt_hits = mitt_n = 0
    print("Field | printed | mITT | PP")
    fp = d["p_fingerprint"]
    for j, field in enumerate(l["categories"]):
        p = field["reported"]
        digits = len(p.split(".")[-1])
        tab1, tab2 = ([[row["values"][k],row["values"][k+1]] for row in field["rows"]] for k in (1,3))
        p1, p2 = categorical(tab1)[1], categorical(tab2)[1]
        v = fp["recomputed"][j]
        assert field["name"] == v[0] and p == v[1]
        assert abs(p1-v[2][1]) < 1e-12 and abs(p2-v[3][1]) < 1e-12
        if list(map(sum,zip(*tab1))) == [cp,co]:
            mitt_n += 1
            mitt_hits += f"{p1:.{digits}f}" == p
        assert list(map(sum,zip(*tab2))) == [pp,po]
        pp_hits += f"{p2:.{digits}f}" == p
        print(f"{field['name']} | {p} | {p1:.6f} | {p2:.6f}")
    assert (pp_hits,mitt_hits,mitt_n) == (15,0,14)
    print(f"Rounding matches: PP {pp_hits}/{len(l['categories'])}; clean mITT {mitt_hits}/{mitt_n}")

    pt = d["port_trial"]
    assert pt["registration_id"] == "NCT00880971"
    assert pt["current_registry_randomized"] - (cp+co) == 30
    x, y = pt["cross_from_PORT_to_observation"], pt["cross_from_observation_to_PORT"]
    assert [cp-x,co-y] == [pp,po]
    assert [pp+y,po+x] == pt["AT_reconstructed"] == [150,214]
    t = pt["analysis_late"]
    for key, supports in [("PP_DMFS",False),("AT_OS",False),("PP_OS",True),("PP_DFS_control",True)]:
        hr, lo, hi, p = t["selected_conditional_wald_test"][key]
        bot, top = rounded_center(lo,hi)
        intersects = (hr + .005 >= bot and hr - .005 <= top)
        assert intersects == supports
        print(f"Conditional log-Wald {key}: HR={hr:.2f}, rounded CI center range=[{bot:.5f}, {top:.5f}], confidence-row agreement {supports}")
    _,lo,hi,_ = t["selected_conditional_wald_test"]["PP_DMFS"]
    print(f"PP DMFS CI central HR={math.sqrt(lo*hi):.6f}, reciprocal={1/math.sqrt(lo*hi):.6f}")

    art = d["lung_art"]
    a,b = art["cardiopulmonary_deaths"]
    for key in ("all_deaths","safety","randomized"):
        n,m = art[key]
        print(f"Lung ART {key}: {a}/{n}={100*a/n:.5f}%; {b}/{m}={100*b/m:.5f}%; diff={100*(a/n-b/m):.5f} pp")
    assert art["death_composition_reported_in_cn"] == [round(100*a/art["all_deaths"][0],1),round(100*b/art["all_deaths"][1],1)]
    a,b = t["deaths"]["cardiopulmonary_disease"]
    p = fisher(a,cp,b,co)
    assert abs(p-.2838430088750191)<1e-12
    print(f"PORT-C late cardiopulmonary disease deaths: {a}/{cp}, {b}/{co}, descriptive Fisher P={p:.9f}")


def normalize_doi(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (x or "").strip().lower())


def check_live(d, s):
    try:
        req = Request(s["url"],headers={"User-Agent":"Mozilla/5.0"})
        with urlopen(req,timeout=60) as r:
            b=r.read()
        h = hashlib.sha256(b).hexdigest()
        same = s["sha256"] == h
        note = f"{'snapshot match' if same else 'different bytes'} {h}"
        ok = same or s["role"].startswith("live")
        if s["id"] in d["novelty"]["catalogues"]:
            f,n,expected = d["novelty"]["catalogues"][s["id"]]
            rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
            hits = sorted({normalize_doi(r[f]) for r in rows} & set(d["novelty"]["checked_dois"]))
            note += f" | current rows {len(rows)} | exact hits {hits}"
            ok &= hits == expected
        if s["id"] == "port_reg":
            p = json.loads(b)["protocolSection"]
            ok &= p["designModule"]["enrollmentInfo"]["count"] == d["port_trial"]["current_registry_randomized"]
            ok &= p["outcomesModule"]["primaryOutcomes"][0]["measure"] == "DFS"
        return ok, f"{s['id']}: {note}"
    except Exception as e:
        return False, f"{s['id']}: {type(e).__name__}: {e}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--live", action="store_true", help="retrieve the original open publications and catalogues")
    a = parser.parse_args()
    d = json.loads((HERE/"evidence.json").read_text(encoding="utf-8"))
    offline(d)
    if a.live:
        with ThreadPoolExecutor(max_workers=8) as p:
            out = list(p.map(lambda s: check_live(d,s), d["sources"]))
        for _,line in out:
            print(line)
        if not all(x for x,_ in out):
            raise SystemExit("Inspect any changed snapshots or transient download errors.")


if __name__ == "__main__":
    main()
