#!/usr/bin/env python3
"""Reproduce public aggregate checks; --source-dir validates original byte hashes."""
import argparse
import hashlib
import json
import math
from pathlib import Path

D = json.loads((Path(__file__).parent / "evidence.json").read_text(encoding="utf-8"))


def add(a, b):
    return [x+y for x, y in zip(a, b)]


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def pct(a, n, digits=6):
    return [round(100*x/y, digits) for x, y in zip(a, n)]


def pearson_2x2(x, n):
    a, c = x
    b, d = n[0] - a, n[1] - c
    q = sum(n) * (a*d - b*c)**2 / (n[0]*n[1]*(a+c)*(b+d))
    return math.erfc(math.sqrt(q/2))


def approximate_hr_ratio(a, b):
    """Disjoint-stratum Wald approximation from separately published rounded intervals."""
    l = math.log(a[0]/b[0])
    se = math.hypot(math.log(a[2]/a[1]), math.log(b[2]/b[1]))/(2*1.96)
    return math.exp(l), math.exp(l-1.96*se), math.exp(l+1.96*se), math.erfc(abs(l/se)/math.sqrt(2))


def archives(path):
    for s in D["sources"].values():
        if "file" in s:
            v = (path / s["file"]).read_bytes()
            assert hashlib.sha256(v).hexdigest() == s["sha256"], s["file"]
    c = json.loads((path / "ct-NCT04472429.json").read_bytes())
    p = c["protocolSection"]
    stmt = p["outcomesModule"]["primaryOutcomes"][0]["description"]
    assert p["designModule"]["enrollmentInfo"]["count"] == 308 and "independent central review" in stmt
    measures = c["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    for name, k, pk in (("Progression-free Survival (PFS)", "pfs_primary", "p"), ("Overall Survival", "os_final", "p_one_sided")):
        a = next(x["analyses"][0] for x in measures if x["title"] == name)
        assert float(a["pValue"]) == D["podium"][k][pk]
        assert [float(a[z]) for z in ("paramValue", "ciLowerLimit", "ciUpperLimit")] == D["podium"][k]["hr_ci"]
        assert "sided 2.5%" in a["pValueComment"]
    z = json.loads((path / "ct-NCT02051868.json").read_bytes())
    assert "Best overall response rate" in z["protocolSection"]["outcomesModule"]["primaryOutcomes"][0]["measure"]
    print("Original file hashes and trial registry endpoint records verified.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    a, b = D["podium"], D["interaact"]
    stages = [a[k] for k in ("os_interim", "os_final", "os_ad_hoc")]
    assert [sum(z["events"]) for z in stages] == [126, 172, 176]
    assert subtract(stages[2]["events"], stages[1]["events"]) == [1, 3]
    for z in stages + [a["pfs_primary"], a["pfs_update"]]:
        assert add(z["events"], z["censored"]) == a["n"]
    assert all(z["p_one_sided"] > a["formal_overall_one_sided_alpha"] for z in stages[:2])
    assert a["pfs_primary"]["p"] < a["formal_overall_one_sided_alpha"]
    print("OS events by lock:", [z["events"] for z in stages],
          "36-month OS difference:", round(stages[1]["km_36_percent"][0]-stages[1]["km_36_percent"][1], 1))
    h = a["final_subsets_hr_ci"]
    for first, second in (("locally_recurrent", "metastatic_or_missing"), ("pdl1_below_1_or_missing", "pdl1_1_up")):
        assert add(h[first]["n"], h[second]["n"]) == a["n"]
        print("Disjoint subgroup approximate HR ratio, CI and descriptive P:", first,
              [round(x, 6) for x in approximate_hr_ratio(h[first]["hr_ci"], h[second]["hr_ci"])])
    above = [k for k, z in h.items() if z["hr_ci"][0] > 1]
    assert len(above) == 4
    assert all(min(h[k]["n"]) >= a["public_technical_subgroup_minimum_n"] for k in above)
    assert all(h[k]["hr_ci"][1] < 1 < h[k]["hr_ci"][2] for k in above)
    print("Direction above 1 and interval crossing 1:", above)
    q = a["crossover"]
    assert q["participants"] / a["n"][1] == .50
    assert q["placebo_ipcw_events"] + q["placebo_ipcw_censored"] == a["n"][1]
    assert q["placebo_unadjusted_deaths"] - q["placebo_ipcw_events"] == q["deaths_in_crossed_cohort"]
    assert a["pfs_update"]["legend_colors"] == a["pfs_update"]["risk_row_colors"][::-1]
    for k in ("figure3_printed_y_labels", "figure4_printed_y_labels"):
        assert b[k][0] == b[k][-1] == .1 and b[k][1] == .9
    print("Accrual control InterAACT; ORR%, SAE%, crude Pearson SAE P:",
          pct(b["orr_x"], b["orr_n"]), pct(b["sae_x"], b["safety_n"]), pearson_2x2(b["sae_x"], b["safety_n"]))
    print("POD1UM update ORR%, crude Pearson P:",
          pct(a["updated_orr"]["numerators"], a["n"]), pearson_2x2(a["updated_orr"]["numerators"], a["n"]))
    if args.source_dir:
        archives(args.source_dir)


if __name__ == "__main__":
    main()
