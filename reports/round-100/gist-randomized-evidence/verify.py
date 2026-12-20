#!/usr/bin/env python3
"""Reproduce aggregate checks; optionally validate archived public file hashes and registry fields."""
import argparse
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path

here = Path(__file__).resolve().parent
d = json.loads((here / "evidence.json").read_text(encoding="utf-8"))


def chisq2x2(x, n):
    """Two-sided uncorrected Pearson chi-square (1 degree of freedom)."""
    a, c = x
    b, g = n[0] - a, n[1] - c
    total = sum(n)
    stat = total * (a * g - b * c) ** 2 / (n[0] * n[1] * (a+c) * (b+g))
    return math.erfc(math.sqrt(stat / 2))


def round_ci_center_range(ci):
    """Allowed geometric center from two endpoints independently rounded to .01."""
    lo, hi = map(float, ci)
    return math.sqrt((lo - .005) * (hi - .005)), math.sqrt((lo + .005) * (hi + .005))


def percentages(a, n):
    return [round(100 * i / j, 6) for i, j in zip(a, n)]


def check_archives(directory):
    for meta in d["sources"].values():
        if "file" in meta:
            data = (directory / meta["file"]).read_bytes()
            assert hashlib.sha256(data).hexdigest() == meta["sha256"], meta["file"]
    a = json.loads((directory / "ct-NCT02260505.json").read_bytes())
    b = json.loads((directory / "ct-NCT03673501.json").read_bytes())
    t = a["protocolSection"]
    assert t["designModule"]["enrollmentInfo"]["count"] == 136
    assert t["statusModule"]["studyFirstPostDateStruct"]["date"] == "2014-10-09"
    assert t["statusModule"]["startDateStruct"]["date"] == "2014-12-24"
    assert "from the date of randomisation" in t["outcomesModule"]["primaryOutcomes"][0]["description"]
    for results, m in zip(b["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][:2],
                          (d["intrigue"]["exon11_itt"], d["intrigue"]["all_itt"])):
        r = results["analyses"][0]
        assert r["statisticalMethod"] == "Log Rank"
        assert (r["paramValue"], r["ciLowerLimit"], r["ciUpperLimit"], r["pValue"]) == (m["pfs_hr"], *m["pfs_ci"], m["pfs_p"])
    r = b["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"][2]
    assert r["analyses"][0]["statisticalMethod"] == "Cochran-Mantel-Haenszel"
    assert r["analyses"][0]["pValue"] == d["intrigue"]["exon11_itt"]["orr_p_nominal"]
    print("Archived byte hashes and registry definitions/results verified.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    a = d["imadgist"]
    f, b, c = [a[k] for k in ("figure_2a", "figure_2b_risk_35_to_70_pct", "figure_2c_risk_above_70_pct")]
    residual = {k: [t - x - y for t, x, y in zip(f[k], b[k], c[k])]
                for k in ("n", "events", "at_risk_36")}
    assert residual == {"n": a["table_1_central_recalc_below_35_pct"], "events": [0, 0], "at_risk_36": [6, 6]}
    assert sum(f["n"]) == 136 and sum(f["events"]) == 43 and sum(a["overall_deaths"]) == 7
    print("IMADGIST figure A − B − C:", residual, "recalculated low risk:", percentages([sum(residual["n"])], [136])[0])
    fig, abstract = Decimal(f["p"]), Decimal(a["abstract"]["p"])
    assert round(fig, 3) == Decimal(a["results_text"]["p"]) and fig / abstract == Decimal("10.375")
    assert abstract < Decimal(".001") < fig < Decimal(".05")
    for label, m in (("abstract", a["abstract"]), ("figure", f)):
        low, high = round_ci_center_range(m["ci"])
        print(f"{label} log-Wald center intervals with decimal rounding [{low:.6f}, {high:.6f}]")
        fits = (low < float(m["hr"]) + .005 and high > float(m["hr"]) - .005)
        assert fits == (label == "figure")
    print("IMADGIST figure P / abstract P:", fig / abstract,
          "36-month KM delta (continuation - interruption) in percentage points:", round(100 * (f["km_at_36_months"][1] - f["km_at_36_months"][0]), 6))
    p = chisq2x2(a["table_2_muscle_spasm"], f["n"])
    assert round(p, 4) == .0004
    print(f"IMADGIST muscle spasms Pearson uncorrected P={p:.9f}")
    s, k = [d["intrigue"][k] for k in ("safety_as_treated", "exon11_itt")]
    o = percentages(k["orr_events"], k["n"])
    assert [round(z, 1) for z in o] == [23.9, 14.6]
    safety = percentages(s["grade_3_4_teae"], s["n"])
    assert [round(z, 1) for z in safety] == [41.3, 65.6]
    print("INTRIGUE ORR %, unstratified Pearson control P:", o, round(chisq2x2(k["orr_events"], k["n"]), 9),
          "registry CMH nominal P", k["orr_p_nominal"])
    print("INTRIGUE grade 3/4 TEAE %, as treated:", safety)
    h = d["intrigue"]["ctdna_baseline"]
    assert h["11_plus_13or14_only"]["pfs_hr_ci"][1] > 1 > h["11_plus_17or18_only"]["pfs_hr_ci"][2]
    assert float(k["pfs_ci"][0]) < 1 < float(k["pfs_ci"][1])
    if args.source_dir:
        check_archives(args.source_dir)


if __name__ == "__main__":
    main()
