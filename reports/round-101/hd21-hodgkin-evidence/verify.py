#!/usr/bin/env python3
"""Verify public aggregate groups, exact unit checks and stable source hashes."""
import argparse
import hashlib
import json
from decimal import Decimal, ROUND_HALF_UP
from math import comb, log
from pathlib import Path

BASE = Path(__file__).resolve().parent
D = json.loads((BASE / "evidence.json").read_text(encoding="utf-8"))


def pct(xs, ns, places=1):
    target = Decimal(10) ** -places
    return [float((Decimal(100) * x / n).quantize(target, ROUND_HALF_UP))
            for x, n in zip(xs, ns)]


def minus(a, b):
    return [x - y for x, y in zip(a, b)]


def fisher_two_sided(xs, ns):
    """Probability-ordering exact conditional test for a 2×2 table."""
    x, y = xs
    n, m = ns
    s = x + y
    count = comb(n, x) * comb(m, y)
    return sum(v for j in range(max(0, s-m), min(n, s)+1)
               if (v := comb(n, j) * comb(m, s-j)) <= count) / comb(n+m, s)


def check_sources(path):
    for name, x in D["sources"].items():
        if "file" in x:
            raw = (path/x["file"]).read_bytes()
            assert hashlib.sha256(raw).hexdigest() == x["sha256"], name
    def registry(nct):
        path_to_file = path / ("ct-" + nct + ".json")
        return json.loads(path_to_file.read_bytes())["protocolSection"]
    a = registry("NCT02661503")
    b = registry("NCT03907488")
    c = registry("NCT01712490")
    assert a["statusModule"]["studyFirstPostDateStruct"]["date"] == "2016-01-22"
    assert [x["measure"] for x in a["outcomesModule"]["primaryOutcomes"]] == ["Progression Free Survival", "Treatment Related Morbidity"]
    for t, n in zip((a, b, c), (1500, 994, 1334)):
        assert t["designModule"]["enrollmentInfo"]["count"] == n
    assert "subsequent anticancer therapy" in c["outcomesModule"]["primaryOutcomes"][0]["description"]
    print("Checked original file SHA256 and registry endpoints/enrollment.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    c, e = D["counts"], D["endpoints"]
    a, r, i, s = [c[k] for k in ("lancet_abstract_random", "figure1_random", "figure1_itt", "figure1_safety")]
    assert a == r[::-1]
    assert minus(r, c["figure1_pathology_revision"]) == i
    assert minus(a, c["figure1_pathology_revision"]) == i[::-1]
    assert minus(i, c["figure1_further_excluded_from_safety"]) == s
    print("Full random -> paper ITT -> safety:", r, i, s)

    t, f, g = [c[k] for k in ("lancet_abstract_by_sex", "lancet_figs1a_by_sex", "lancet_figs1b_by_sex")]
    assert [sum(d[k] for d in c["lancet_table1_by_arm"]) for k in ("men", "women")] == t
    assert sum(t) == sum(f) == sum(i) == 1482
    assert sum(g) == sum(s) == 1470
    assert minus(t, f) == [12, -12]
    assert minus(f, g) == [4, 8] and minus(t, g) == [16, -4]
    assert pct(t, [1482, 1482], 0) == [57, 43]
    assert pct(f, [1482, 1482], 0) == c["lancet_abstract_sex_percent"]
    assert sum(c["lancet_table1_stage_2a"] + c["lancet_table1_stage_2b"]) == c["lancet_figs1a_stage_2_n"]
    print("Sex: Table1 minus Fig.S1A:", minus(t, f),
          "Fig.S1A minus safety Fig.S1B:", minus(f, g), "Table1 percentages:", pct(t, [1482, 1482], 0))

    m = e["ema_table36"]
    assert m["n"] == r
    assert minus(m["x_all_deaths"], m["x_deaths_within_30d"]) == m["x_deaths_after_30d"]
    assert pct(m["x_all_deaths"], r) == m["printed_percent_all"]
    assert pct(m["x_deaths_within_30d"], r) == m["printed_percent_within_30d"]
    assert pct(m["x_deaths_after_30d"], r) == [1.1, 1.5] != m["printed_percent_after_30d"]
    print("EMA after day 30 % calculated vs printed:", pct(m["x_deaths_after_30d"], r), m["printed_percent_after_30d"])

    for k in ("lancet_table3_infection_grade3_up", "lancet_table3_neutropenic_fever_grade3_up",
              "lancet_table3_trmb", "lancet_table3_hematologic_trmb_grade4",
              "lancet_table2_study_treatment_toxicity_primary_cause", "ema_table33_treatment_related_infection_grade3_up"):
        q = e[k]
        f = fisher_two_sided(q["x"], q["n"])
        print(k, "percentages", pct(q["x"], q["n"], 6), "aggregate Fisher two-sided", f)
    z = e["lancet_table3_trmb"]
    crude_rr = (z["x"][0]/z["n"][0])/(z["x"][1]/z["n"][1])
    assert round(crude_rr, 2) == .72
    ni = e["hd21_noninferiority"]
    hr = log(ni["five_year_base"] - ni["allowed_absolute_loss"]) / log(ni["five_year_base"])
    assert round(hr, 2) == ni["published_hr_margin"]
    print("TRMB crude RR:", crude_rr, "5-y NI HR margin under stated mapping:", hr)
    assert e["hd21_superiority_4_year"]["reported_p"] < e["hd21_superiority_4_year"]["lancet_alpha"]
    if args.source_dir:
        check_sources(args.source_dir)


if __name__ == "__main__":
    main()
