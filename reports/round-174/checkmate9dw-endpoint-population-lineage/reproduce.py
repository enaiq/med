#!/usr/bin/env python3
"""Offline arithmetic on published aggregate values; no network or individual data."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path


def dec(value):
    return D(str(value))


def pct(num, den):
    return dec(num) * 100 / dec(den)


def shown(x, digits):
    return x.quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def main():
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    ep = data["endpoint_display"]
    assert ep["jho_pfs"] == ep["jho_os"] == ep["lancet_os"] == ep["fda_os"]
    osdiff, pfsdiff = (dec(ep[k]["median_months"][0]) - dec(ep[k]["median_months"][1])
                       for k in ("lancet_os", "china_journal_pfs"))
    assert (osdiff, pfsdiff) == (D("3.1"), D("-0.1"))
    assert ep["lancet_os"]["hr_ci"][1] < 1 < ep["china_journal_pfs"]["hr_ci"][1]
    print(f"published PFS-block = original OS: 9/9 display fields; median contrasts OS {osdiff:+} and PFS {pfsdiff:+} months")

    p = data["participant_layers"]
    rand, treated = p["global_randomised"], p["global_treated"]
    assert sum(rand) == 668 and sum(treated) == 657
    assert sum([rand[0], treated[1]]) == 660
    assert [a-b for a, b in zip(rand, treated)] == [3, 8]
    assert p["treated_control_lenvatinib"] + p["treated_control_sorafenib"] == treated[1]
    assert p["china_journal_control_n_in_recruitment_prose"] == treated[1]
    ctrl = [pct(p[f"treated_control_{a}"], treated[1]) for a in ("lenvatinib", "sorafenib")]
    assert [shown(v, 0) for v in ctrl] == [D(85), D(15)]
    print(f"randomised {rand} vs treated {treated}; mixed arm sum {rand[0] + treated[1]}; treated comparator shares {[format(x, '.2f') for x in ctrl]}")

    s = data["safety"]
    safety = [pct(n, d) for n, d in zip(s["grade_3_to_4_n"], treated)]
    assert [shown(x, 0) for x in safety] == [dec(x) for x in s["grade_3_to_4_display_pct"]]
    assert s["original_grade_label"] == s["china_journal_table_grade_label"] != s["china_journal_prose_grade_label"]
    print(f"Grade 3–4 TRAE: {safety[0]:.2f}% vs {safety[1]:.2f}%; whole-percent display 41% / 42%")

    c = data["china"]
    g, r = c["mother_trial_total"], c["registry_total_actual"]
    t, m, b = c["expanded_china"], c["china_inside_mother_trial"], c["additional_bridge"]
    assert sum(rand) == g and m + b == t and g + b == r
    ratios = [pct(t, g), pct(m, g), pct(t, r)]
    assert shown(ratios[0], 1) == dec(c["hospital_display_pct"])
    assert [shown(x, 2) for x in ratios] == [D("31.14"), D("21.56"), D("28.42")]
    print("regional proportions: " + "; ".join(f"{x:.2f}%" for x in ratios))

if __name__ == "__main__":
    main()
