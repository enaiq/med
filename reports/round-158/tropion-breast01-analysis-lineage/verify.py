"""Offline checks for published TROPION-Breast01 aggregate fields."""
import json
import sys
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path


def pct(x, n):
    return D(x) * 100 / D(n)


def display(x, places=1):
    return x.quantize(D(10) ** -places, rounding=ROUND_HALF_UP)


def row_check(row, denominators):
    actual = [pct(x, n) for x, n in zip(row["n"], denominators)]
    assert [display(x) for x in actual] == [D(x) for x in row["pct"]]
    return actual


def main(d):
    g, c, e = d["global"], d["china"], d["eligibility"]
    assert [sum(col) for col in zip(*e["global_chemo_lines"])] == g["randomized"]
    assert sum(sum(row) for row in e["global_chemo_lines"][:2]) == 730
    assert [sum(col) for col in zip(*e["china_chemo_lines"])] == c["randomized"]
    permitted_by_or_only = [(x,y) for x in (False,True) for y in (False, True)
                            if (x or y) and not (x and y)]
    assert permitted_by_or_only == [(False,True),(True,False)]
    print("Prior chemo: global 730 in the 1/2-line rows + 2 disclosed deviations = 732; China 83.")
    print(f"Logical OR-only truth-table rows (endocrine, chemotherapy): {permitted_by_or_only}.")

    assert [r-s for r,s in zip(g["randomized"], g["safety"])] == [5,16]
    trait = row_check(g["early_grade3plus_trAE"], g["safety"])
    all_teae = row_check(g["early_grade3plus_any_teAE"], g["safety"])
    row_check(g["late_grade3plus_trAE"], g["safety"])
    assert [int(display(x, 0)) for x in trait] == g["media_printed_grade3plus_pct"]
    diff_counts = [a-b for a,b in zip(g["early_grade3plus_any_teAE"]["n"], g["early_grade3plus_trAE"]["n"])]
    assert diff_counts == [42,33]
    print("Early global grade>=3 treatment-related", [str(display(x)) for x in trait])
    print("Early global grade>=3 any treatment-emergent", [str(display(x)) for x in all_teae])
    print("Early TEAE minus TRAE percentage points", [f"{a-b:.6f}" for a,b in zip(all_teae,trait)])

    assert [r-s for r,s in zip(c["randomized"],c["safety"])] == [0,3]
    percentages = [display(pct(x,n)) for x,n in zip(c["late_deaths"], c["randomized"])]
    assert percentages == [D(x) for x in c["late_deaths_pct_as_published"]]
    candidates = [[n for n in range(x, 733) if display(pct(x,n)) == target]
                  for x,target in zip(c["late_deaths"],percentages)]
    assert candidates == [[44],[39]]
    treated_control_arithmetic = pct(c["late_deaths"][1], c["safety"][1])
    assert display(treated_control_arithmetic) == D("69.4")
    row_check(c["early_grade3plus_trAE"], c["safety"])
    row_check(c["late_grade3plus_trAE"], c["safety"])
    print(f"China displayed death rates identify denominators {candidates}; on 36 the arithmetic is {treated_control_arithmetic:.6f}%.")

    os = g["late_overall_survival"]
    assert sum(os["events"]) == 436
    assert os["hr"] == "1.01" and os["prespecified_ecrf_sensitivity"]["hr"] == "0.99"
    ipcw = os["post_hoc_IPCW"]
    effect_ci = [(1-D(x))*100 for x in reversed(ipcw["ci"])]
    effect_point = (1-D(ipcw["hr"]))*100
    assert effect_ci == [D("-6"),D("30")] and effect_point == 14
    print(f"Global post-hoc IPCW reduction point {effect_point}%; transformed CI [{effect_ci[0]}%, {effect_ci[1]}%].")
    print("OK")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        evidence = json.load(sys.stdin)
    else:
        evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(evidence)
