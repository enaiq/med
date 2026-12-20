#!/usr/bin/env python3
"""Round 137: offline arithmetic on source-published aggregate data."""
import json
from fractions import Fraction
from math import comb, erfc, floor, sqrt
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def precision(label):
    return len(label.partition(".")[2])


def decimal_close(value, label):
    """Half-open positive rounding cell, exact when value is a Fraction."""
    target = Fraction(label)
    half_step = Fraction(1, 2 * 10 ** precision(label))
    return target - half_step <= value < target + half_step


def rate(k, n):
    return Fraction(100 * k, n)


def numerators(n, label):
    return [k for k in range(n + 1) if decimal_close(rate(k, n), label)]


def denominators(k, max_n, label):
    return [n for n in range(k, max_n + 1) if decimal_close(rate(k, n), label)]


def tests(k1, n1, k2, n2):
    """One degree of freedom chi-square; Yates; probability-ordered exact Fisher."""
    a, b, c, d = k1, n1 - k1, k2, n2 - k2
    n, k = n1 + n2, a + c
    determinant = abs(a * d - b * c)
    divisor = n1 * n2 * k * (n - k)
    pearson = erfc(sqrt(n * determinant ** 2 / divisor / 2))
    yates = erfc(sqrt(n * max(0, determinant - n / 2) ** 2 / divisor / 2))
    obs_weight = comb(n1, a) * comb(n2, c)
    weights = [comb(n1, aa) * comb(n2, k - aa)
               for aa in range(max(0, k - n2), min(k, n1) + 1)]
    fisher = sum(w for w in weights if w <= obs_weight) / comb(n, k)
    return pearson, yates, fisher


def fmt(x):
    return f"{float(x):.10f}"


h = E["hchtog1909"]
first, second = h["first"], h["second"]
n = second["n"]
k = sum(first["ages_below_60"])
a = h["age_conservative_ceiling"]
m = Fraction(second["mean_age_report"]) - Fraction(1, 20)
s = Fraction(second["sd_age_report"]) + Fraction(1, 20)
v0 = k * (m - a) ** 2 / (n - k)
pop, sample = sqrt(v0), sqrt(v0 * n / (n - 1))
max_k = n * s ** 2 / (s ** 2 + (m - a) ** 2)
assert sum(first["arms"]) == first["n"] and sum(second["arms"]) == n
assert first["recruit"][0] == second["recruit"][0] and first["recruit"][1] < second["recruit"][1]
assert second["men"] + second["women"] == n
assert decimal_close(rate(second["men"], n), "76.1")
assert decimal_close(rate(second["women"], n), "23.9")
assert decimal_close(rate(second["stage_three"], n), "53.1")
assert pop > float(s) and floor(max_k) == 40
print(f"HCHTOG1909: n={n}; early age <60 n={k}; population SD >= {fmt(pop)};"
      f" sample SD >= {fmt(sample)}; k <= {fmt(max_k)} (integer {floor(max_k)}).")
assert [numerators(nn, p) for nn, p in zip(second["arms"], second["pcr_pct"])] == [[], []]
cands = [denominators(events, maxn, p) for events, maxn, p in
         zip(second["deaths90_n"], second["arms"], second["deaths90_pct"])]
assert cands == [[165], list(range(157, 164))]
a_death, b_death = second["deaths90_n"]
matches = [(aa, bb, tests(a_death, aa, b_death, bb)) for aa in cands[0] for bb in cands[1]
           if decimal_close(tests(a_death, aa, b_death, bb)[0], second["deaths90_p_report"])]
assert len(matches) == 1 and matches[0][:2] == (165, 162)
den_a, den_b, p = matches[0]
pcr_n = [numerators(nn, label) for nn, label in zip((den_a, den_b), second["pcr_pct"])]
assert pcr_n == [[43], [10]] and p[1:] == (1.0, 1.0)
print(f"  pCR numerators at randomized n: none/none; mortality denominators {cands};"
      f" Pearson-compatible {den_a}/{den_b} P={fmt(p[0])}; Yates/Fisher {p[1:]};"
      f" conditional pCR numerators {pcr_n}.")

pth = E["pathology"]
alt = {}
for trial in pth["rows"]:
    raw = rate(trial["pcr_count"], trial["pcr_population"])
    alt[trial["id"]] = rate(trial["pcr_count"], trial["initial"])
    assert decimal_close(raw, trial["consensus_pct"])
    print(f'{trial["id"]}: pCR {float(raw):.6f}% source; {float(alt[trial["id"]]):.6f}%'
          ' observed count over full arm/enrollment.')
es, nice, td, sin = pth["rows"]
assert rate(es["pcr_count"], es["pcr_population"]) < rate(sin["pcr_count"], sin["pcr_population"])
assert alt[es["id"]] > alt[sin["id"]]
for denom, label in [(td["surgery"], "44.4"), (td["initial"], "35.6")]:
    assert decimal_close(rate(td["pcr_count"] - td["in_situ_in_pcr"], denom), label)
escort = pth["escort"]
assert [sum(escort[key]) for key in ("randomized", "safety", "surgery", "r0")] == [391, 387, 333, 319]
assert all(decimal_close(rate(k, n), label) for k, n, label in
           zip(escort["pcr_counts"], escort["randomized"], escort["pcr_pct"]))
assert decimal_close(rate(*escort["first_arm_trae_ge3"]), "34.1")
assert decimal_close(rate(*sin["trae_ge3"]), "30.4")
na = pth["nice"]
assert nice["surgery"] + sum(na["no_surgery_reasons_counts"]) == nice["initial"]
assert rate(nice["surgery"], nice["initial"]) == 85
assert not decimal_close(rate(nice["surgery"], nice["initial"]), na["surgery_text_pct"])
assert decimal_close(rate(*na["completed_two_cycles"]), "91.7")
assert decimal_close(rate(*na["recurrence_follow_up"]), "37.3")
print("  ESCORT-NEO total randomized/safety/surgery/R0: 391/387/333/319;"
      " NICE surgery 85.0%; TD-NICE pCR without two in-situ classifications: 44.4%/35.6%.")

hu = E["huang"]
u, v = hu["joint_chemo"]
assert not numerators(hu["consensus_grade3plus_n"], hu["consensus_grade3plus_pct"])
assert decimal_close(rate(*hu["source_hematology_counts"][0]), "13.0")
assert rate(*hu["source_nonhematology_counts"][0]) == 20
assert sum(hu["clinical_R_sums_combined"]) == u + 1 and sum(hu["table_R_sums_combined"]) == u
print("Huang consensus grade>=3 13.4%: zero integer numerators at n=23.")
k1, k2 = hu["source_reported_pcr"]
p_pcr = tests(k1, u, k2, v)
assert float(hu["source_reported_pcr_P"]) < 0.05 < min(p_pcr)
print("  pCR: Pearson/Yates/Fisher", ", ".join(map(fmt, p_pcr)))
x, y = hu["trg_0_to_4"]
assert [sum(x[2:]), sum(y[2:])] == hu["trg_ge2_counts"]
assert decimal_close(rate(sum(x[2:]), sum(x)), "76.2")
assert not decimal_close(rate(sum(x[2:]), sum(x)), hu["trg_ge2_printed_pct"][0])
assert decimal_close(rate(sum(x[1:]), sum(x)), hu["trg_ge2_printed_pct"][0])
assert decimal_close(rate(sum(y[2:]), sum(y)), hu["trg_ge2_printed_pct"][1])
p_trg = tests(sum(x[2:]), sum(x), sum(y[2:]), sum(y))
assert float(hu["trg_ge2_P_printed"]) < 0.05 < min(p_trg)
print("  TRG >=2: reconstructed 16/21 and 13/26; Pearson/Yates/Fisher", ", ".join(map(fmt, p_trg)))
for field in ("table2_orr", "table2_dcr"):
    aa, bb = hu[field]
    p = tests(aa, u, bb, v)[2]
    assert decimal_close(p, hu[field + "_P"])
    print(f"  {field} Fisher {fmt(p)}, rounds to {hu[field + '_P']}.")
