"""Recompute published R147 proportions and binomial congruence offline."""
import json
import math
import sys
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path

def pct(k, n):
    return Fraction(100 * k, n)

def q1(x):
    f = x if isinstance(x, Fraction) else Fraction(str(x))
    return (Decimal(f.numerator) / Decimal(f.denominator)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

def cdf(k, n, p):
    return sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(k + 1))

def binom_inv(k, n, target):
    lo, hi = 0.0, 1.0
    for _ in range(70):
        x = (lo + hi) / 2
        if cdf(k, n, x) > target:
            lo = x
        else:
            hi = x
    return (lo + hi) / 2

def cp(k, n):
    l = 0.0 if k == 0 else binom_inv(k - 1, n, 0.975)
    u = 1.0 if k == n else binom_inv(k, n, 0.025)
    return 100 * l, 100 * u

def candidate(kmin, kmax, v):
    target = tuple(q1(x) for x in v)
    return [(k, n) for n in range(kmin, kmax + 1) for k in range(n + 1)
            if q1(pct(k, n)) == target[0] and tuple(q1(x) for x in cp(k, n)) == target[1:]]

def main(d):
    p, c, o, f, s, g = (d[k] for k in ("promid","clarinet","ole","forte","symnet","getne"))
    assert sum(p["randomized"]) == 85
    assert sum(p["ki_at_most_two"]) == 81
    assert p["itt_events"][1] - p["citt_events"][1] == 1
    print(f"PROMID <=2%: {float(pct(sum(p['ki_at_most_two']), sum(p['randomized']))):.6f}%")
    assert c["reg_enrollment"] == c["screened"]
    assert c["screened"] - c["screen_fails"] == sum(c["core_random"]) == 204
    assert c["baseline_not_progression"] + c["baseline_progression"] == sum(c["core_random"])
    print(f"CLARINET core non-progressive: {float(pct(c['baseline_not_progression'], sum(c['core_random']))):.6f}%")
    assert sum(o["entrants"]) == o["eligible"] - o["not_entered"] == 89
    assert o["past_placebo_sd"] + o["past_placebo_pd"] == o["entrants"][1] == 47
    assert o["nhsa_past_placebo_failed_claim"] - o["past_placebo_pd"] == o["past_placebo_sd"] == 15
    assert o["core_original_random"] == c["core_random"]
    for arm, event in enumerate(c["core_endpoint_publications"]["ole_table4_core_plus_lan_followup_events"]):
        if arm == 1:
            assert event == c["core_endpoint_publications"]["core_events"][arm] + c["core_endpoint_publications"]["additional_placebo_event"]
    gain = Fraction(str(o["lan_augmented_median_pfs_and_ci"][0])) - Fraction(str(o["posthoc_selection_median_pfs"][0]))
    assert gain == Fraction("7.7")
    print("CLARINET OLE transitions:", o["entrants"], [o["past_placebo_sd"], o["past_placebo_pd"]],
          "core placebo and post-progression clocks:", o["placebo_core_median_pfs_and_ci"][0], o["past_placebo_pd_next_event_median_and_ci"][0])
    print("CLARINET OLE lanreotide descriptive median change in published sensitivity:", float(gain))
    print(f"SYMNET satisfaction {float(pct(s['satisfied'],s['questionnaire_evaluable'])):.6f}% of answered")
    assert s["enrolled"] - s["questionnaire_evaluable"] == 5
    assert round(pct(s["satisfied"], s["questionnaire_evaluable"])) == 76
    assert sum(g["n"]) == 535
    full, low, high = f["full_n"], f["low_n"], f["hi_pfs_n"]
    assert sum(full) == 99
    assert [a + b for a,b in zip(low, high)] == full
    diff = [Fraction(str(b[0]))-Fraction(str(a[0]))
            for a,b in zip(f["full_medians_ci"], f["low_medians_ci"])]
    assert diff == [Fraction("0.3"), Fraction("2.4")]
    assert sum(f["saes_all_cause"]) == 18
    assert sum(f["saes_related"]) == 0
    print("FORTE post-hoc vs full median shifts:", [float(x) for x in diff])
    print("FORTE SAE all-cause vs attributed:", sum(f["saes_all_cause"]), sum(f["saes_related"]))
    table = f["dcr_table3"]
    m = {label: [candidate(n,n,row) for row in table[label]] for label,n in f["dcr_table3_other_n"].items()}
    assert all(len(cell) == 1 for col in m.values() for cell in col)
    hits = [candidate(1,full[0],row) for row in table["midgut_hi"]]
    assert hits == [[(2,4)], [(0,4)]]
    assert all(not candidate(f["hi_table3_print_n"][0], f["hi_table3_print_n"][0], row)
               for row in table["midgut_hi"])
    for i, cell in enumerate(hits):
        (k, n), = cell
        lo, hi = cp(k, n)
        assert m["midgut_low"][i][0][0] + k == m["midgut_all"][i][0][0]
        print(f"FORTE midgut high DCR week {24+24*i}:", f"{k}/{n} [{lo:.8f}, {hi:.8f}]", "including partition closure")
    assert m["pancreas_hi"] == [[(0,5)]]
    print("FORTE pancreas high positive control:", f"0/5 [0, {cp(0,5)[1]:.8f}]")
    print("All other published DCR cell denominators retained:", m)
    print("PASS")

if __name__ == "__main__":
    data = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(data)
