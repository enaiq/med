"""Offline check of public group-level units, arithmetic and display windows."""
import json
from math import exp, log
from pathlib import Path
from statistics import NormalDist


def inspect():
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["data"]
    m, s, c, lung = (d[k] for k in ("trial", "solid", "classification", "lung_OS"))
    assert sum(m["n"]) == m["actual_enrollment"] - m["excluded_from_analyses"] == 1776
    retained = [full - mm for full, mm in zip(m["n"], c["myeloma_assigned"])]
    assert retained == s["n"] and sum(retained) == 1597
    assert [sum(c[k]) for k in ("myeloma_assigned", "myeloma_raje_subset", "myeloma_fda_primary_type")] == [179, 180, 183]
    assert sum(c["nsclc"]) == lung["nsclc_n"] == 702
    assert sum(c["sclc"]) == 109
    assert sum(c["nsclc"] + c["sclc"]) == lung["all_lung_n"] == 811
    frac = 100 * lung["all_lung_n"] / sum(retained)
    assert round(frac, 2) == 50.78
    print("Actual enrollment minus analysis exclusions:", m["actual_enrollment"], "-", m["excluded_from_analyses"], "=", sum(m["n"]))
    print("Original assigned solid stratum:", retained, "total:", sum(retained))
    print("Assigned / Raje subset / FDA primary-type myeloma counts:", [sum(c[k]) for k in ("myeloma_assigned", "myeloma_raje_subset", "myeloma_fda_primary_type")])
    print(f"Any lung {lung['all_lung_n']}/{sum(retained)} = {frac:.6f}%; other {sum(retained)-lung['all_lung_n']}.")
    x = s["first_SRE"]["participants_with_event"]
    y = s["recurrent"]["events"]
    additional = [b - a for a, b in zip(x, y)]
    crude_events_per_randomized_ratio = (y[0] / retained[0]) / (y[1] / retained[1])
    assert additional == [92, 97] and round(crude_events_per_randomized_ratio, 4) == 0.8737
    assert round(m["first_SRE"]["median_months"][0] - m["first_SRE"]["median_months"][1], 1) == 4.3
    assert round(s["first_SRE"]["median_months"][0] - s["first_SRE"]["median_months"][1], 1) == 6.0
    assert round(s["first_SRE"]["p"], 3) == .017 and round(s["recurrent"]["p"], 3) == .048
    assert round(m["first_SRE"]["p_superiority_adjusted_cadth"], 2) == m["first_SRE"]["p_superiority_adjusted_reported"]
    print("First-event participants:", x, "; first-and-subsequent event counts:", y, "; differences:", additional)
    print(f"Crude events-per-randomized-person ratio: {crude_events_per_randomized_ratio:.8f};"
          f" published recurrence model rate ratio: {s['recurrent']['rr']:.2f}")
    syn = d["rounding_example"]
    p = syn["p_exact_candidate"]
    rr = syn["rr_exact_candidate"]
    z = NormalDist().inv_cdf(1 - p / 2)
    se = abs(log(rr)) / z
    q = NormalDist().inv_cdf(.975)
    ci = [exp(log(rr) - q * se), exp(log(rr) + q * se)]
    assert round(rr, 2) == s["recurrent"]["rr"]
    assert [round(v, 2) for v in ci] == s["recurrent"]["ci"]
    print(f"Independent display example (not a model refit): RR {rr:.3f}, P {p:.4f},"
          f" CI [{ci[0]:.8f}, {ci[1]:.8f}].")


if __name__ == "__main__":
    inspect()
