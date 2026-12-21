#!/usr/bin/env python3
"""Verify the published table and cited operating-point summaries offline."""
import json
from fractions import Fraction
from pathlib import Path

NEAREST = "nearest_half_up"
TRUNCATED = "truncated"

def display(value, places=1, mode=NEAREST):
    """Format a nonnegative rational number at a fixed precision."""
    scale = 10 ** places
    scaled = value * scale
    if mode == NEAREST:
        scaled += Fraction(1, 2)
    ticks = scaled.numerator // scaled.denominator
    integer, decimal = divmod(ticks, scale)
    return f"{integer}.{decimal:0{places}d}" if places else str(integer)

def as_pct(k, n):
    return Fraction(100 * k, n)

def modes(value, printed):
    places = len(printed.partition(".")[2])
    return [method for method in (NEAREST, TRUNCATED)
            if display(value, places, method) == printed]

def candidates(n, printed, allow_truncation):
    return [(k, matched) for k in range(n + 1)
            if (matched := modes(as_pct(k, n), printed))
            and (allow_truncation or NEAREST in matched)]

def comparison(tp, tn, positives, negatives):
    fn, fp = positives - tp, negatives - tn
    lr = Fraction(tp, positives) / Fraction(fp, negatives) if fp else None
    return {"tp": tp, "fn": fn, "tn": tn, "fp": fp,
            "sensitivity_pct": float(as_pct(tp, positives)),
            "specificity_pct": float(as_pct(tn, negatives)),
            "accuracy_pct": float(as_pct(tp + tn, positives + negatives)),
            "positive_likelihood_ratio": float(lr) if lr is not None else None}

def audit(data):
    w, c = data["wang"], data["sawlani_discussion"]
    n, rn, rec = w["patients"], w["reference_rn"], w["reference_recurrence"]
    layout = []
    for row in w["location_rows"]:
        obs = row["total_pct"]
        k = row["total_n"]
        fit = [n0 for n0 in range(max(1, k), n + 1)
               if display(as_pct(k, n0)) == obs]
        layout.append({"site": row["site"], "total_n": k, "printed_total_pct": obs,
                       "arms_counts_close": row["rn_n"] + row["rec_n"] == k,
                       "within_rn_matches_29": display(as_pct(row["rn_n"], rn)) == row["rn_pct"],
                       "within_recurrence_matches_27": display(as_pct(row["rec_n"], rec)) == row["rec_pct"],
                       "full_cohort_pct_nearest": display(as_pct(k, n)),
                       "recurrence_denominator_pct_nearest": display(as_pct(k, rec)),
                       "all_total_denominator_matches_up_to_56": fit})
    exceptions = [x for x in layout if x["printed_total_pct"] != x["full_cohort_pct_nearest"]]
    common = sorted(set.intersection(*(set(x["all_total_denominator_matches_up_to_56"]) for x in exceptions)))
    primary = []
    for row in w["diagnostic_rows"]:
        solutions = []
        for tp, se_modes in candidates(rec, row["se_pct"], True):
            for tn, sp_modes in candidates(rn, row["sp_pct"], True):
                fp = rn - tn
                if not fp:
                    continue
                lr = Fraction(tp, rec) / Fraction(fp, rn)
                if display(lr) == row["lr_plus"]:
                    solutions.append({**comparison(tp, tn, rec, rn),
                                      "sensitivity_display_modes": se_modes,
                                      "specificity_display_modes": sp_modes})
        primary.append({"model": row["model"], "matches_all_printed_fields_with_allowed_display_modes": solutions})
    downstream = [comparison(tp, tn, rec, rn)
                  for tp, _ in candidates(rec, c["reported_se_pct"], False)
                  for tn, _ in candidates(rn, c["reported_sp_pct"], False)]
    return {"location_table": {
                "total_people_and_target_lesions": n,
                "sum_counts": sum(x["total_n"] for x in layout),
                "sum_reference_negatives": sum(x["rn_n"] for x in w["location_rows"]),
                "sum_reference_positives": sum(x["rec_n"] for x in w["location_rows"]),
                "sum_printed_total_pct": float(sum(Fraction(x["printed_total_pct"]) for x in layout)),
                "sum_full_cohort_individually_rounded_pct": float(sum(Fraction(x["full_cohort_pct_nearest"]) for x in layout)),
                "common_denominator_for_inconsistent_totals": common,
                "rows": layout},
            "reference_roles": {"histology": w["histology_rn"] + w["histology_recurrence"],
                                "other_clinical_imaging": w["clinical_rn"] + w["clinical_recurrence"]},
            "wang_work_points": primary,
            "hypothetical_sawlani_citation_using_only_wang_denominators": downstream}

if __name__ == "__main__":
    source = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(source.read_text(encoding="utf-8"))),
                     ensure_ascii=False, indent=2))
