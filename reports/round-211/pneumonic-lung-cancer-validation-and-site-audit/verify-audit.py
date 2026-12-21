#!/usr/bin/env python3
"""Recompute manuscript aggregate statistics without external queries."""
import json
import math
from fractions import Fraction
from pathlib import Path

def shown_pct(k, n, shown):
    if n <= 0:
        return False
    places = len(shown.partition(".")[2])
    final = Fraction(shown)
    step = Fraction(1, 2 * 10**places)
    return final - step <= Fraction(100 * k, n) < final + step

def possible_matrices(p, q, displayed):
    return [{"tp": tp, "fn": p-tp, "tn": tn, "fp": q-tn,
             "positive_denominator": p, "negative_denominator": q}
            for tp in range(p+1) for tn in range(q+1)
            if shown_pct(tp, p, displayed["sensitivity"])
            and shown_pct(tn, q, displayed["specificity"])
            and shown_pct(tp+tn, p+q, displayed["accuracy"])]

def site_rank_audit(sites):
    rates = {r["site"]: Fraction(r["train_ptma"], r["train_ptma"] + r["train_lp"]) for r in sites}
    results = {}
    for split in ("train", "validation"):
        positive_n = sum(r[f"{split}_ptma"] for r in sites)
        negative_n = sum(r[f"{split}_lp"] for r in sites)
        wins = ties = losses = 0
        for actor in sites:
            for control in sites:
                x = rates[actor["site"]]; y = rates[control["site"]]
                multiplicity = actor[f"{split}_ptma"] * control[f"{split}_lp"]
                wins += (x > y) * multiplicity
                ties += (x == y) * multiplicity
                losses += (x < y) * multiplicity
        pairs = positive_n * negative_n
        result = Fraction(2*wins + ties, 2*pairs)
        results[split] = {"wins": wins, "ties": ties, "losses": losses, "pairs": pairs,
                          "auc_exact": str(result), "auc": float(result)}
    return {"site_prevalence_from_training": {k: str(v) for k,v in rates.items()}, **results}

def wald_audit(rows):
    outgoing = []
    for x in rows:
        z = abs(x["b"] / x["se"])
        if x["se"] <= .0005:
            raise ValueError("Rounded SE limit requires positive endpoints")
        b, s = abs(x["b"]), x["se"]
        from_wald = math.erfc(math.sqrt(x["table_wald"]/2))
        from_b_and_se = math.erfc(z/math.sqrt(2))
        lo = math.erfc((b+.0005)/(s-.0005)/math.sqrt(2))
        hi = math.erfc((b-.0005)/(s+.0005)/math.sqrt(2))
        table_p = float(x["table_p"])
        outgoing.append({"feature": x["feature"], "printed_or": x["or"],
                         "printed_table_p": x["table_p"], "wald_from_rounded_b_se": z*z,
                         "p_from_rounded_b_se": from_b_and_se, "p_from_table_wald": from_wald,
                         "p_from_table_wald_displayed": f"{from_wald:.3f}",
                         "verified_p_precision": f"{from_wald:.3f}" == x["table_p"],
                         "p_range_allowing_3_decimal_b_se": [lo, hi],
                         "p_rounding_window_intersects": hi >= table_p-.0005 and lo < table_p+.0005})
    return outgoing

def audit(data):
    j = data["ji"]
    denoms = {split: (j[split]["ptma"],j[split]["lp"]) for split in ("train","validation")}
    outcomes = []
    for r in j["metrics_table3"]:
        p, q = denoms[r["split"]]
        item = {"model": r["model"], "split": r["split"],
                "ordinary_matches_nominal": possible_matrices(p,q,r)}
        if r["model"] == "nomogram" and r["split"] == "validation":
            n = p+q
            item["ordinary_matches_with_classes_swapped"] = possible_matrices(q,p,r)
            item["all_splits_with_same_total"] = [m for pp in range(1,n)
                                                 for m in possible_matrices(pp,n-pp,r)]
            item["sensitivity_first_compatible_fraction"] = next(
                {"numerator": k, "denominator": ss} for ss in range(1, n+1)
                for k in range(ss+1) if shown_pct(k,ss,r["sensitivity"]))
            item["sensitivity_fit_after_restricting_positive_subgroup"] = [
                {"numerator": k, "denominator": ss} for ss in range(1,p+1)
                for k in range(ss+1) if shown_pct(k,ss,r["sensitivity"])]
        outcomes.append(item)
    a = data["xiang"]
    return {
        "ji_table_3_integer_audit": outcomes,
        "ji_site_proxy": site_rank_audit(j["sites"]),
        "xiang_wald": wald_audit(a["wald_rows"]),
        "xiang_diagnostic_control": possible_matrices(a["pneumonic_type_adenocarcinoma_n"],
                                                       a["inflammatory_n"], a["global_diagnostic_metrics"])
    }

if __name__ == "__main__":
    source = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(source.read_text(encoding="utf-8"))),
                     ensure_ascii=False, indent=2))
