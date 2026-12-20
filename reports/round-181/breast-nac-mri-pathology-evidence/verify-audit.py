"""Reproduce aggregate NAC evidence from adjacent JSON; Python 3 stdlib only."""
import json
from fractions import Fraction as F
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def rounded(x, digits):
    """Decimal round-half-up of a nonnegative exact rational."""
    scale = 10 ** digits
    y = x * scale + F(1, 2)
    z = y.numerator // y.denominator
    if not digits:
        return str(z)
    return f"{z // scale}.{z % scale:0{digits}d}"


def matches(n, printed, digits):
    return [k for k in range(n + 1) if rounded(F(100*k, n), digits) == printed]


def metrics(m):
    tp, fp, fn, tn = m
    return {
        "se": F(tp, tp + fn), "sp": F(tn, tn + fp),
        "ppv": F(tp, tp + fp) if tp + fp else None,
        "npv": F(tn, tn + fn) if tn + fn else None,
        "accuracy": F(tp + tn, sum(m))
    }


def candidate_matrices(p, q, row):
    return [[tp, q-tn, p-tp, tn]
            for tp in matches(p, row["se"], row["digits"])
            for tn in matches(q, row["sp"], row["digits"])]


def detail(p, q, row):
    keys = ("ppv", "npv", "accuracy")
    result = []
    for m in candidate_matrices(p, q, row):
        rates = metrics(m)
        shown = {k: rounded(100*x, row["digits"]) if x is not None else None
                 for k, x in rates.items()}
        result.append({"matrix": m, "recomputed_percent": shown,
                       "recomputed_exact_percent": {k: str(100*x) if x is not None else None
                                                   for k, x in rates.items()},
                       "fits_emitted_labels": {
                           k: shown[k] == row[k+"_label"] for k in keys if k+"_label" in row}})
    return result


d = data["dalonzo"]
dd = {}
for row in d["rows"]:
    rows = detail(d["reference_positive"], d["reference_negative"], row)
    assert len(rows) == 1
    one = rows[0]
    p, n = one["recomputed_percent"]["ppv"], one["recomputed_percent"]["npv"]
    one["fits_exchanged_ppv_npv_labels"] = (p, n) == (row["npv_label"], row["ppv_label"])
    dd[row["label"]] = one
assert dd["3D_automatic_best"]["fits_exchanged_ppv_npv_labels"]
assert all(dd["2D_manual_best"]["fits_emitted_labels"].values())
assert not any(dd["3D_automatic_best"]["fits_emitted_labels"].values())

m = data["mariscotti"]
mr = {"se": m["se_printed"], "sp": m["sp_printed"], "digits": m["printed_digits"],
      "accuracy_label": m["accuracy_printed"]}
mp = detail(m["disease_units"], m["reference_other"], mr)
mn = detail(m["reference_other"], m["disease_units"], mr)
assert len(mp) == len(mn) == 1
assert not mp[0]["fits_emitted_labels"]["accuracy"] and mn[0]["fits_emitted_labels"]["accuracy"]
p, f, a, n = mn[0]["matrix"]
mn[0]["relabeled_to_invasion_positive_matrix"] = [n, a, f, p]
mn[0]["relabeled_to_invasion_positive_se_sp_percent"] = [
    rounded(100*metrics([n, a, f, p])[k], 5) for k in ("se", "sp")
]

w = data["wen"]
ww = {}
for row in w["cutoff_features"]:
    mats = candidate_matrices(w["reference_positive"], w["reference_negative"], row)
    assert len(mats) == 1
    counts = mats[0]
    val = metrics(counts)
    auc = (val["se"]+val["sp"])/2
    out = {"matrix": counts, "binary_auc_exact": str(auc), "binary_auc_9_decimals": rounded(auc, 9),
           "matches_reported_auc_at_three_decimals": rounded(auc, 3) == row["published_auc"]}
    if row["label"] == "TND_at_0.75_cm":
        tp, fp, fn, tn = counts
        pairs = w["reference_positive"] * w["reference_negative"]
        out["rank_pair_count"] = pairs
        out["continuous_auc_range_given_binary_point"] = [
            rounded(F(tp*tn, pairs), 9), rounded(1-F(fp*fn, pairs), 9)]
        out["one_synthetic_correctly_ordered_pair_count"] = 4792
        out["synthetic_continuous_auc"] = rounded(F(4792, pairs), 9)
        assert tp*tn <= 4792 <= pairs-fp*fn
        assert rounded(F(4792, pairs), 3) == row["published_auc"]
    ww[row["label"]] = out
assert [row["matches_reported_auc_at_three_decimals"] for row in ww.values()] == [False, True, True]
ref = w["printed_mismatched_reference_test"]
wr = {f"{ref['positive']}_and_{ref['negative']}_nominal": candidate_matrices(ref["positive"], ref["negative"], ref),
      "reference_15_242_as_described_in_wen": candidate_matrices(
          ref["reference_15_elsewhere"]["positive"], ref["reference_15_elsewhere"]["negative"], ref)}
assert wr["36_and_71_nominal"] == [[31, 12, 5, 59]]
assert wr["reference_15_242_as_described_in_wen"] == []

l = data["liao"]
assert l["reference_positive"] + l["reference_negative"] == l["total_original"]
lo = {}
for row in l["observers"]:
    a = detail(l["reference_positive"], l["reference_negative"], row)
    b = detail(l["reference_positive"], l["total_in_downstream"]-l["reference_positive"], row)
    assert len(a) == 1 and all(a[0]["fits_emitted_labels"].values())
    assert not any(all(x["fits_emitted_labels"].values()) for x in b)
    lo[row["label"]] = {"original_nominal_margins": a, "hypothetical_714_with_56_held": b}
c = data["cho"]
cc = detail(c["reference_positive"], c["reference_negative"], c["row"])
assert len(cc) == 1 and all(cc[0]["fits_emitted_labels"].values())
results = {
  "matrix_order": ["TP", "FP", "FN", "TN"],
  "rounding": "nearest decimal, ties upward",
  "dalonzo": {"abstract_conditional": dd,
              "evaluable_share_percent": rounded(F(100*d["evaluable"], d["entered"]), 6)},
  "mariscotti_threshold": {"positive_is_invasion": mp, "positive_is_noninvasion": mn},
  "wen_179": {"conditional_binary_counts_auc": ww, "citation_case_pool_candidates": wr},
  "liao": {"negative_plus_positive": l["reference_negative"]+l["reference_positive"],
           "citation_count_delta": l["total_in_downstream"]-l["total_original"],
           "readers": lo},
  "cho_correctly_cited_control": cc
}
print(json.dumps(results, ensure_ascii=False, indent=2, sort_keys=True))
