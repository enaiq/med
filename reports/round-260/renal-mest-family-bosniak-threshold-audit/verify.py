"""Reconcile the published Bosniak class counts and displayed rates."""
from decimal import Decimal as D, ROUND_HALF_UP
import json

N_POS, N_NEG = 77, 36
HIGH_POS, LOW_NEG = 64, 24
printed = {"sensitivity": "87.0", "specificity": "66.7", "accuracy": "80.5"}

def pct(num, denom):
    return str((D(100) * D(num) / D(denom)).quantize(D("0.1"), ROUND_HALF_UP))

def metrics(tp, tn):
    return {
        "sensitivity": pct(tp, N_POS),
        "specificity": pct(tn, N_NEG),
        "accuracy": pct(tp + tn, N_POS + N_NEG),
    }

matches = [(tp, tn) for tp in range(N_POS + 1) for tn in range(N_NEG + 1)
           if metrics(tp, tn) == printed]
assert matches == [(67, 24)]
tp, tn = matches[0]
print(json.dumps({
    "clinical_printed_class_counts": {
        "predominantly_cystic_rcc_low_high": [13, HIGH_POS],
        "mest_family_low_high": [LOW_NEG, 12]
    },
    "replayed_same_category_iii_cutoff_percent": metrics(HIGH_POS, LOW_NEG),
    "published_percent": printed,
    "compatible_integer_tp_tn": matches,
    "same_cutoff_tp_tn_correct": [HIGH_POS, LOW_NEG, HIGH_POS + LOW_NEG],
    "printed_rates_tp_tn_correct": [tp, tn, tp + tn],
    "difference_tp_tn_correct": [tp - HIGH_POS, tn - LOW_NEG,
                                 tp + tn - HIGH_POS - LOW_NEG]
}, indent=2, ensure_ascii=False))
