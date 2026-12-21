"""R221 public aggregate cross-publication bounds; no patient records."""
from fractions import Fraction
from decimal import Decimal, localcontext
import json


def fstr(x, n=8):
    with localcontext() as ctx:
        ctx.prec = 40
        return str((Decimal(x.numerator) / x.denominator).quantize(Decimal(10) ** -n))


def pct(k, n):
    return fstr(Fraction(100 * k, n))


cn = {"total": 30, "ACC": 17, "other": 13}
en = {"total": 28, "ACC": 18, "other": 10}
cap = sum(min(cn[l], en[l]) for l in ["ACC", "other"])
# At an exact nesting, the two omitted rows could have been any of the
# listed histology categories before a change in its set or classification.
nest_options = [
    {"excluded_cn_ACC": a, "cn_ACC_retained": cn["ACC"]-a,
     "minimum_ACC_label_additions_at_that_exclusion_count": en["ACC"]-(cn["ACC"]-a)}
    for a in range(cn["total"]-en["total"]+1)
]
least_switch = min(x["minimum_ACC_label_additions_at_that_exclusion_count"] for x in nest_options)
assert cap == 27 and least_switch == 1
assert round(float(Fraction(1700, 30)), 1) == 56.7
assert round(float(Fraction(1800, 28)), 1) == 64.3

parent, acc, examined, positive = 23, 17, 10, 3
missing = acc - examined
bounds = [positive, positive + missing]
assert missing == 7 and bounds == [3, 10]
assert round(float(Fraction(acc * 100, parent)), 1) == 73.9

out = {
    "historical_lineage": {
        "CN": {**cn, "ACC_percent": pct(cn["ACC"], cn["total"])},
        "EN": {**en, "ACC_percent": pct(en["ACC"], en["total"])},
        "fixed_labels_overlap_cap": cap,
        "fixed_labels_minimum_EN_only": en["total"]-cap,
        "fixed_labels_minimum_CN_only": cn["total"]-cap,
        "fixed_labels_minimum_union": cn["total"]+en["total"]-cap,
        "with_nesting_minimum_ACC_class_additions": least_switch,
        "nesting_sensitivity": nest_options,
    },
    "adult_Wuhan_nodal_assessment": {
        "adult_sublingual_malignant_parent": parent,
        "separate_ACC_n": acc,
        "ACC_percent_of_parent": pct(acc, parent),
        "assessed_ACC_n": examined,
        "observed_positive_n": positive,
        "assessed_subgroup_percent": pct(positive, examined),
        "remainder_with_undefined_status_under_same_pathology_assessment": missing,
        "possible_full_ACC_crude_percentage_extremes": [pct(n, acc) for n in bounds],
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
