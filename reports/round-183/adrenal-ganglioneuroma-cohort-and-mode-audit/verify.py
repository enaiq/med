"""Public grouped counts only; exact comparison and arithmetic, Python 3 stdlib."""
from fractions import Fraction
from math import comb
import json


def rounded_percent(k, n):
    return round(float(Fraction(100*k,n)),9)


def fisher_prob_ordered_two_sided(row_a, row_b):
    """Probability-ordered 2-by-k exact test with fixed marginals."""
    if len(row_a) != len(row_b):
        raise ValueError("length")
    col = [a+b for a,b in zip(row_a,row_b)]
    na = sum(row_a)
    n = sum(col)
    observed = 1
    for a,m in zip(row_a,col):
        observed *= comb(m,a)

    def count(j, remaining, weight):
        if j==len(col):
            return weight if remaining==0 and weight<=observed else 0
        successors = sum(col[j+1:])
        lo, hi = max(0,remaining-successors),min(remaining,col[j])
        return sum(count(j+1,remaining-k,weight*comb(col[j],k)) for k in range(lo,hi+1))

    return Fraction(count(0,na,1),comb(n,na))


external_sizes = [10,18,17,22,29,35,15,27,51,35,10,42,15,50]
review_fan_row_index = 5  # Table 2 'Fan, 2014', not the other 35-person row
external = sum(external_sizes)
current = 45
pooled = 421
formal_bibliography_fan_n = 80
if_independent_size_replacement = external-external_sizes[review_fan_row_index]+formal_bibliography_fan_n
assert len(external_sizes)==14 and external==376
assert external+current==pooled and if_independent_size_replacement==pooled

# Published Table 1 has aggregate columns only, ordered as in the table.
pure_modes = [21,4,0,0]
composite_modes = [13,1,5,1]
pure_n,comp_n = sum(pure_modes),sum(composite_modes)
assert (pure_n,comp_n)==(25,20) and pure_n+comp_n==current
whole_p = fisher_prob_ordered_two_sided(pure_modes,composite_modes)
binary_p = fisher_prob_ordered_two_sided(
    [pure_modes[0],pure_n-pure_modes[0]],
    [composite_modes[0],comp_n-composite_modes[0]],
)
assert round(float(whole_p),3)==.009 and float(binary_p)>.17

xie_n_printed_in_review = 42
xie_discovery_mode_sum = sum((28,20,4))
assert xie_discovery_mode_sum-xie_n_printed_in_review==10

out={
    "review_table_2_provenance": {
        "n_external_studies": len(external_sizes),
        "external_row_sizes_in_published_order": external_sizes,
        "sum_of_the_external_rows": external,
        "current_study_n": current,
        "sum_with_current_study": external+current,
        "printed_pooled_n": pooled,
        "fan_2014_table_n": external_sizes[review_fan_row_index],
        "fan_2017_explicit_reference_original_n": formal_bibliography_fan_n,
        "difference_in_those_n_values": formal_bibliography_fan_n-external_sizes[review_fan_row_index],
        "external_sum_under_one_row_size_replacement_only": if_independent_size_replacement,
    },
    "discovery_mode_exact_tests": {
        "pure_n_vs_composite_n": [pure_n,comp_n],
        "incidental_counts_pure_vs_composite": [pure_modes[0],composite_modes[0]],
        "incidental_percent_pure_vs_composite": [
            rounded_percent(pure_modes[0],pure_n),rounded_percent(composite_modes[0],comp_n)
        ],
        "full_four_category_exact_two_sided_p": round(float(whole_p),12),
        "incidental_vs_other_binary_exact_two_sided_p": round(float(binary_p),12),
        "printed_p": .009,
    },
    "review_xie_row_conditional_check_only": {
        "printed_n": xie_n_printed_in_review,
        "printed_discovery_mode_aggregate_sum": xie_discovery_mode_sum,
        "excess_if_exclusive_same_population": xie_discovery_mode_sum-xie_n_printed_in_review,
    },
}
print(json.dumps(out,indent=2,ensure_ascii=False))
