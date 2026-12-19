#!/usr/bin/env python3
import json
import math
from pathlib import Path

J = json.loads(Path(__file__).with_name("inputs.json").read_text())
N = J["study_identity"]


def rounded_pct(k, n, printed):
    # Exact conventional nearest integer percentage: printed-.5 <= 100k/n < printed+.5.
    return (2 * printed - 1) * n <= 200 * k < (2 * printed + 1) * n


def possible_n(k, pct, max_n):
    return [n for n in range(k, max_n + 1) if rounded_pct(k, n, pct)]


def possible_k(n, pct):
    return [k for k in range(n + 1) if rounded_pct(k, n, pct)]


def fisher(k1, n1, k2, n2):
    k = k1 + k2
    a, b = max(0, k-n2), min(k, n1)
    obsw = math.comb(n1, k1) * math.comb(n2, k2)
    vals = [math.comb(n1, i)*math.comb(n2, k-i) for i in range(a, b+1)]
    return sum(v for v in vals if v <= obsw)/math.comb(n1+n2, k)


def pearson(k1, n1, k2, n2):
    p = (k1 + k2) / (n1 + n2)
    z = (k1/n1-k2/n2) / math.sqrt(p*(1-p)*(1/n1+1/n2))
    return math.erfc(abs(z)/math.sqrt(2))


def pvals(k1, n1, k2, n2):
    return {"counts": [k1, k2], "denoms": [n1,n2], "pearson": pearson(k1,n1,k2,n2),
            "fisher_probability_ordering_2_sided": fisher(k1,n1,k2,n2)}


original = J["english2012_FAS_table2_week16_domain_endpoint"]
labels2015 = J["williams2026_table2_label_Zhang2015_memantine_16w_as_change"]
match = {k: sum(a == b for a,b in zip(v, labels2015[k])) for k,v in original.items()}
assert all(x == 5 for x in match.values()) and len(match) == 6
assert original["orientation"][:4] == original["visual space"][:4]
assert original["orientation"][4] != original["visual space"][4]
W = {"2026_table2_vs_2012_primary_matching_numeric_cells_by_domain": match,
     "matched_numeric_cell_total": sum(match.values()),
     "eligible_sample_counts": {k: sum(N[k]) for k in ("random","fas","completed")},
     "registry_actual_minus_article_random": N["registry_actual_enrollment"]-sum(N["random"])}
W["random_to_completed_attrition"] = [n-c for n,c in zip(N["random"],N["completed"])]
# Independent binomial summaries, NOT the article's by-center CMH test.
n1, n2 = N["fas"]
W["figure3_unstratified"] = {}
for row in J["english2012_Figure3_responders_improvement_pct"]:
    k1s = possible_k(n1, row["percentage"][0])
    k2s = possible_k(n2, row["percentage"][1])
    W["figure3_unstratified"][row["more_than"]] = [
        pvals(k1, n1, k2, n2) for k1 in k1s for k2 in k2s]
W["figure3_gt0_counts_documented_in_text"] = W["figure3_unstratified"][0][0]["counts"]
assert W["figure3_gt0_counts_documented_in_text"] == [90, 84]

E = J["english2012_secondary_threshold_end_point_lt_20"]
k1,k2 = E["count"]
p1,p2 = E["percent"]
possible = [possible_n(k1, p1, n1),possible_n(k2, p2, n2)]
W["endpoint_score_lt20_compatible_denominators"] = possible
W["endpoint_score_lt20_if_full_FAS_pct"] = [100*k1/n1,100*k2/n2]
W["endpoint_score_lt20_possible_crude_tests"] = [
    pvals(k1,a,k2,b) for a in possible[0] for b in possible[1]
]

# Finite-set one-sided moment bound, using most favorable edges of rounding intervals.
P = J["primary_16week_ADAS_cog11_improvement"]
half_unit = .5*10**(-P["printed_digits"])
bound = []
for n, mu, sd, pct in zip(N["fas"],P["mean"],P["sd"], J["csr2005_claim_more_than_20"]):
    v = (n-1)*(sd+half_unit)**2/n
    q = v/(v+(20-mu-half_unit)**2)
    count = possible_k(n,pct)
    assert min(count) > math.floor(n*q)
    bound.append({"pct_upper_bound": 100*q, "count_upper_bound": math.floor(n*q),
                  "csr_claimed_count_under_FAS": count})
assert all(a>b for a,b in zip(J["csr2005_claim_more_than_20"],
    J["english2012_Figure3_responders_improvement_pct"][-1]["percentage"]))
W["CSR_gt20_nested_event_comparison"] = {
    "csr_claim_gt20_pct": J["csr2005_claim_more_than_20"],
    "csr_and_figure3_gt10_pct": J["english2012_Figure3_responders_improvement_pct"][-1]["percentage"],
    "moment_bound_tolerant_to_mean_sd_rounding": bound
}
W["mean_improvement_unadjusted_MD_galantamine_minus_donepezil"] = P["mean"][0]-P["mean"][1]
W["csr_vs_cn_same_nighttime_p_opposite_favored_arm"] = (
    J["china2006_npi_nighttime"]["p"] == J["csr2005_npi_nighttime"]["p"] and
    J["china2006_npi_nighttime"]["reported_favors"] != J["csr2005_npi_nighttime"]["reported_favors"])
A=J["english2012_table3_any_ae"]
W["safety_any_ae_from_printed_heads_pct"] = [100*k/n for k,n in zip(A["count"],A["denom"])]
W["safety_any_ae_donepezil_47pct_compatible_heads"] = possible_n(A["count"][1],A["percent"][1],A["denom"][1])
U=J["liu2025_nma"]
C=J["chu2007_open_historical_control"]
assert U["table2_chu_2007"][:2] == [C["active_completed_at_12mo_24mo"][0],C["historical_control_group"]]
W["NMA_Chu2007_count_fingerprint"] = {
    "printed_followup_months": U["table2_chu_2007"][2],
    "printed_treatment_n": U["table2_chu_2007"][0],
    "matches_original_treatment_completions_at_month": 12,
    "original_treatment_completions_at_24mo": C["active_completed_at_12mo_24mo"][1],
    "control_n": C["historical_control_group"]
}
# Add the printed numeric cells, one contribution per displayed number.
armrows = U["table2_n_columns_all_rows"]
sums = {name: sum(eg+cg) for name,eg,cg in armrows}
assert len(sums) == U["enrolled_study_count"] and sum(sums.values()) == U["table2_printed_total"]
chu_n = next(k for name,k in sums.items() if name.startswith("Chu et al."))
sims_n = next(k for name,k in sums.items() if name.startswith("Sims et al."))
sims = J["sims2023_one_randomized_trial"]
overlap = sum(sims["low_medium_tau"])
assert sims["subset_is_contained_in_combined"] and overlap+sum(sims["combined_all"])==sims_n
W["NMA_table2_headline_reconstruction"] = {
    "table2_rows": sums, "published_total": sum(sums.values()),
    "historical_Chu_row": chu_n, "within_RCT_Sims_overlap": overlap,
    "omit_Chu_row_only": sum(sums.values())-chu_n,
    "remove_known_Sims_subset_duplicate_only": sum(sums.values())-overlap,
    "make_two_specified_changes_only": sum(sums.values())-chu_n-overlap
}
print(json.dumps(W,indent=2,ensure_ascii=False))
