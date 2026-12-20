#!/usr/bin/env python3
"""Offline reconstruction from printed aggregate numbers. Nothing is fetched."""
import json
from fractions import Fraction as F
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))

def pp(n, d):
    return 100*F(n, d)

def exact_candidates(text, denom):
    digits = len(text.partition(".")[2])
    r = F(text)
    h = F(1, 2 * 10**digits)
    return [n for n in range(denom+1) if r-h <= pp(n, denom) < r+h]

def uniquely(texts, denoms):
    out = [exact_candidates(p, n) for p,n in zip(texts, denoms)]
    assert all(len(x) == 1 for x in out)
    return [x[0] for x in out]

def dif(pair):
    return F(pair[0])-F(pair[1])

def num(x):
    return round(float(x), 9)

A, E = DATA["alina"], DATA["elevate"]
AT = A["known_tumor_sizes_table1"]
AQ = A["dfs_3yr_pct"]
AF = A["dfs_4yr_updated"]
AC = A["cns_exploratory"]
an = sum(A["itt_n"])
known_by_arm = [i+j for i,j in zip(AT["size_le_3"],AT["size_gt_3"])]
known = sum(known_by_arm)
small = sum(AT["size_le_3"])
assert A["ib_size_gate_cm"] == A["domestic_all_size_gate_cm"] > 3
assert (an, known_by_arm, known, small) == (257, [129,127], 256, 147)
assert AT["results_published_pair"] == [small,an]
assert set(exact_candidates(AT["results_published_percent"],an)) == set()
assert exact_candidates(AT["table_pooled_percent_le_3"],known) == [small]
assert uniquely(AT["printed_percent_of_known_le_3"],known_by_arm)==AT["size_le_3"]
assert sum(A["primary_n"]) == 231
assert AQ["domestic_print_order"] == list(reversed(AQ["itt"]))
assert all(F(x)<=F(y)<=F(z) for (x,z),y in zip(A["ema_itt_36mo_ci_pct"],AQ["itt"]))
assert [x+y for x,y in zip(AC["cns_event"],AC["death_first_in_definition"])] == AC["composite"]

en = E["itt_n"]
prior = uniquely(E["prior_adjuvant_chemo_esmo_pct"],en)
complement = [n-m for n,m in zip(en,prior)]
ib = uniquely(E["stage_ib_esmo_pct"], en)
primary = uniquely(E["stage_ii_iiib_esmo_pct"],en)
ER = E["dfs_2yr_pct"]
assert sum(en)==274 and prior==[94,97] and complement==[43,40]
assert ib==[34,35] and primary==[103,102] and [x+y for x,y in zip(ib,primary)]==en
assert ER["domestic"]==ER["primary"] and ER["domestic"]!=ER["itt"]
assert dif(ER["primary"])-dif(ER["itt"])==F("2.8")

print(json.dumps({
 "ALINA": {
  "trial_itt_n": an, "trial_primary_n": sum(A["primary_n"]),
  "confirmed_tumors_at_most_3cm": small,
  "tumor_size_known_n_by_arm":known_by_arm,
  "missing_size_n_by_arm":[i-j for i,j in zip(A["itt_n"],known_by_arm)],
  "confirmed_small_fraction_of_itt_lower_bound_pct":num(pp(small,an)),
  "small_of_known_pct":num(pp(small,known)),
  "printed_57_4_pct_possible_numerator_given_257": exact_candidates(AT["results_published_percent"],an),
  "printed_57_4_pct_possible_numerator_given_256": exact_candidates(AT["table_pooled_percent_le_3"],known),
  "three_year_itt_difference_pp":num(dif(AQ["itt"])),
  "three_year_primary_difference_pp":num(dif(AQ["primary"])),
  "domestic_as_intervention_first_difference_pp":num(dif(AQ["domestic_print_order"])),
  "two_year_primary_difference_pp":num(dif(A["dfs_2yr_pct"]["primary"])),
  "two_year_itt_difference_pp":num(dif(A["dfs_2yr_pct"]["itt"])),
  "four_year_update_itt_difference_pp":num(dif(AF["itt_rates"])),
  "cns_only_observed_pct":[num(pp(k,n)) for k,n in zip(AC["cns_event"],A["itt_n"])],
  "cns_or_death_observed_pct":[num(pp(k,n)) for k,n in zip(AC["composite"],A["itt_n"])],
  "one_minus_cns_dfs_hr_pct": num(100*(1-F(AC["published_hr"])))
 },
 "ELEVATE": {
  "itt_n":sum(en), "prior_chemo_n_by_arm":prior, "without_prior_chemo_n_by_arm":complement,
  "without_prior_chemo_n":sum(complement),
  "without_prior_chemo_pct":num(pp(sum(complement),sum(en))),
  "stage_ib_by_arm":ib, "stage_ii_to_iiib_by_arm":primary,
  "stage_ii_to_iiib_n":sum(primary),
  "stage_ii_to_iiib_difference_pp":num(dif(ER["primary"])),
  "itt_difference_pp":num(dif(ER["itt"])),
  "two_estimands_difference_pp":num(dif(ER["primary"])-dif(ER["itt"]))
 }}, ensure_ascii=False, indent=2, sort_keys=True))
