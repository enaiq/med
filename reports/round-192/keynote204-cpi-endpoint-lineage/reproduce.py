"""Reproduce only published aggregate comparisons; Python standard library."""
import json
import math
from fractions import Fraction
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D = E["desai_cohort"]
K = E["keynote_204"]


def percent(k, n):
    return 100.0 * k / n


def candidates(n, display, decimals=1):
    """Integer simple-proportion candidates, half-up display window."""
    p = Fraction(display)
    h = Fraction(1, 2 * 10**decimals)
    return [k for k in range(n + 1) if p - h <= Fraction(100 * k, n) < p + h]


def bin_cdf(k, n, p):
    return sum(math.comb(n, i) * p**i * (1 - p)**(n-i) for i in range(k + 1))


def root_for_cdf(k, n, target):
    a, b = 0.0, 1.0
    for _ in range(65):
        c = (a + b) / 2
        if bin_cdf(k, n, c) > target:
            a = c
        else:
            b = c
    return (a + b) / 2


def cp95(k, n):
    return (root_for_cdf(k-1, n, 0.975), root_for_cdf(k, n, 0.025))


def log_symmetric_center_bounds(lower, upper):
    return math.sqrt((lower-.005)*(upper-.005)), math.sqrt((lower+.005)*(upper+.005))


assert sum(D["first_salvage_groups"].values()) == D["n"]
C = D["cpi_group_composition_aggregates"]
assert sum(C["contains_bv"]) == 61
assert sum(C["without_bv"]) == 4
assert sum(C["contains_bv"] + C["without_bv"]) == D["first_salvage_groups"]["cpi_containing"]
print("Desai: whole cohort 936; CPI category 65 = 61 with BV + 4 without BV.")
S = D["sex_aggregate"]
female, male = sum(S["female_by_arm"]), sum(S["male_by_arm"])
assert (female, male) == (S["female_print_total"][0], S["male_print_total"][0])
assert female + male == D["n"]
assert tuple(zip(S["female_by_arm"], S["male_by_arm"])) == ((345,383),(34,39),(36,29),(25,45))
assert [round(percent(x,D["n"])) for x in (female,male)] == [47,53]
assert [S["female_print_total"][1],S["male_print_total"][1]] == [43,57]
print(f"Desai sex: {female}/{D['n']}={percent(female,D['n']):.6f}%; "
      f"{male}/{D['n']}={percent(male,D['n']):.6f}% (printed 43%, 57%).")
single = D["exactly_one_line_bridged_print"]
others = [number for _,number in D["other_printed_lines"]]
assert single+others[0] == 965
assert sum(others) == 397
assert D["n"]-sum(others) == 539
assert single-(D["n"]-sum(others)) == 110
print("Desai conditional same denominator/definitions: 649+316=965 (over 936 by 29); "
      "mutually exclusive tail sum 397 leaves 539, 110 fewer than 649.")

ITT, SAF = K["randomized_itt"], K["as_treated_safety"]
R = K["orr_bicr"]
assert sum(ITT) == 304 and sum(SAF) == 300 and ITT == [151,153] and SAF == [148,152]
for j in range(2):
    n, m = ITT[j], SAF[j]
    k, c, p = R["counts"][j], R["best_complete"][j], R["best_partial"][j]
    assert c + p == k
    assert candidates(n,R["printed_percent_1dp"][j]) == [k]
    assert not candidates(m,R["printed_percent_1dp"][j])
    assert candidates(n,K["oncologist_efficacy_table"]["cr_printed_pct"][j]) == [c]
    assert candidates(n,K["oncologist_efficacy_table"]["pr_printed_pct"][j]) == [p]
    low, high = cp95(k,n)
    assert [round(100*low,1),round(100*high,1)] == R["exact_intervals_pct"][j]
    print(f"KEYNOTE-204 ORR {j+1}: {k}/{n}={percent(k,n):.6f}%, "
          f"exact95 [{100*low:.6f}%, {100*high:.6f}%]; "
          f"integer candidates at N={m}: []; same numerator/{m}={percent(k,m):.6f}%.")
    assert K["final_2026"]["complete"][j]+K["final_2026"]["partial"][j] == k
assert 0.00271 <= K["pfs_primary_bicr_iwg_includes_aggregate_followup_after_sct"]["predefined_boundary"]
assert round(R["stratified_nominal_p"], 3) == K["oncologist_efficacy_table"]["orr_p"]

for s in K["labelled_subgroups"]:
    h, l, u = s["oncologist"]
    lo, hi = log_symmetric_center_bounds(l,u)
    assert hi < h-.005
    eh, el, eu = s["ema"]
    elo, ehi = log_symmetric_center_bounds(el,eu)
    assert max(elo,eh-.005) < min(ehi,eh+.005)
    print(f"{s['label']}: conditional log-Wald center range, published report "
          f"[{lo:.6f}, {hi:.6f}] vs EMA [{elo:.6f}, {ehi:.6f}] "
          f"(printed HR {h:.2f} vs {eh:.2f}).")

B = K["baseline_classes"]
assert sum(B["randomization_frontline_categories_counts"]) == sum(ITT)
x = B["randomization_frontline_categories_counts"][0]
print(f"Distinct baseline labels: strategy stratum {x}/304={percent(x,304):.6f}%; "
      f"refractory by first response {B['response_first_refractory_count']}/304="
      f"{percent(B['response_first_refractory_count'],304):.6f}%; "
      f"refractory by last response {B['response_last_refractory_count']}/304="
      f"{percent(B['response_last_refractory_count'],304):.6f}%.")
P = K["safety_pneumonitis"]
for j,m in enumerate(SAF):
    a,r=P["any"][j],P["drug_related"][j]
    assert 0 <= r < a <= m
    assert candidates(m,P["printed_oncologist_pct"][j]) == [a]
    print(f"Pneumonitis {j+1}: all {a}/{m}={percent(a,m):.6f}%; drug-related "
          f"{r}/{m}={percent(r,m):.6f}%.")
print("PASS")
