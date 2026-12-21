#!/usr/bin/env python3
"""Reproduce R206 from published aggregate fractions and Cox fields."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, log, sqrt
from statistics import NormalDist

n = 697
n_discussion = 129
published_intro_pct = Decimal("21.4")

def pct(a,b):
    return Decimal(100)*Decimal(a)/Decimal(b)

def at_printed_digit(p):
    return p.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

counts=[x for x in range(n+1) if at_printed_digit(pct(x,n)) == published_intro_pct]
assert counts==[149]
assert at_printed_digit(pct(n_discussion,n))==Decimal("18.5")
possible_denominators=[x for x in range(n_discussion,n+1) if at_printed_digit(pct(n_discussion,x)) == published_intro_pct]
assert possible_denominators==[602,603,604]

z975=NormalDist().inv_cdf(0.975)
raw = [
    ("OS","age_60_or_older",26.324,5.090,136.144,"<0.001"),
    ("OS","advanced_stage",4.219,1.314,13.551,"0.016"),
    ("DSS","age_60_or_older",23.015,3.857,137.324,"0.001"),
    ("DSS","advanced_stage",4.056,1.137,14.469,"0.031"),
]
out=[]
for endpoint,term,estimate,lo,hi,p_print in raw:
    b=log(estimate)
    se=(log(hi)-log(lo))/(2*z975)
    p=erfc(abs(b/se)/sqrt(2))
    matched=(p<float(p_print[1:])) if p_print.startswith("<") else (
        Decimal(str(p)).quantize(Decimal("0.001"),rounding=ROUND_HALF_UP) == Decimal(p_print)
    )
    assert matched
    out.append({
      "endpoint":endpoint,"term":term,"printed_ratio_under_or_label":estimate,
      "printed_ci_95":[lo,hi],"p_print":p_print,"wald_standard_error_from_log_interval":se,
      "two_sided_log_wald_p":p,"matches_printed_p_precision":matched,
    })

assert 8+169==177
assert at_printed_digit(pct(113,177))==Decimal("63.8")
dp={
  "published_reference_total":n,"published_reference_cervix_percent":float(published_intro_pct),
  "introduction_nearest_print_compatible_cervix_counts":counts,
  "discussion_cervix_count":n_discussion,"discussion_count_over_same_total_percent":float(pct(n_discussion,n)),
  "count_difference_at_fixed_total":counts[0]-n_discussion,
  "hypothetical_denominators_for_129_to_round_to_21_4_percent":possible_denominators,
  "gao_adult_cohort": {"range_years":[20,85],"total":177,"local":8,"literature_review":169,"dlbcl":113},
  "gao_cox_four_rows":out,
}
print(json.dumps(dp,sort_keys=True,indent=2))
