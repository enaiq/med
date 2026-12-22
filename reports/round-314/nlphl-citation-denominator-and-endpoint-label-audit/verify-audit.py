#!/usr/bin/env python3
"""Recompute the two printed percentages in the published citation paragraph."""
from pathlib import Path
from fractions import Fraction
import json
x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
q, m = x["reference_6"], x["main"]
def nearest_tenth_pct(a,b):
    exact = Fraction(100*a,b)
    w = 10*exact + Fraction(1,2)
    return exact,Fraction(w.numerator//w.denominator,10)
r, rho = nearest_tenth_pct(q["n_NLPHL_as_quoted_only"],q["published_hl_total_in_author_abstract"])
p, pi = nearest_tenth_pct(m["n_NLPHL"],m["same_center_HL_total"])
assert rho != Fraction(q["rate_as_quoted_pct"]) and pi == Fraction(m["rate_printed_pct"])
assert m["age_group_years"][0] < 18
print(json.dumps({"main_doi":m["doi"],"cited_doi":q["doi"],
                  "reference_discussion":{"exact_pct":float(r),"nearest_tenth":float(rho),"printed_pct":q["rate_as_quoted_pct"]},
                  "same_paragraph_local_positive_control":{"exact_pct":float(p),"nearest_tenth":float(pi),"printed_pct":m["rate_printed_pct"]},
                  "same_publication_follow_up_labels":m["follow_up"],
                  "same_publication_five_year_endpoint_labels":m["five_year_endpoint"]},
                  ensure_ascii=False,indent=2,sort_keys=True))
