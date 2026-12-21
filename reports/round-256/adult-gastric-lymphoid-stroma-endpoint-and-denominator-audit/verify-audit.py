"""Recompute R256 from printed aggregate counts only."""
from math import erfc, sqrt
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
y, c = D["yan"], D["cheng"]

def pct(n, den):
    return Decimal(n)*100/Decimal(den)

def dp(x, n):
    return str(x.quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))

def candidate(rate, den):
    return [n for n in range(den+1) if dp(pct(n,den),1) == rate]

def chi_p(yes, denominators):
    a,c = yes
    b,d = (n-j for n,j in zip(denominators,yes))
    chi = (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return chi, erfc(sqrt(chi/2))

out = {}
for k in ["lymph_node_positive_maturity","pT3_pT4_density"]:
    r = y[k]
    chi,p = chi_p(r["counts"],r["denominators"])
    assert sum(r["denominators"]) == y["n"]
    assert format(chi,".3f") == r["printed_chi2"]
    assert format(p,".3f") == r["printed_p"]
    recalculated = [dp(pct(j,n),1) for j,n in zip(r["counts"],r["denominators"])]
    assert recalculated[0] == r["printed_percent"][0] and recalculated[1] != r["printed_percent"][1]
    none_at_right = candidate(r["printed_percent"][1],r["denominators"][1])
    assert none_at_right == []
    out[k] = {"printed": r["printed_percent"], "recalculated_pct":recalculated,
              "chi2":round(chi,12), "p":round(p,12), "right_print_integer_candidates":none_at_right}

l=c["largest_size_stratum_before_PSM"]
cand=[candidate(l["printed_rate"],n) for n in l["n_by_group"]]
assert cand == [[],[73]]
chi,p=chi_p([l["EGCLS_reported_LNM_n"],cand[1][0]],l["n_by_group"])
assert format(p,".3f")==l["printed_p"]
s=c["survival_5_year"]
x,z=(Decimal(v) for v in s["exact_matched_Non_EGCLS_abstract_and_result"])
eg=Decimal(s["EGCLS"][0])
assert s["EGCLS"][0] == s["EGCLS"][1] and s["abstract_p"]==s["results_p"]
assert s["exact_matched_Non_EGCLS_abstract_and_result"][1]==s["discussion_control_rate"]
print(json.dumps({
    "yan":out,
    "cheng_largest_stratum":{"rate_integer_numerators_by_group":cand,"tested_2x2_positive_counts":[0,73],
        "printed_attributions":[l["result_attribution"],l["discussion_attribution"]],
        "ordinary_Pearson_chi2":round(chi,12),"ordinary_p":round(p,12)},
    "cheng_matched_5y_OS":{"control_percent_difference":str(x-z),
        "between_group_difference_in_abstract_pp":str(eg-x),"between_group_difference_in_results_pp":str(eg-z),
        "published_p_in_both":s["abstract_p"]},
    "cheng_PSM_LNM_pct":[dp(pct(j,n),1) for j,n in zip(c["PSM_LNM_positive"],c["PSM_groups"])],
}, indent=2, ensure_ascii=False))
