#!/usr/bin/env python3
"""Recompute published aggregate counts and diagnostic-rate arithmetic."""
import json
from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction

x=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
w=x["wang"]
y=x["yuan"]
n=w["centers"]["domestic_in_house"]["n"]
late=w["later_stage_printed"]
early=w["earlier_stage_printed"]
def pc(x, d="0.01"):
    return str((D(x.numerator)*100 / D(x.denominator)).quantize(D(d), rounding=ROUND_HALF_UP))
def candidates(s):
    return [k for k in range(n+1) if pc(Fraction(k,n),"0.1")==s]
a=candidates(early["percent"])
l=candidates(late["percent"])
assert a==[59] and l==[11]
N=y["pathology_groups"]["primary_mediastinal"]["n"]
C=y["pathology_groups"]["nonmediastinal_primary_dlbcl_nos"]["n"]
parts=[]
for row in y["printed_comparisons"]:
    tp=row["positive_in_pmbcl"]
    fp=row["positive_in_nonmediastinal_dlbcl_nos"]
    fn=N-tp
    tn=C-fp
    group={"standard_specificity":Fraction(tn,C), "standard_npv":Fraction(tn,tn+fn), "standard_ppv":Fraction(tp,tp+fp)}
    original={k:Fraction(*row["printed_"+k]) for k in ("specificity","npv","ppv")}
    match={"published_specificity_is_fn_share_of_errors":original["specificity"]==Fraction(fn,fn+fp),
           "published_npv_complements_standard_npv":original["npv"]+group["standard_npv"]==1,
           "published_ppv_matches_standard":original["ppv"]==group["standard_ppv"]}
    assert all(match.values())
    parts.append({"alias":row["alias"],"counts":{"tp":tp,"fn":fn,"fp":fp,"tn":tn},"ratios_percent":{
        **{k:pc(v) for k,v in group.items()},**{"printed_"+k:pc(v) for k,v in original.items()}},
        "identities_verified":match})
half=D("0.05")
e=D(early["percent"])
result={"wang_staging":{"overall_n":n,"n_compatible_with_earlier":a,"n_compatible_with_later":l,"compatible_count_sum":a[0]+l[0],
        "printed_percent_sum":str(e+D(late["percent"])),
        "earlier_count_allowed_interval":[str((e-half)*n/100),str((e+half)*n/100)],
        "fixed_later_conditional_complement_count":n-late["n"],
        "fixed_later_conditional_complement_percent":pc(Fraction(n-late["n"],n),"0.1")},
        "yuan_paper_only":parts}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
