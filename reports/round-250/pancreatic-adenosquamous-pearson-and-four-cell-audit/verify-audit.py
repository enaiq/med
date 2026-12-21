#!/usr/bin/env python3
"""Offline four-cell cross-check of published group aggregates."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

z=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
D=Decimal

def show(d,p):
    return format(d.quantize(D(10)**-p,rounding=ROUND_HALF_UP),"f")

def pct(k,n):
    return D(k)*100/D(n)

def pearson(a,b,c,d):
    N=a+b+c+d
    return D(N)*(a*d-b*c)**2/D((a+b)*(c+d)*(a+c)*(b+d))

a=z["publisher_2021"]
P,N=a["p_asc"],a["naive_control_p_dac"]
assert sum(a["positive_cases"].values())==P
rows=[]
for v in a["metrics"]:
    tp,fp=v["present_in_pasc"],v["present_in_pdac"]
    fn,tn=P-tp,N-fp
    chi=pearson(tp,fn,fp,tn)
    se,sp,ppv=pct(tp,P),pct(tn,N),pct(tp,tp+fp)
    computed={"chi_square":show(chi,3),"sensitivity":show(se,1),"specificity":show(sp,1),"ppv":show(ppv,1)}
    printed={k:v["printed_"+k] for k in ["sensitivity","specificity","ppv"]}
    printed["chi_square"]=v["printed_pearson_nonspecific_chi_square"]
    rows.append({"label":v["label"],"four_cells":{"TP":tp,"FN":fn,"FP":fp,"TN":tn},
         "exact_to_eight_decimals":{"pearson":show(chi,8),"sensitivity_percent":show(se,8),
              "specificity_percent":show(sp,8),"ppv_percent":show(ppv,8)},
         "printed":printed,"rounded":computed,
         "matches":{k:computed[k]==printed[k] for k in computed},
         "sensitivity_numerator_candidates_at_171":[t for t in range(P+1) if show(pct(t,P),1)==printed["sensitivity"]],
         "when_fixed_TP_PPV_denominator_candidates":[m for m in range(tp,P+N+1) if show(pct(tp,m),1)==printed["ppv"]]})
assert [x["matches"]["chi_square"] for x in rows]==[False,True,True,True]
assert [x["matches"]["ppv"] for x in rows]==[False,True,True,True]
assert [x["matches"]["sensitivity"] for x in rows]==[True,True,False,False]
assert all(x["matches"]["specificity"] for x in rows)
assert rows[0]["when_fixed_TP_PPV_denominator_candidates"]==[]
assert all(not x["sensitivity_numerator_candidates_at_171"] for x in rows[2:])
out={"scope":"same set, unweighted integer four-cell condition",
     "published_pathology_denominators":[P,N],"four_comparisons":rows,
     "first_ppv_neighbors_at_fixed_tp_106":{"d118":show(pct(106,118),8),"d119":show(pct(106,119),8)},
     "third_percent_neighbors_at_fixed_n_171":{"n88":show(pct(88,171),1),"n89":show(pct(89,171),1)},
     "fourth_percent_neighbors_at_fixed_n_171":{"n120":show(pct(120,171),1),"n121":show(pct(121,171),1)},
     "adult_source_context_separate_roles":{
        "older_publication":z["adult_context_2014"],"later_publication":z["adult_context_2023"]}}
print(json.dumps(out,ensure_ascii=False,indent=2))
