#!/usr/bin/env python3
"""Offline arithmetic on published gastric tumor aggregate counts."""

import json
from fractions import Fraction as F
from math import erfc, sqrt
from pathlib import Path


def interval(x, precision):
    e = F(1,2*10**precision)
    return (F(x)-e)/100,(F(x)+e)/100


def candidates(n,r):
    return [k for k in range(n+1) if r[0] <= F(k,n) < r[1]]


def do_weng(c):
    n = c["declared_patient_count"]["GST"]
    m = c["declared_patient_count"]["GLM"]
    s = c["precision_percent_places"]
    rows = []
    for r in c["rows"]:
        se,sp = r["Se"],r["Sp"]
        phse,phsp=[interval(x["percent"],s) for x in (se,sp)]
        assert se["denominator"] == m and se["count"] in candidates(m,phse)
        assert sp["count"] in candidates(sp["denominator"],phsp)
        rows.append({
            "parameter":r["id"],"published_specificity_count_and_denominator":[sp["count"],sp["denominator"]],
            "published_specificity_recomputed_percent":float(F(100*sp["count"],sp["denominator"])),
            "candidate_true_negatives_given_patient_denominator_65":candidates(n,phsp),
            "sensitivity_recomputed_percent":float(F(100*se["count"],m))
        })
    assert [r["published_specificity_count_and_denominator"][1] for r in rows] == [66,65,66,66]
    assert [r["candidate_true_negatives_given_patient_denominator_65"] for r in rows] == [[],[30],[],[]]
    return {"declared_patients_positive_GLM_and_reference_GST":[m,n],"rows":rows}


def do_wang(c):
    a,b=[c["declared_patient_count"][k] for k in ("GST","GLM")]
    se,sp=[interval(c["printed"][k],c["precision_percent_places"]) for k in ("Se","Sp")]
    ns = [(k,n) for n in range(1,a+1) for k in candidates(n,se)]
    refs = [(k,n) for n in range(1,b+1) for k in candidates(n,sp)]
    assert (a,b)==(37,13) and ns==[(29,34)] and refs==[(12,13)]
    ori = {
      "GST_positive":{"counts":[a,b],"TP_candidates":candidates(a,se),"TN_candidates":candidates(b,sp)},
      "GLM_positive":{"counts":[b,a],"TP_candidates":candidates(b,se),"TN_candidates":candidates(a,sp)}
    }
    assert ori["GST_positive"]["TP_candidates"]==[] and ori["GST_positive"]["TN_candidates"]==[12]
    assert ori["GLM_positive"]["TP_candidates"]==[] and ori["GLM_positive"]["TN_candidates"]==[]
    stats = []
    for name,x in zip(c["chi2_examples"]["topic_labels"],c["chi2_examples"]["values"]):
        stats.append({"printed_feature":name,"printed_chi2":x,"ordinary_df1_P":erfc(sqrt(x/2))})
    assert stats[0]["ordinary_df1_P"]<.05 and all(r["ordinary_df1_P"]>.19 for r in stats[1:])
    return {"orientation":ori,"GST_true_positive_candidates_over_possible_denominators_to_37":ns,
            "GLM_true_negative_candidates_over_possible_denominators_to_13":refs,
            "adjacent_sensitivity_rates_for_denominator_37":[float(F(100*k,a)) for k in (31,32)],
            "conditioned_chi2_examples":stats}


def main():
    f=Path(__file__).resolve().parent/"aggregate-inputs.json"
    q=json.loads(f.read_text(encoding="utf-8"))
    out={"weng_2017":do_weng(q["weng_2017"]),"wang_2026":do_wang(q["wang_2026"])}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
