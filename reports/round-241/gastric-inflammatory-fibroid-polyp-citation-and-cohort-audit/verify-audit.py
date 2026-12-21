#!/usr/bin/env python3
"""Public publication-level numerical checks; no case-level inputs."""
import json
from datetime import date
from pathlib import Path

def rounded(num, denom, units):
    return (2*units*num + denom)//(2*denom)

def allowed(d, output, units):
    return [k for k in range(d+1) if rounded(k,d,units)==output]

def solve(x):
    l,g1,g2,c,s=(x[k] for k in ("liu_2013","guiyang_2014","guiyang_2015","chi_2025","stolte_1990"))
    n=l["counted_ifps"]
    assert n==sum(l["anatomic_counts"].values())==g2["cited_liu_total"]
    ctr=[l["anatomic_counts"][k] for k in ("stomach","large_intestine")]
    assert ctr==[31,31]
    rounded_original=[rounded(k,n,100) for k in ctr]
    assert rounded_original==g1["cited_liu_site_percent"]
    reverse_a=[allowed(n,k,100) for k in g2["cited_liu_site_percent"]]
    assert reverse_a==[[26],[26]]
    assert s["site_pcts_tenths"]==g2["cited_stolte_site_percent_tenths"]
    assert s["site_pcts_tenths"][0]==g1["stolte_antrum_percent_tenths"]
    rec,pub,rev,end=[date.fromisoformat(a) for a in (g2["received"],g1["publication_date"],g2["revised"],g2["publication_date"])]
    assert rec<pub<rev<end
    m1,m2=sum(g1["site_counts"]),sum(g2["site_counts"])
    assert m1==g1["n"] and m2==g2["n"]
    p,t=c["patient_n"],c["lesion_n"]
    opts=[allowed(t,k,1000) for k in c["near_site_pcts_tenths"]]
    by_person=[allowed(p,k,1000) for k in c["near_site_pcts_tenths"]]
    assert opts==[[90],[19],[13]] and by_person==[[],[],[]]
    assert sum(a[0] for a in opts)==t
    gastric=opts[0][0]
    gastric_antrum=[allowed(t,c["gastric_antrum_percent_tenths_all_lesions"],1000),
                    allowed(gastric,c["gastric_antrum_percent_tenths_gastric_lesions"],1000)]
    assert gastric_antrum==[[75],[75]]
    return {
        "actual_citation_liu":{"total_count":n,"published_stomach_and_colorectal_counts":ctr,
            "recomputed_percent":[100*k/n for k in ctr], "2014_printed_percents":g1["cited_liu_site_percent"],
            "2015_printed_percents":g2["cited_liu_site_percent"],"count_candidates_for_2015_percents_at_n_83":reverse_a},
        "stolte_bookkeeping":{"own_patients":s["own_gastric_patients"],
            "patients_more_than_chi_2025":s["own_gastric_patients"]-p,
            "literature_cases_separately_reported":s["separately_reviewed_literature_cases"],
            "original_screened_polyps":s["screened_polyps"]},
        "guiyang_chronology":{"2014_site_n":m1,"2015_site_n":m2,
            "event_order_iso":[a.isoformat() for a in (rec,pub,rev,end)]},
        "chi_lesion_vs_patient":{"shared_pct_lesion_numerators":opts,"shared_pct_patient_numerators":by_person,
            "gast_antrum_numerator_from_two_denominators":gastric_antrum,
            "gastric_patient_count_bounds_if_same_nested_units":[gastric-(t-p),min(p,gastric)]}
    }

if __name__=="__main__":
    a=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps(solve(a),ensure_ascii=False,indent=2))
