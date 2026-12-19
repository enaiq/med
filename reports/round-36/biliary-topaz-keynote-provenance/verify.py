#!/usr/bin/env python3
"""Recompute the published-aggregate BTC provenance audit."""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import hashlib
import io
import json
from math import comb
from pathlib import Path
from urllib.parse import unquote
from urllib.request import Request, urlopen

def pct(k,n,digits=1):
    return (Decimal(100)*Decimal(k)/Decimal(n)).quantize(Decimal(1).scaleb(-digits),
                                                        rounding=ROUND_HALF_UP)

def possible(n,target,digits=1):
    want=Decimal(str(target))
    return [k for k in range(n+1) if pct(k,n,digits)==want]

def survival_summary(arm,text,n,counts):
    obs=100*counts[0]/n[0]
    print(arm,"table percent",text,"eligible integers for treated n",possible(n[0],text),
          "same-category 3–4 grade counts/denoms",list(zip(counts,n)),
          "calc %",[str(pct(h,k)) for h,k in zip(counts,n)],
          "at least this many percentage points lower",round(obs-text,4))
    assert obs>text

def source(url, expected=None):
    req=Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urlopen(req,timeout=30) as h: data=h.read()
    got=hashlib.sha256(data).hexdigest()
    print("Snapshot fingerprint",url,got)
    if expected: assert got==expected, "Current payload differs from pinned snapshot"
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--catalogs",action="store_true")
    a=p.parse_args()
    d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    s=d["safety"]; t=s["topaz"]; k=s["keynote966"]
    survival_summary("TOPAZ-1",t["review_pct"],t["treated"],t["grade3or4_related"])
    survival_summary("KEYNOTE-966",k["review_pct"],k["treated"],k["grade3or4_related"])
    print("TOPAZ-1 cited 2024 follow-up: specific 3–4 grade treatment-related term",t["cited_update_single_term_label"],
          [str(pct(z,n)) for z,n in zip(t["cited_update_single_term"],t["treated"])])
    assert 100*t["cited_update_single_term"][0]/t["treated"][0] > t["review_pct"]
    assert possible(338,12.8)==[] and possible(529,15.1)==[80]
    assert [g+h for g,h in zip(k["grade3or4_related"],k["grade5_related"])]==k["grade3to5_related"]
    print("KEYNOTE-966 3–5 TRAE grade by arm:",[str(pct(e,n)) for e,n in zip(k["grade3to5_related"],k["treated"])])
    print("KEYNOTE-966 3–5 immune-mediated AE and infusion reaction by arm:",
          [str(pct(e,n)) for e,n in zip(k["immune_mediated_and_infusion_grade3to5"],k["treated"])])

    t=s["key158_msi"]; u=s["key028"]
    assert pct(t["any_grade_pruritus"],t["treated"])==Decimal(str(t["review_pct"]))
    print("KEYNOTE-158 MSI-H/dMMR basket grade 3–5 TRAE and any-grade pruritus percentages",
          str(pct(t["grade3to5_related"],t["treated"])),str(pct(t["any_grade_pruritus"],t["treated"])))
    print("KEYNOTE-028 confirmed ORR / interim (incl. unconfirmed) / 3–5 TRAE",
          *[str(pct(*u[y])) for y in ("final_confirmed_orr","initial_confirmed_plus_unconfirmed_orr","final_grade3to5_related")])
    assert pct(*u["final_confirmed_orr"],digits=0)!=Decimal(str(u["review_orr_pct"]))
    assert pct(*u["initial_confirmed_plus_unconfirmed_orr"],digits=0)==Decimal(str(u["review_orr_pct"]))
    assert pct(*u["final_grade3to5_related"],digits=0)==Decimal(str(u["review_trae_pct"]))
    print("CA209-538 3–4 immune-mediated / ORR",
          *[str(pct(*s["ca209538"][v])) for v in ("grade3or4_immune","ORR")])

    f=d["cn_fan"]
    assert f["stated_control_os_mo"]==f["actual_control_os_mo"] and f["key966_stated_comparator"]!=f["actual_control"]
    assert f["key158_pdl1_positive"]+f["key158_pdl1_negative"]<f["key158_btc_total"]
    print("KEYNOTE-158 BTC all / PD-L1 positive / PD-L1 negative ORR:",
          *[str(pct(f[a+"_response"],f[b])) for a,b in [("key158_btc_total","key158_btc_total"),("key158_pdl1_positive","key158_pdl1_positive"),("key158_pdl1_negative","key158_pdl1_negative")]])

    x=d["key966_gating"]
    os,orr,pfs=(x[j] for j in ("OS","ORR","PFS"))
    assert os["p"]<os["bound"] and orr["p"]>orr["base_bound_after_OS"]
    bound=pfs["bound_if_ORR_also_positive"] if orr["p"]<orr["base_bound_after_OS"] else pfs["base_bound_after_OS"]
    assert bound < pfs["p"] < pfs["bound_if_ORR_also_positive"]
    assert x["IA1_date"] < x["FA_date"]
    print("One-sided gates: OS",os["p"],os["bound"],"ORR",orr["p"],orr["base_bound_after_OS"],
          "PFS",pfs["p"],bound,"ratio",pfs["p"]/bound)
    g=d["chinese_analysis"]["topaz"]
    dup=[u+v-w for u,v,w in zip(g["main_randomized"],g["china_randomized"],g["pooled_unique"])]
    assert sum(dup)==g["china_already_in_main"]==5
    assert g["main_total"]+g["china_total"]-sum(dup)==g["registry_protocol_enrollment"]==810
    print("Global/China/unique pooled TOPAZ:",g["main_randomized"],g["china_randomized"],g["pooled_unique"],"overlap per arm",dup)
    z=d["chinese_analysis"]["keynote"]
    print("KEYNOTE China counts yielding its published ORRs",
          [possible(n,q) for n,q in zip(z["china_combined_randomized"],z["ORR_pct"])])
    assert [possible(n,q) for n,q in zip(z["china_combined_randomized"],z["ORR_pct"])]==[[27],[24]]
    for k in ("topaz","keynote"):
        study=d["chinese_analysis"][k]
        for label in ("OS","PFS"):
            rr=study["china_"+label] if k=="topaz" else study[label]
            assert rr[-2]<1<rr[-1]

    h=d["zsa"]; e,n,m=h["ORR_events"],h["n_efficacy"],h["n_enrolled_treated"]
    for k,field in ((e,"ORR"),(h["DCR_events"],"DCR")):
        published=h["reported_primary_"+field+"_pct"]
        assert pct(k,n)==Decimal(str(published)) and possible(m,published)==[]
        print("ZSAB-TOP",field,"published",str(pct(k,n)),"fixed numerators over all treated",str(pct(k,m)))
    pp=h["benchmark_probability"]
    pval=lambda nn:sum(comb(nn,j)*pp**j*(1-pp)**(nn-j) for j in range(e,nn+1))
    assert round(pval(n),4)==.0003
    print("ZSAB-TOP historical benchmark binomial one-sided (41; 45 assumption):",pval(n),pval(m))

    if a.sources:
        src=d["sources"]
        source(src["cn_pfs"]["publisher_pdf"],src["cn_pfs"]["pdf_sha256"])
        source(src["key_sap"]["url"],src["key_sap"]["sha256"])
        for v in ("top_reg","key_reg","key_cn_reg"):
            source(src[v]["url"],src[v]["sha256"])
    if a.catalogs:
        p=d["novelty"]
        for name,z in p["catalogs"].items():
            b=source(z["url"],z["sha256"])
            rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
            hits=sorted({doi for row in rows for doi in p["searched_dois"]
                         if doi.lower() in unquote(row[z["field"]] or "").lower()})
            print(name,len(rows),"matching DOIs",hits)

if __name__=="__main__":
    main()
