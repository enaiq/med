#!/usr/bin/env python3
"""Cross-check published aggregate fields against local source snapshots."""
import argparse
import hashlib
import json
import re
import unicodedata
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument("--cache-dir",type=Path)
p.add_argument("--cui-pdf",type=Path)
a=p.parse_args()
if not a.cache_dir and not a.cui_pdf: p.error("supply --cache-dir and/or --cui-pdf")
here=Path(__file__).resolve().parent
s=json.loads((here/"sources.json").read_text())
x=json.loads((here/"inputs.json").read_text())
n=x["nursing_2026"]; c=x["cui_2023"]; h=x["husebo_lineage_context"]
meta=s["primary"]["cui2023"]
out={}
digest=lambda z:hashlib.sha256(z).hexdigest()
if a.cui_pdf:
    b=a.cui_pdf.read_bytes()
    assert b.startswith(b"%PDF") and len(b)==meta["pdf_bytes"] and digest(b)==meta["pdf_sha256"]
    out["original_cui_pdf_bytes"]={"size":len(b),"sha256":digest(b)}
if a.cache_dir:
    txt={}
    for f,expected in s["cache_sha256"].items():
        b=(a.cache_dir/f).read_bytes()
        assert digest(b)==expected,f
        txt[f]=b.decode()
    out["verified_source_cache_sha256"]=s["cache_sha256"]
    md=json.loads(txt["cui2023-pdf-metadata.json"])
    assert md=={"url":meta["pdf"],"sha256":meta["pdf_sha256"],"bytes":meta["pdf_bytes"],"pages":meta["pdf_pages"]}
    d=unicodedata.normalize("NFKC",txt["cui2023-print-extract.txt"])
    assert all(y in d for y in ("单因素","r ≥ 0.7","r=0.310","r=0.257","311","272"))
    for key,lab in zip(c["table2"],("第一部分","第二部分","总体")):
        row=c["table2"][key]
        number_pairs="\\s+".join(f"{m}±{sd}" for m,sd in zip(row["means"],row["sds"]))
        assert re.search(lab+"\\s+"+number_pairs+"\\s+"+row["F_printed"],d),key
        assert row["baseline_table3_mean"]+"±"+row["baseline_table3_SD"] in d
    z=unicodedata.normalize("NFKC",txt["nursing2026-web-capture.txt"])
    assert "134例老年认知障碍病人中" in z
    assert "PAINAD、PIMD和MOBID-2评估的疼痛检出率分别为82.8%、76.9%、59.0%" in z
    assert all(a+b in z for a,b in [
        ("PAINAD和PIMD的结果一致性Kappa值为","0.769"),
        ("PAINAD和MOBID-2的结果一致性Kappa值为","0.571"),
        ("PIMD和MOBID-2的结果一致性Kappa值为","0.459")])
    assert "灵敏度分别为91.9%和71.2%" in z and "特异度分别为95.7%和100.0%" in z
    assert "崔宇,史战明,陈登国" in z and "本研究使用的中文版MOBID-2由课题组翻译" in z
    assert "Husebo B S,Strand L I" in z
    out["publication_fields_checked"]={"nursing_activity_kappa_pairs":3,"nursing_activity_marginals":3,"nursing_ROC_rates":4,"cui_printed_oneway_rows":3,"cui_pearson_threshold_and_two_results":True}
    hraw=txt["husebo-articles-extract.txt"]
    assert "NCT01021696" in hraw and "17%" in hraw and "60 clusters" in hraw and "170 patients" in hraw
    reg=json.loads(txt["nct-public-aggregate.json"])
    assert reg["id"]==h["NCT"] and reg["enrollment"]["count"]==h["randomized"] and reg["allocation"]=="RANDOMIZED"
    assert reg["outcomes"]["primaryOutcomes"][0][0]=="Cohen-Mansfield Agitation Inventory - long form (CMAI)"
    assert reg["sha256_source_bytes"]==s["primary"]["BMJ_parent_trial"]["registry_api_sha256"]
    out["registry_primary_and_aggregate_count"]={"NCT":reg["id"],"primary":reg["outcomes"]["primaryOutcomes"],"n":reg["enrollment"]["count"]}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
