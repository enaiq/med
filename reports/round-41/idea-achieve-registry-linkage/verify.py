#!/usr/bin/env python3
"""Verify the ACHIEVE registry linkage and aggregate trial calculations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from html import unescape
import io
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

NORM = NormalDist()


def get(url):
    req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(2):
        try:
            with urlopen(req, timeout=18) as response:
                return response.read()
        except (OSError, TimeoutError):
            if attempt:
                raise
    raise RuntimeError(url)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical_doi(s):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (s or "").lower().strip())


def verify_links(e):
    ids = e["identities"]
    ach = ids["achieve"]
    nct = ids["nct03068455"]
    banks = ids["pubmed_35512259_banks"]
    assert banks["UMIN-CTR"] == [ach["journal_registry"][0]]
    assert banks["ClinicalTrials.gov"] == ["NCT03068455"]
    refs = nct["derived_and_reverse_ids"]
    assert len(refs) == 3 and refs[ach["pmid_final"]] == "ACHIEVE final analysis"
    assert nct["enrollment"] == 1844 and nct["condition"] == "Melanoma"
    assert ach["condition"].startswith("stage III colon cancer")
    print(f"Trial linkage at snapshot: ACHIEVE {ach['pmid_final']} is 1 of {len(refs)} "
          f"NCT03068455 PubMed accessions; ClinicalTrials cites the same PMID as DERIVED.")


def log_wald(before, after, total_before, total_after):
    a, c, b, d = before, after, total_before - before, total_after - after
    effect = a*d/(b*c)
    se = math.sqrt(sum(1/x for x in (a,b,c,d)))
    halfwidth = NORM.inv_cdf(.975)*se
    return (effect, math.exp(math.log(effect)-halfwidth), math.exp(math.log(effect)+halfwidth),
            2*NORM.cdf(-abs(math.log(effect)/se)))


def verify_numbers(e):
    ach = e["achieve"]
    assert [n - m for n,m in zip(ach["randomized"], ach["untreated"])] == ach["mitt"]
    assert sum(ach["randomized"]) == 1313 and sum(ach["mitt"]) == 1291
    print(f"ACHIEVE 3m/6m mITT: {ach['mitt']}; excluded {ach['untreated']}.")
    for endpoint in ["final_dfs","final_os"]:
        hr, lo, hi = ach[endpoint]["hr_ci"]
        assert lo < hr < 1 < hi
        assert ach[endpoint]["p_logrank"] > .05
    assert ach["final_pub_rules"]["single_trial_ni_margin"] is None

    for key,spec in ach["safety"].items():
        o,l,h,p = log_wald(*spec["positive"],*spec["evaluated"])
        assert [round(x,3) for x in (o,l,h)] == spec["or_ci"]
        if "p_max" in spec:
            assert p < spec["p_max"]
        else:
            digits = 4 if spec["p"] < .01 else 2
            assert round(p,digits) == spec["p"]
        print(f"ACHIEVE {key}: OR={o:.8f}, CI [{l:.8f},{h:.8f}], P={p:.8g} (log Wald).")
    n = sum(ach["safety"]["any_grade_gt5y_by_duration"]["evaluated"])
    assert n == 574
    print(f"ACHIEVE long-term evaluation fraction: {n}/{sum(ach['mitt'])} = "
          f"{100*n/sum(ach['mitt']):.4f}% of mITT (denominators, not imputation).")

    idea = e["idea"]
    first, final = idea["first_2018"], idea["final_2020"]
    assert first["mitt"] + 1 == final["mitt"]
    assert first["dfs_events"] + 518 == final["dfs_events"]
    assert first["overall_dfs_hr_ci"][2] > idea["design_2013"]["amended_ni_hr_dfs"]
    capox = next(r for r in final["table2"] if r["part"] == "CAPOX")
    for endpoint in ["dfs","os"]:
        assert capox[endpoint+"_ci"][2] < final["ni_hr"][endpoint]
        crossed = [r["part"] for r in final["table2"] if r[endpoint+"_p_ni"] < final["alpha_ni_adjusted"]]
        assert crossed == []
        print(f"IDEA final {endpoint.upper()}: 0/5 adjusted NI P values below .025; "
              f"CAPOX nominal CI upper {capox[endpoint+'_ci'][2]:.2f}, "
              f"adjusted P={capox[endpoint+'_p_ni']:.3f}.")
    assert [r["part"] for r in final["table2"] if r["dfs_p_superior"]<.05] == [
        "overall","FOLFOX","high risk"]


def verify_live(e):
    assets = e["assets"]

    def download_asset(a):
        raw = get(a["url"])
        current = sha(raw)
        if current != a["sha256"]:
            if a["verify_mode"] == "exact_bytes":
                raise ValueError(f"Original file checksum changed: {a['id']} ({current})")
            print(f"Source version differs from recorded snapshot: {a['id']} ({current}); checking fields.")
        return a["id"], raw

    with ThreadPoolExecutor(max_workers=6) as pool:
        raw = dict(pool.map(download_asset, assets))
    ids = e["identities"]
    ach, nct = ids["achieve"], ids["nct03068455"]
    refs = set(nct["derived_and_reverse_ids"])
    pubmed = ET.fromstring(raw["pubxml"])
    item = pubmed.find(".//MedlineCitation")
    assert item.findtext("PMID") == ach["pmid_final"]
    assert item.findtext("./Article/ELocationID[@EIdType='doi']") == ach["doi_final"]
    banks = {node.findtext("DataBankName"): [x.text for x in node.findall("./AccessionNumberList/AccessionNumber")]
             for node in item.findall("./Article/DataBankList/DataBank")}
    assert banks == ids["pubmed_35512259_banks"]
    ct = json.loads(raw["nct"])["protocolSection"]
    assert ct["identificationModule"]["acronym"] == nct["trial"]
    assert ct["conditionsModule"]["conditions"] == [nct["condition"]]
    assert ct["designModule"]["enrollmentInfo"]["count"] == nct["enrollment"]
    assert ct["outcomesModule"]["primaryOutcomes"][0]["measure"] == nct["primary_endpoint"]
    derived = {r["pmid"] for r in ct["referencesModule"]["references"] if r["type"] == "DERIVED"}
    assert refs <= derived
    search = json.loads(raw["search_si"])["esearchresult"]
    assert refs <= set(search["idlist"])
    print(f"NLM bank XML, trial registry and reverse index corroborated; search returns {search['count']} PMIDs.")

    for k, tokens in {
        "umin":["UMIN000008543","JFMC47-1202-C3","relapse or death"],
        "jrct":["jRCTs031180129","UMIN000008543","JFMC47-1202-C3"],
        "caca":["Grothey","IDEA","CapeOx","40049"],
        "journal_cn":["10.13267/j.cnki.syzlzz.2019.06.001","低危人群","1.01","0.90","1.12"],
        "bj":["3个月辅助治疗优于6个月治疗","10.1200/JCO.21.02628"],
        "csco":["cac212639-bib-0095","cac212639-bib-0096","10.1056/NEJMoa1713709"]
    }.items():
        markup = raw[k].decode("utf8",errors="replace")
        text = unescape(re.sub(r"<[^>]+>", "", markup))
        text = re.sub(r"\s+(?=%)", "", text)
        for token in tokens:
            assert token in text or token in markup, (k,token)

    def verify_catalog(spec):
        b = get(spec["url"])
        assert sha(b) == spec["sha256"]
        rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        assert len(rows) == spec["n"]
        found = {canonical_doi(r[spec["field"]]) for r in rows}
        assert sorted(found.intersection(e["novelty_dois"])) == spec["hits"]

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(verify_catalog, e["novelty_catalogs"].values()))
    print(f"Live: {len(raw)} originals verified; 3 public novelty catalogues verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--live",action="store_true",help="recheck public records and original files")
    args = parser.parse_args()
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    verify_links(evidence)
    verify_numbers(evidence)
    if args.live:
        verify_live(evidence)


if __name__ == "__main__":
    main()
