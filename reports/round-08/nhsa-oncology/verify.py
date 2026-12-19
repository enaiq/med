#!/usr/bin/env python3
"""Recalculate the Round 08 aggregate checks. Optional arguments read local originals."""
import argparse
from collections import Counter
from hashlib import sha256
from html import unescape
import io
import json
from math import comb, fsum
from pathlib import Path
import re
import subprocess
import unicodedata
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent

def cdf(n, end, p):
    return fsum(comb(n, k) * p**k * (1-p)**(n-k) for k in range(end+1))

def invert_cdf(n, end, target):
    lo, hi = 0.0, 1.0
    for _ in range(65):
        mid = (lo + hi) / 2
        if cdf(n, end, mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def exact_interval(x, n, alpha=0.05):
    lower = 0.0 if x == 0 else invert_cdf(n, x-1, 1-alpha/2)
    upper = 1.0 if x == n else invert_cdf(n, x, alpha/2)
    return [100*lower, 100*upper]

def pct(n, d):
    return 100 * n / d

def norm(s):
    return re.sub(r"\s+", "", unicodedata.normalize("NFKC", s))

def hash_check(path, expected):
    content = path.read_bytes()
    assert sha256(content).hexdigest() == expected, path.name
    return content

def section_index(path, dataset):
    raw = path.read_text(encoding="utf-8-sig")
    section = raw.split("目录外西药和中成药",1)[1].split("目录内西药和中成药",1)[0]
    parts = re.findall(
        r'(YPSW\d+)-([^<：:\r\n]{1,160})[：:].*?href="([^"]+\.pdf)"',
        section, flags=re.S
    )
    links = {i:(unescape(name).strip(), unescape(url)) for i,name,url in parts
             if url.endswith(f"/{i}/{i}.pdf")}
    assert len(links) == dataset["scope"]["index_docket_count"], len(links)
    actual = {i for i,(name,_) in links.items() if "单抗" in name}
    assert actual == {d["docket"] for d in dataset["dockets"]}, sorted(actual)
    print("Official index HTML: eligible name strings verified", len(actual))

def original_pdf_dir(path, dataset):
    meta = "RCT随机对照实验的系统评价或荟萃分析"
    specs = {
        "119": {4:["试验类型1"+meta,"试验类型2"+meta,"14.1和10.5","22.1和14.2"]},
        "244": {4:["试验类型2"+meta,"ASCENT","试验类型3"+meta,"EVER-132-002",
                   "试验类型4"+meta,"TROPiCS-02"]},
        "532": {5:["CheckMate274","353例患者","22.0vs10.9"],
                6:["试验类型8单个样本量足够的RCT", "试验对照药品安慰剂",
                   "Checkmate649","1581例患者","14.3vs10.3","CheckMate816","随机、双盲"],
                7:["CheckMate77T","46.6vs16.9"]}
    }
    for k, checklist in specs.items():
        b = hash_check(path / f"YPSW202500{k}.pdf", dataset["sha256"]["nb"+k])
        pages = subprocess.run(
            ["pdftotext","-layout","-","-"], input=b, capture_output=True, check=True
        ).stdout.decode().split("\f")
        for page, anchors in checklist.items():
            content = norm(pages[page-1]).casefold()
            for term in anchors:
                assert norm(term).casefold() in content, (k,page,term)
        print("Original PDF hash and anchors verified:", k, sorted(checklist))

def original_article_dir(path, dataset):
    source = {
        "finotonlimab_hcc_xml":"PMC12329032.1.xml",
        "finotonlimab_hcc_fig1_jpeg":"41392_2025_2333_Fig1_HTML.jpg",
        "finotonlimab_hcc_tables":"41392_2025_2333_MOESM1_ESM.docx",
        "finotonlimab_hcc_protocol":"41392_2025_2333_MOESM2_ESM.pdf",
        "finotonlimab_hcc_sap":"41392_2025_2333_MOESM3_ESM.pdf",
    }
    original = {k:hash_check(path / name, dataset["sha256"][k]) for k,name in source.items()}
    xml = ET.fromstring(original["finotonlimab_hcc_xml"])
    assert '609patientswerescreened' in norm("".join(xml.itertext()))
    table = xml.find(".//table-wrap[@id='Tab2']")
    row = [norm("".join(y.itertext())) for y in table.findall(".//tr")
           if "Objective response rate" in "".join(y.itertext())][0]
    assert "32(26.7,39.2)" in row
    with ZipFile(io.BytesIO(original["finotonlimab_hcc_tables"])) as z:
        w = ET.fromstring(z.read("word/document.xml"))
    found = [norm("".join(tr.itertext())) for tr in w.iter() if tr.tag.endswith("}tr")]
    assert any("TEAEcauseddeath7(3.0)2(1.7)" in row for row in found)
    assert any("TRAEcauseddeath3(1.3)0" in row for row in found)
    print("Original article files verified; Figure 1 values were read visually.")

def calculations(d):
    s = d["scope"]
    docket = d["dockets"]
    assert len(docket) == s["common_name_antibody_substring_count"] == 37
    assert len({e["docket"] for e in docket}) == len(docket)
    assert all("单抗" in e["name"] for e in docket)
    included = [e for e in docket if e["eligible"]]
    assert len(included) == s["approved_anticancer_dossier_count"] == 16
    for a in included:
        assert sorted(r["type_no"] for r in a["types"]) == list(range(1,len(a["types"])+1))
    numbers = {(e["docket"],r["type_no"]):r["label"]
               for e in included for r in e["types"]}
    assert len(numbers) == s["numbered_efficacy_rows_dedup_by_docket_and_type_no"] == 62
    meta = {k for k,v in numbers.items() if "系统评价或荟萃分析" in v}
    assert len(meta) == 7 and meta == {(r["docket"],r["type_no"]) for r in d["label_rows"]}
    assert sum(numbers[k].startswith("RCT") for k in meta) == 5
    print("Cohort:", s["index_docket_count"], len(docket), len(included), len(numbers))
    print("Evidence label counts:", dict(sorted(Counter(numbers.values()).items())))

    h = d["hcc"]
    fig = h["figure_1"]; profile = h["main_study_profile"]
    scr2, scr3 = profile["screened_by_phase"]
    out2 = sum(fig["phase_2_excluded"].values())
    out3 = sum(fig["phase_3_excluded"].values())
    p2, p3 = scr2-out2, scr3-out3
    assert fig["screened"] == scr2 + scr3 == 607
    assert profile["screened"] - fig["screened"] == 2
    assert out2 + out3 == fig["shown_excluded"] == 209
    withheld = fig["phase_3_excluded"]["randomized_without_treatment"]
    assert fig["shown_excluded"]-withheld == profile["excluded_stated"] == 202
    assert p2 == fig["phase_2_enrolled_treated"] == 52
    assert p3 == sum(fig["phase_3_treated_mitt"]) == h["abstract_phase_3_randomized_as_printed"] == 346
    assert p3+withheld == 353
    assert p2+p3+withheld == h["registry_enrollment_actual"] == 405
    assert sum(h["pfs_mitt_events"]) == 254
    print(f"Flow: screened=607, pre-random exclusions=202, enrolled=405, "
          f"phase-III randomized={p3+withheld}, treated={p3}; {pct(withheld,p3+withheld):.4f}% "
          "of phase-III randomized outside treated mITT.")
    resp = h["recist_v11_bicr"]
    nums = resp["n"]
    assert [sum(r) for r in resp["best_response_matrix_CR_PR_SD_PD_NE"]] == nums
    xs = resp["responders"]
    orr = [pct(x,n) for x,n in zip(xs,nums)]
    ci = [exact_interval(x,n) for x,n in zip(xs,nums)]
    assert [round(v,1) for v in orr] == resp["orr_main_and_nhsa_pct"] == [32.8,4.3]
    assert [[round(x,1) for x in rr] for rr in ci] == resp["ci_table2_pct"]
    dcr = [pct(sum(r[:3]),n) for r,n in zip(resp["best_response_matrix_CR_PR_SD_PD_NE"],nums)]
    assert [round(v,1) for v in dcr] == resp["dcr_main_and_nhsa_pct"]
    print("ORR, exact Clopper-Pearson CI and DCR, per arm:")
    for x, interval, y in zip(orr,ci,dcr):
        print(f"{x:.6f}%; [{interval[0]:.6f}%, {interval[1]:.6f}%]; DCR {y:.6f}%")
    a = h["teae_fatal"]
    rates = [pct(x,n) for x,n in zip(a["counts"],a["n"])]
    assert [round(v,1) for v in rates] == a["supplement_table_5_pct"]
    print(f"Fatal TEAE: {rates[0]:.6f}% vs {rates[1]:.6f}%; difference {rates[0]-rates[1]:.6f} pp")

    cm = d["cm532"]
    assert sum(cm["cm274"]["randomized"]) == 709
    assert sum(cm["cm649"]["world_two_concurrent_arms_n"]) == 1581
    assert sum(cm["cm649"]["china_two_arms"]) == 208
    assert sum(cm["cm816"]["n"]) == 358
    assert [round(x) for x in cm["cm816"]["efsurv_median_in_final"]] == cm["cm816"]["efsurv_median_in_docket_rounded"]
    print("CheckMate denominator and documented rounding controls verified.")

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--index-html",type=Path)
    cli.add_argument("--pdf-dir",type=Path)
    cli.add_argument("--article-dir",type=Path)
    args = cli.parse_args()
    data = json.loads((ROOT/"evidence.json").read_text(encoding="utf-8"))
    calculations(data)
    if args.index_html:
        section_index(args.index_html,data)
    if args.pdf_dir:
        original_pdf_dir(args.pdf_dir,data)
    if args.article_dir:
        original_article_dir(args.article_dir,data)
