#!/usr/bin/env python3
"""Verify public table transcription, exact triplet and binary Cox precision bounds.
Python 3 standard library. Download five original assets into private cache
(or pass --assets after downloading). Never emits original documents or patient data.
"""
import argparse
import hashlib
import itertools
import json
import math
import pathlib
import re
import shutil
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from io import BytesIO

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
ASSETS = {
    "PMC7815748__41392_2020_387_MOESM1_ESM.docx": (
        "PMC7815748.1/41392_2020_387_MOESM1_ESM.docx",
        "24c9e7582febc1cf9b29fbff4001bd74648b610ba346b7a24bf9ee82a4024ff0",
    ),
    "PMC7815748__PMC7815748.1.pdf": (
        "PMC7815748.1/PMC7815748.1.pdf",
        "b17446cc92037a76e079ecb9e2f185333cdb8e547138134b9cb6e8482ec7202b",
    ),
    "PMC7815748.xml": (
        "PMC7815748.1/PMC7815748.1.xml",
        "a2f45f3c37595d27f669167b988da15f69db4933db65dcef6574f0eb025eff86",
    ),
    "PMC2662835.xml": (
        "PMC2662835.1/PMC2662835.1.xml",
        "6707c395e99dec83f3df92ce59228e83015ad0fc6d7b1d823a13c42351d126fe",
    ),
    "PMC2662835.pdf": (
        "PMC2662835.1/PMC2662835.1.pdf",
        "7204dcc721c664cfdb3d0dbb6c0a23312130d3461a63ed6c7c8a8af8a2e85c55",
    ),
}
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
TRIPLET = re.compile(r"(\d+\.\d{3})\s*\(\s*(\d+\.\d{3})\s*[–-]\s*(\d+\.\d{3})\s*\)")
Z95 = 1.959963984540054

def load(path, source, digest):
    p = path / source
    relative, expected = digest
    if not p.is_file():
        path.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(BASE + relative, headers={"User-Agent": "ResearchIntegrityCheck/1.0"})
        with urllib.request.urlopen(request, timeout=60) as resp:
            content = resp.read()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"Asset version mismatch at official URL {BASE + relative}")
        p.write_bytes(content)
    content = p.read_bytes()
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError(f"Local source version mismatch: {p}")
    return content

def xml_text(element):
    return " ".join(" ".join(element.itertext()).split()) if element is not None else ""

def word_cell(cell):
    return " ".join(" ".join("".join(c.text or "" for c in p.iter(W + "t")) for p in cell.iter(W + "p")).split())

def word_tables(raw):
    with zipfile.ZipFile(BytesIO(raw)) as archive:
        doc = ET.fromstring(archive.read("word/document.xml"))
    tables = [[[word_cell(c) for c in row.findall(W + "tc")] for row in t.findall(W + "tr")] for t in doc.iter(W + "tbl")]
    captions = [word_cell(p) for p in doc.iter(W + "p") if word_cell(p).startswith("Table S")]
    assert len(tables) == 3
    assert len(captions) == 3
    assert captions[-1] == "Table S3. Multivariate analysis of overall survival in 109 osteosarcoma patients"
    assert any(word_cell(p) == "*Cox proportional hazards regression" for p in doc.iter(W + "p"))
    return tables, captions

def pearson(counts, yates=False):
    actual = [sum(r) for r in counts]
    margins = [sum(r[i] for r in counts) for i in range(2)]
    total = sum(actual)
    expected = [[a*b/total for b in margins] for a in actual]
    chi = sum((max(0., abs(v-e)-.5) if yates else abs(v-e))**2 / e
              for row, exp in zip(counts, expected) for v, e in zip(row, exp))
    return math.erfc(math.sqrt(chi/2))

def row_precision(rr, lower, upper, cases, event_counts=None, coding_range=1.0, max_events=52):
    r,l,u = map(float, (rr, lower, upper))
    beta, a, b = math.log(r), math.log(l), math.log(u)
    dd = b-a
    se = dd/(2*Z95)
    # Printed precision sensitivity: largest possible log-width within rounding bounds.
    max_printing_se = (math.log(u+.0005)-math.log(l-.0005))/(2*Z95)
    m = sum(event_counts) if event_counts else max_events
    info_weak = m * coding_range * coding_range / 4
    info_score = event_counts[0]*event_counts[1]/m if event_counts else info_weak
    se_bound = 1/math.sqrt(info_score)
    return {
        "effect_ci": [rr, lower, upper],
        "log_estimate": beta, "log_ci_width": dd,
        "95pct_Wald_implied_se": se,
        "largest_Wald_implied_se_after_3dp_rounding": max_printing_se,
        "log_midpoint_residual": .5*(a+b)-beta,
        "event_counts_high_low": event_counts, "maximum_events_used_for_bound": m,
        "standard_partial_likelihood_max_information": info_score,
        "standard_model_based_se_lower_bound": se_bound,
        "minimum_full_log_Wald95_width_for_coding": 2*Z95*se_bound,
        "minimum_number_of_events_for_printed_ci_with_coding": math.ceil(4/(coding_range*max_printing_se)**2),
        "weak_bound_if_all_109_cases_died_with_coding": 2/(coding_range*math.sqrt(cases)),
        "minimum_coding_range_required_if_52_events": 2/(max_printing_se*math.sqrt(52)),
        "optimistic_two_sided_Wald_p_lower_bound_at_fixed_effect": math.erfc(abs(beta)/(math.sqrt(2)*se_bound)),
    }

def run(path):
    a = {k:load(path,k,v) for k,v in ASSETS.items()}
    (s1,s2,s3), captions = word_tables(a["PMC7815748__41392_2020_387_MOESM1_ESM.docx"])
    dead = next(row for row in s1 if row[0] == "Yes (52)")
    alive = next(row for row in s1 if row[0] == "No (57)")
    ahadead, idhdead = [int(dead[i]) for i in (1,2)], [int(dead[i]) for i in (4,5)]
    ahaalive, idhalive = [int(alive[i]) for i in (1,2)], [int(alive[i]) for i in (4,5)]
    assert sum(ahadead) == sum(idhdead) == 52
    cases = sum(ahadead + ahaalive)
    assert cases == sum(idhdead + idhalive) == 109
    zheng = ET.fromstring(a["PMC7815748.xml"])
    cook = ET.fromstring(a["PMC2662835.xml"])
    t2 = cook.find('.//table-wrap[@id="T2"]')
    assert t2 is not None and xml_text(t2.find("label")) == "Table 2"
    labels = {"aha": "AHA1", "idh": "IDH1", "stage": "Enneking stage"}
    selected = {}
    for key, label in labels.items():
        row = next(row for row in s3 if row[1] == label)
        assert row[4] == "0.000"
        selected[key] = [row[2], *row[3].split("-")]
    locs = []
    # Extract adjusted OR and the endpoints as strings; all nine digits must match
    # at original printed precision. Separately enumerate negative rows and tables.
    for table in cook.findall(".//table-wrap"):
        for row in table.findall(".//tr"):
            cells = [xml_text(c) for c in row]
            if not cells:
                continue
            for column, cell in enumerate(cells):
                for pat in TRIPLET.finditer(cell):
                    locs.append({"table":xml_text(table.find("label")),"column_index_zero_based":column,
                                 "row":cells[0], "values":list(pat.groups())})
    pairs = list(itertools.product(selected.items(), locs))
    matches = [{"Zheng_S3_variable":labels[k], **y} for (k, sig),y in pairs if sig == y["values"]]
    assert matches == [{"Zheng_S3_variable":"AHA1","table":"Table 2","column_index_zero_based":5,
                        "row":"Urban, least deprived","values":["1.533","1.303","1.805"]}]
    rws = [[xml_text(c) for c in row] for row in t2.findall(".//tr") if len(row)]
    orig = next(row for row in rws if row[0]=="Urban, least deprived")
    ref = next(row for row in rws if row[0]=="Urban, most deprived")
    cohort = next(row for row in rws if row[0]=="Total")
    assert orig[1:6] == ["1192","","56","","1.533 (1.303–1.805)***"]
    assert ref[5]=="Reference category" and ref[1]=="1294" and cohort[1]=="3983"
    # Independent checks against pdf: no OCR (native text), if Poppler is installed.
    pdf_checks = {}
    if shutil.which("pdftotext"):
        for pdf,sig in [("PMC2662835.pdf","Urban, least deprived"),("PMC7815748__PMC7815748.1.pdf","a total of 109 cases")]:
            whole = subprocess.run(["pdftotext","-layout",str(path/pdf),"-"],capture_output=True,check=True,text=True).stdout
            indexes = [i for i,p in enumerate(whole.split("\f"),1) if sig.casefold() in p.casefold() and
                       (pdf != "PMC2662835.pdf" or "1.533 (1.303–1.805)" in p)]
            assert indexes, (pdf,sig)
            pdf_checks[pdf] = indexes
    refs=zheng.findall(".//ref")
    cook_doi="10.1186/1471-2458-9-78"
    assert not any(cook_doi in xml_text(r) or "Influence of socio-demographic factors on distances travelled" in xml_text(r) for r in refs)
    quality = {"AHA1_death_pearson":pearson([ahadead,ahaalive]), "IDH1_death_pearson":pearson([idhdead,idhalive])}
    s2a = [int(s2[3][i]) for i in (1,2)]
    s2b = [int(s2[4][i]) for i in (1,2)]
    quality.update(S2_chisq_Yates=pearson([s2a,s2b],yates=True), S2_chisq_plain=pearson([s2a,s2b]))
    assert round(quality["AHA1_death_pearson"],3) == .021
    assert round(quality["IDH1_death_pearson"],3) == .014
    assert round(quality["S2_chisq_Yates"],3) == .009
    return {
        "download_provenance":{k:{"url":BASE+v[0],"sha256":v[1]} for k,v in ASSETS.items()},
        "target_zheng_supp_table_labels":["S1","S2","S3"],
        "target_zheng": {"n":cases,"deaths":52,"independent_reference_entries":len(refs),"S3_same_table_printed_p":"0.000",
                          "S3_AHA1":row_precision(*selected["aha"],cases,ahadead),
                          "S3_IDH1":row_precision(*selected["idh"],cases,idhdead),
                          "S3_Enneking_I_II_III_as_1_2_3":row_precision(*selected["stage"],cases,coding_range=2.)},
        "cook_study_table2_context": {"total":int(cohort[1]),"urban_least_deprived_n":int(orig[1]),
                                      "urban_most_deprived_n":int(ref[1]),"row_values_with_significance_markers":orig[5]},
        "precision_candidate_cook_adjusted_odds_ratio_triplet_number": len(locs),
        "comparison_count_against_Cook_tables":len(pairs),"exact_triplet_matches":matches,
        "pdf_native_page_checks":pdf_checks,"positive_controls":quality,
    }

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--assets", type=pathlib.Path, default=pathlib.Path(".audit-source"))
    args = parser.parse_args()
    print(json.dumps(run(args.assets), ensure_ascii=False, indent=2))
