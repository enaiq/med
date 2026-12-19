#!/usr/bin/env python3
"""Recheck publication wording and aggregate official GEO diagnosis counts.
Python 3.10+; pdftotext and PyMuPDF for one public supplement page.
GEO headers only are parsed; individual labels or identities are never printed.
"""
import argparse
import csv
import gzip
import hashlib
import html
import json
import math
import re
import subprocess
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

NCBI = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/"
CODE = ("https://raw.githubusercontent.com/jiwu96/"
        "Multimodal-analysis-has-revealed-new-individual-prediction-patterns-for-AD/"
        "061a9ef319e6c8e78218ceaabb08521e3e936e81/")
SOURCES = {
    "140829.gz": NCBI + "GSE140829/matrix/GSE140829_series_matrix.txt.gz",
    "140830.gz": NCBI + "GSE140830/matrix/GSE140830_series_matrix.txt.gz",
    "wu.xml": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12847898.1/"
               "PMC12847898.1.xml"),
    "wu-supp.pdf": ("https://static-content.springer.com/esm/"
                    "art%3A10.1038%2Fs41746-025-02265-y/MediaObjects/"
                    "41746_2025_2265_MOESM1_ESM.pdf"),
    "wu-patent-zh.html": "https://patents.google.com/patent/CN121148677A/zh",
    "wu-patent-b-zh.html": "https://patents.google.com/patent/CN121148677B/zh",
    "wu-ml.R": CODE + "4.ML-EN.R",
    "zh-ml.html": "https://coaa.istic.ac.cn/openjournal/periodicalArticle/0120260601815275",
}
# HTML sites can regenerate transport markup; parsed text is checked instead.
STABLE = {"140829.gz", "140830.gz", "wu.xml", "wu-supp.pdf", "wu-ml.R"}

def grab(url, path):
    import shutil
    req = Request(url, headers={"User-Agent":"Mozilla/5.0 public research integrity audit"})
    tmp = path.with_name(path.name + ".part")
    try:
        with urlopen(req, timeout=240) as reply, tmp.open("wb") as f:
            shutil.copyfileobj(reply, f)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)

def short(s):
    return " ".join(s.split())

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def geo(p, n):
    rows = {}
    with gzip.open(p, "rt", encoding="utf-8", newline="") as f:
        for s in f:
            if s.startswith("!series_matrix_table_begin"):
                header = next(csv.reader([next(f)], delimiter="\t"))
                break
            if not s.startswith(("!Sample_characteristics_ch1", "!Sample_title\t",
                                 "!Sample_geo_accession\t", "!Series_title\t",
                                 "!Sample_platform_id\t")):
                continue
            k, *v = next(csv.reader([s], delimiter="\t"))
            if k == "!Sample_characteristics_ch1":
                if not v or not all(x.startswith("diagnosis: ") for x in v):
                    continue
            if k in rows:
                raise ValueError("repeated required header: " + k)
            rows[k] = v
        else:
            raise ValueError("matrix section absent")
        probes = []
        for row in csv.reader(f, delimiter="\t"):
            if row[0] == "!series_matrix_table_end":
                break
            try:
                vals = [float(x) for x in row[1:]]
            except ValueError:
                continue
            if len(vals) == n and all(map(math.isfinite,vals)) and len(set(vals)) > 1:
                probes.append(vals)
            if len(probes) == 16:
                break
        assert len(probes) == 16
        signature_count = len(set(zip(*probes)))
    ids = rows["!Sample_geo_accession"]
    d = [x.removeprefix("diagnosis: ") for x in rows["!Sample_characteristics_ch1"]]
    titles = [re.match(r"Whole blood, ([^,]+),", x)[1] for x in rows["!Sample_title"]]
    assert len(ids) == len(set(ids)) == len(d) == n
    assert d == titles and header == ["ID_REF"] + ids
    out = {"sample_columns":len(ids), "cellwise_diagnosis_matches_title":len(d),
           "series_title":rows["!Series_title"][0], "diagnosis_counts":dict(Counter(d)),
           "distinct_sample_signatures_first_16_finite_variable_probes":signature_count,
           "platform_counts":dict(Counter(rows["!Sample_platform_id"]))}
    return out, set(ids)

class Plain(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts = []
        self.suppressed = False
    def handle_starttag(self, tag, attrs):
        if tag in {"script","style"}:
            self.suppressed = True
    def handle_endtag(self, tag):
        if tag in {"script","style"}:
            self.suppressed = False
    def handle_data(self, x):
        if not self.suppressed:
            self.parts.append(x)

def htmltext(p):
    parser = Plain()
    parser.feed(p.read_text(encoding="utf-8"))
    return short(" ".join(parser.parts))

def captures(text, accession):
    g = re.search(accession + r"\s*\((\d+) NCs and (\d+) FTD patients\)", text)
    assert g, accession
    return {"NC":int(g[1]), "stated_FTD":int(g[2])}

def vector_audit(path, page_text, methods):
    import fitz  # PyMuPDF
    zones = {"PD":(220,340), "FTD":(340,460), "OB":(460,580)}
    panels = {"before":(145,294), "after":(294,445)}
    markers = {
        "PD": {"GSE140830":("#f8766d","f",4), "GSE5747":("#7cae00","f",3),
               "GSE72267":("#00bfc4","f",1), "GSE99039":("#c77cff","s",1)},
        "FTD":{"GSE140829":("#f8766d","f",4), "GSE140830":("#00bfc4","f",3)},
        "OB": {"GSE109597":("#f8766d","f",4), "GSE110551":("#00ba38","f",3),
               "GSE181339":("#619cff","f",1)},
    }
    result = {}
    with fitz.open(path) as doc:
        pg = doc[14]
        assert not pg.get_images()
        artwork = pg.get_drawings()
        for z, (ylo,yhi) in zones.items():
            result[z] = {}
            for phase,(xlo,xhi) in panels.items():
                pick = {k:[] for k in markers[z]}
                keys = {key:lab for lab,key in markers[z].items()}
                for draw in artwork:
                    rect = draw["rect"]
                    x,y = (rect.x0+rect.x1)/2, (rect.y0+rect.y1)/2
                    col = draw["fill"] or draw["color"]
                    op = draw["type"]
                    if not (xlo < x < xhi and ylo < y < yhi) or col is None:
                        continue
                    c = "#" + "".join("%02x"%round(255*u) for u in col)
                    lab = keys.get((c,op,len(draw["items"])))
                    # A purple plus is rendered by two strokes, so count horizontal only.
                    if lab is None or (op == "s" and rect.height > .002):
                        continue
                    pick[lab].append((draw["items"],round(x,4),round(y,4),draw["seqno"]))
                result[z][phase] = {}
                for lab, seq in pick.items():
                    # Each glyph class has a final legend glyph, after its contiguous data stream.
                    assert len(seq)>=5 and seq[-1][-1] - seq[-2][-1] > 15
                    glyphs = seq[:-1]
                    n = len(glyphs)
                    repeats = n%2==0 and all(a[0]==b[0] for a,b in zip(
                        glyphs[:n//2], glyphs[n//2:]))
                    result[z][phase][lab] = {
                        "plotted_paths_excluding_legend":n,
                        "distinct_centres_at_0_0001pt":len(set((r[1],r[2]) for r in glyphs)),
                        "second_half_equals_first_path_for_path":repeats,
                    }
    f = result["FTD"]
    expect = {"GSE140829":(453,453,False), "GSE140830":(278,139,True)}
    for phase in panels:
        for label,d in f[phase].items():
            assert tuple(d.values()) == expect[label]
    assert result["FTD"]["before"] == result["FTD"]["after"]
    assert result["PD"]["before"] == result["PD"]["after"]
    assert result["OB"]["before"] == result["OB"]["after"]
    assert all(not d["second_half_equals_first_path_for_path"]
               for group in ("PD","OB") for d in result[group]["before"].values())
    pd_panel = page_text.split("Before batch correction",1)[1].split("FTD",1)[0]
    assert re.search(r"\bGSE5747\b", pd_panel) and re.search(r"\bGSE140830\b",pd_panel)
    result["methods_PD_series_sample_totals"] = {
        g:sum(int(k) for k in re.search(g+r" \((\d+) NCs and (\d+) PD patients\)",methods).groups())
        for g in ("GSE6613","GSE57475","GSE72267","GSE99039")}
    return result

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, default=Path("input"))
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args()
    dp = args.input_dir
    if args.fetch:
        dp.mkdir(parents=True, exist_ok=True)
        for f,v in SOURCES.items():
            if not (dp / f).exists():
                grab(v, dp/f)
    a, aid = geo(dp/"140829.gz",587)
    b, bid = geo(dp/"140830.gz",542)
    assert a["diagnosis_counts"] == {"AD":204,"MCI":134,"Control":249}
    assert b["diagnosis_counts"] == {"bvFTD":80,"nfvPPA":47,"PSP":54,
                                      "svPPA":44,"CBS":36,"Control":281}
    assert not (aid & bid)

    root = ET.parse(dp/"wu.xml").getroot()
    paras = [short("".join(p.itertext())) for p in root.findall(".//p")]
    methods = next(p for p in paras if p.startswith("Multiple transcriptomic data") and "GSE140829" in p)
    stated_a, stated_b = (captures(methods, g) for g in ("GSE140829","GSE140830"))
    ad_source_ad = a["diagnosis_counts"]["AD"]
    ftd_source_total = b["sample_columns"] - b["diagnosis_counts"]["Control"]
    fig7 = next(e for e in root.findall(".//fig") if (e.findtext("label") or "").strip() == "Fig. 7")
    cap = short(" ".join("".join(x.itertext()) for x in fig7.findall("./caption/p")))
    ck = re.search(r"FTD cohort:.*?AUC = ([0-9.]+), 95% CI: ([0-9.]+)[–-]([0-9.]+)", cap)
    assert ck and "high specificity against FTD" in cap

    page = subprocess.check_output(["pdftotext","-f","15","-l","15","-layout",
                                   str(dp/"wu-supp.pdf"),"-"], text=True)
    block = re.search(r"(?ms)^\s*b\s+FTD\s+FTD\s*$.*?(?=^\s*c\s+OB:)", page)
    assert block and "SF11. Batch effect correction" in page
    assert "Before batch correction" in block[0] and "After batch correction" in block[0]
    legends = Counter(re.findall(r"GSE\d+", block[0]))
    assert legends == {"GSE140829":2,"GSE140830":2}

    vectors = vector_audit(dp/"wu-supp.pdf",page,methods)
    patents = {}
    for name,dt,fn in [
        ("CN121148677A","2025-12-16","wu-patent-zh.html"),
        ("CN121148677B","2026-10-23","wu-patent-b-zh.html"),
    ]:
        patent = htmltext(dp/fn)
        pm = re.search(r"GSE140829：包括(\d+)名健康对照组和(\d+)名FTD患者", patent)
        assert name in patent and pm
        patent_auc = re.search(r"在PD和FTD患者中分别仅为([0-9.]+)（图3b）和([0-9.]+)（图3c）", patent)
        assert patent_auc and dt in patent
        assert (int(pm[1]),int(pm[2])) == (stated_a["NC"],stated_a["stated_FTD"])
        patents[name] = {"GSE140829":stated_a,"publication_date":dt,
                         "figure_3c_FTD_AUC":float(patent_auc[2])}

    r_lines = (dp/"wu-ml.R").read_text(encoding="utf-8").splitlines()
    r_calls = {}
    snippets = [
        ("section","######pd-ftd-ob###########"), ("read","expFile=\"5fd.normalize.txt\""),
        ("label","y = ifelse(y == \"Control\", 0, 1)"),
        ("fit","logit = glm(y ~ ., family=binomial(link='logit'), data=rt)"),
        ("score","pred = predict(logit, newx=rt)"),
        ("roc","roc1 = roc(y, as.numeric(pred))"),
    ]
    start = 0
    for key, prefix in snippets:
        num = next(i for i in range(start,len(r_lines)) if r_lines[i].strip().startswith(prefix))
        r_calls[key] = {"line":num+1,"code":prefix}
        start = num+1

    domestic = htmltext(dp/"zh-ml.html")
    domestic = html.unescape(domestic)
    # This third-party-hosted journal abstract may insert spaces between Chinese tokens.
    cn = re.sub(r"\s+", "", domestic)
    assert "10.3969/j.issn.1006-1959.2026.09.001" in cn
    assert "GSE63060+GSE63061为训练集" in cn
    assert "在其余15个数据集进行外部验证" in cn
    assert re.search(r"16[个组套].{0,30}15[个组套].{0,20}转录组", cn) or re.search(
        r"16[个组套].{0,45}转录组.{0,10}15", cn)
    assert "GSE120584" in cn
    mixture = stated_a["stated_FTD"] + stated_b["stated_FTD"]
    val = float(ck[1])
    bad_frac = ad_source_ad/mixture
    ftd_frac = 1-bad_frac
    out = {
        "geo_series_matrix": {"GSE140829":a, "GSE140830":b,
                              "shared_GSM_accessions":len(aid & bid),
                              "GSE140829_FTD_spectrum_columns":a["sample_columns"]-sum(a["diagnosis_counts"].values()),
                              "GSE140830_FTD_spectrum_columns":ftd_source_total},
        "publisher_original": {"doi":"10.1038/s41746-025-02265-y",
                               "methods": {"GSE140829":stated_a,"GSE140830":stated_b},
                               "figure_7c": {"described_group":"FTD","AUC":val,
                                             "CI_95":[float(ck[2]),float(ck[3])]},
                               "supplement_PDF_physical_page_SF11":15,
                               "legend_counts_in_FTD_SF11b":dict(legends)},
        "CN_patent_public_texts":patents,
        "SF11_vector_paths":vectors,
        "R_pd_ftd_ob_section":r_calls,
        "if_stated_positive_counts_all_entered_fig7c": {
            "total_positive_labels":mixture,
            "GSE140829_AD_source_columns":ad_source_ad,
            "GSE140829_AD_fraction_of_positive_labels":bad_frac,
            "source_FTD_spectrum_positive_columns_in_listed_subset":stated_b["stated_FTD"],
            "total_listed_control_columns":stated_a["NC"]+stated_b["NC"],
            "target_AUC_range_under_unrestricted_score_subgroup_mixture": [
                max(0.0,(val-bad_frac)/ftd_frac), min(1.0,val/ftd_frac)],
            "AD_AUC_against_pooled_controls_if_FTD_AUC_zero":val/bad_frac,
            "AD_AUC_against_pooled_controls_if_FTD_AUC_one":(val-ftd_frac)/bad_frac,
        },
        "domestic_journal_abstract_inventory": {
            "doi":"10.3969/j.issn.1006-1959.2026.09.001","stated_sources_all_types":16,
            "stated_transcriptomic_sources":15,"explicit_GEO_train_sources":2,
            "stated_other_external_sources":15,"remaining_within_stated_inventory_all_types":16-2,
            "remaining_within_stated_inventory_transcriptome_only":15-2,
        },
        "input_urls": SOURCES,
        "stable_original_input_sha256": {f:sha(dp/f) for f in sorted(STABLE)},
    }
    print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))

if __name__ == "__main__":
    main()
