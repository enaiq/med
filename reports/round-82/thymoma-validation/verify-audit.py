#!/usr/bin/env python3
"""Cross-check only public primary sources; stdout contains aggregate counts."""
from argparse import ArgumentParser
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from math import comb, erfc, sqrt
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen
import xml.etree.ElementTree as ET

from openpyxl import load_workbook
from PIL import Image

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
SOURCES = {
    "jiang.pdf": "https://pdf.hanspub.org/acm20230800000_49518256.pdf",
    "GSE94769-brief.txt": f"{GEO}?acc=GSE94769&form=text&view=brief&targ=all",
    "GSE55852-brief.txt": f"{GEO}?acc=GSE55852&form=text&view=brief&targ=all",
    "GSE42977-brief.txt": f"{GEO}?acc=GSE42977&form=text&view=brief&targ=all",
    "GSE46977-brief.txt": f"{GEO}?acc=GSE46977&form=text&view=brief&targ=all",
    "GSE29695.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE29nnn/GSE29695/matrix/GSE29695_series_matrix.txt.gz",
    "review.xml": PMC+"PMC12518590.1/PMC12518590.1.xml",
    "yang.xml": PMC+"PMC8873981.1/PMC8873981.1.xml",
    "yang-fig6.jpg": PMC+"PMC8873981.1/fgene-13-668696-g006.jpg",
    "yang-T11.xlsx": PMC+"PMC8873981.1/Table11.XLSX",
    "yang-T13.xlsx": PMC+"PMC8873981.1/Table13.XLSX",
    "yang-T14.xlsx": PMC+"PMC8873981.1/Table14.XLSX",
}

def inputs(args):
    paths = {}
    for name, url in SOURCES.items():
        p = args.inputs / name
        if not p.exists():
            if args.offline:
                raise FileNotFoundError(p)
            p.parent.mkdir(parents=True, exist_ok=True)
            with urlopen(url, timeout=60) as r:
                data = r.read()
            if not data:
                raise ValueError(f"empty public source: {name}")
            p.write_bytes(data)
        paths[name] = p
    return paths

def records(text, tag):
    return [m.strip() for m in re.findall(r"^!"+re.escape(tag)+r" = (.*)$", text, re.M)]

def geo_summary(text, annot=None):
    field = "Sample_characteristics_ch1" if annot else "Sample_source_name_ch1"
    vals = records(text, field)
    if annot:
        vals = [v.removeprefix(annot) for v in vals if v.startswith(annot)]
    out = {
        "assay": records(text,"Series_type"),
        "platform": records(text,"Series_platform_id"),
        "specimen_organism": sorted(set(records(text,"Sample_organism_ch1"))),
        "registered_samples": len(set(records(text,"Sample_geo_accession"))) or len({m for v in records(text,"Series_sample_id") for m in re.findall(r"GSM\d+",v)}),
        "source_or_histology": dict(Counter(vals)),
        "title": records(text,"Series_title")[0],
    }
    return out

def parse_matrix(path):
    fields = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):
                break
            row = next(csv.reader([l], delimiter="\t"))
            if not row or not row[0].startswith("!Sample_"):
                continue
            name = row[0].removeprefix("!Sample_")
            if name == "characteristics_ch1":
                key = row[1].split(": ",1)[0]
                fields[key] = [x.split(": ",1)[1] for x in row[1:]]
            elif name in ("geo_accession","title"):
                fields[name] = row[1:]
    return {k: dict(zip(fields["geo_accession"], vals, strict=True)) for k, vals in fields.items()}

def xml_text(x):
    return " ".join(" ".join(x.itertext()).split())

def sheet(path):
    w = load_workbook(path, read_only=True, data_only=True)
    try: return [r for r in w.active.values if any(z is not None for z in r)]
    finally: w.close()

def score_stats(rows):
    cases = {tuple(r[0].split("-")[:3]) for r in rows}
    a = Counter((r[0].split("-")[-1],r[2]) for r in rows)
    h = Counter((r[15],r[2]) for r in rows)
    pos = [float(r[14]) for r in rows if r[2] == 1]
    neg = [float(r[14]) for r in rows if r[2] == 0]
    twice_u = sum(2*(p>n)+(p==n) for p in pos for n in neg)
    obs = var = 0.0
    for t in sorted({r[1] for r in rows if r[2]}):
        atrisk = [r for r in rows if r[1]>=t]
        d = [r for r in rows if r[1]==t and r[2]]
        n, n1, D = len(atrisk), sum(r[15]=="high" for r in atrisk), len(d)
        obs += sum(r[15]=="high" for r in d) - D*n1/n
        if n>1: var += D*(n-D)*n1*(n-n1)/(n*n*(n-1))
    return {"n_rows":len(rows), "case_prefix_n":len(cases),
            "sample_type_01_primary_11_solid_tissue_normal_by_event":{f"{i}:{j}":v for (i,j),v in sorted(a.items())},
            "risk_group_by_event":{f"{i}:{j}":v for (i,j),v in sorted(h.items())},
            "binary_status_roc":{"half_tie_numerator_x2":twice_u,"denominator_x2":2*len(pos)*len(neg),"auc":twice_u/(2*len(pos)*len(neg))},
            "logrank_two_sided":erfc(abs(obs/sqrt(var))/sqrt(2))}

def fisher(a, b, c, d):
    m, x, k = a+b+c+d, a+b, a+c
    den=comb(m,k)
    f=lambda i: comb(x,i)*comb(m-x,k-i)
    return sum(f(i) for i in range(max(0,k-m+x),min(x,k)+1) if f(i)<=f(a))/den

def external(rows):
    out={}
    for col, end, case, ctrl in [(2,"advanced_stage","III_IV","I_II"),(3,"relapse","YES","NO"),(4,"metastasis","YES","NO")]:
        cnt=Counter((r[1],r[col]) for r in rows)
        a,b,c,d=map(lambda k:cnt[k],[("high",case),("high",ctrl),("low",case),("low",ctrl)])
        out[end]={"high":[a,b],"low":[c,d],"fisher_two_sided":fisher(a,b,c,d),
                  "binary_split_auc":(a/(a+c)+d/(b+d))/2}
    return out

def main():
    p = ArgumentParser()
    p.add_argument("--inputs",type=Path,default=Path("_source_thymoma"))
    p.add_argument("--offline",action="store_true")
    paths=inputs(p.parse_args())
    text={f:paths[f].read_text() for f in SOURCES if f.endswith(".txt")}
    g={q:geo_summary(text[f"{q}-brief.txt"],pref) for q,pref in
       [("GSE94769","tissue: "),("GSE55852","tumor: "),("GSE42977","tissue: ")]}
    g["GSE42977"]["source_category"] = dict(Counter(records(text["GSE42977-brief.txt"], "Sample_source_name_ch1")))
    g["GSE46977"] = geo_summary(text["GSE46977-brief.txt"])
    g["GSE46977"]["series_platform_organism_field"] = records(text["GSE46977-brief.txt"],"Series_platform_organism")
    jiang=subprocess.check_output(["pdftotext","-layout",paths["jiang.pdf"],"-"]).decode()
    jiang_locs=[all(x in a for x in ("GSE94769","GSE55852","GSE42977"))
                for a in re.split(r"\f",jiang)]
    venn={"GSE55852_only":3580,"GSE46977_only":3694,"GSE94769_only":11134,
          "GSE55852_and_GSE46977_only":1553,"GSE55852_and_GSE94769_only":3179,
          "GSE46977_and_GSE94769_only":1051,"all_three":1259}
    venn_marginal={a:sum(v for k,v in venn.items() if a in k or k=="all_three")
                   for a in ["GSE55852","GSE46977","GSE94769"]}
    assert venn_marginal=={"GSE55852":9571,"GSE46977":7557,"GSE94769":16623}
    jy={"text_accessions_on_pdf_pages":[i+1 for i,k in enumerate(jiang_locs) if k],
        "fig1_accession_transcription":list(venn_marginal),"fig1_page_in_pdf":4,
        "fig1_venn_transcribed_disjoint_counts":venn,"fig1_venn_computed_margins":venn_marginal,
        "GEO_official":g}
    rv=ET.parse(paths["review.xml"])
    tr=[xml_text(t) for t in rv.iter("tr") if "GSE29695 set" in xml_text(t)]
    assert len(tr)==1 and "0.93" in tr[0]
    y=ET.parse(paths["yang.xml"])
    src=[xml_text(t) for t in y.iter("p") if "0.931" in xml_text(t) and "Figure 6C" in xml_text(t)]
    assert len(src)==1
    with Image.open(paths["yang-fig6.jpg"]) as jpg:
        im=jpg.convert("RGB")
        assert im.size==(708,500)
        def redcolumn(x):
            return [y for y in range(30,191) if (lambda r,g,b:r>g+35 and r>b+25)(*im.getpixel((x,y)))]
        color={x:redcolumn(x) for x in (530,535,540,560)}
    assert max(color[530])<min(color[535]) and max(color[535])>max(color[540])
    r11=sheet(paths["yang-T11.xlsx"])[2:]
    r13=sheet(paths["yang-T13.xlsx"])
    r14=sheet(paths["yang-T14.xlsx"])[2:]
    z=parse_matrix(paths["GSE29695.gz"])
    assert {r[0] for r in r14}==set(z["tissue"])==set(r13[1][1:])
    for row in r14:
        for col,key in [(2,"stage"),(3,"relapse"),(4,"metastasis")]:
            field=[k for k in z if k.startswith(key+" ")][0]
            assert row[col]==z[field][row[0]]
    human=[r for r in r14 if z["tissue"][r[0]]=="Fresh Frozen Human Tumors"]
    lines=[r for r in r14 if z["tissue"][r[0]]=="Cell Line"]
    assert len(human)==37 and len(lines)==4
    assert all(all(v=="NA" for v in r[2:5]) for r in lines)
    ext_full=external(r14); ext_human=external(human)
    assert ext_full==ext_human
    yy={"review_table3_ref84_auc_for_GSE29695":0.93,"source_results_auc_attributed_to_fig6c":0.931,
        "figure6c_printed_auc_visual_transcription":0.889,"figure6c_RGB_red_y_by_x":color,
        "source_attachment_table11_TCGA":score_stats(r11),
        "source_attachment_table11_TCGA_primary_only":score_stats([r for r in r11 if r[0].endswith("-01")]),
        "attachment13_14_and_GEO_expression_column_sets_all_match":True,
        "all_41_clinical_flags_by_GSM_match_GEO":True,"GEO_series_sample_n":len(r14),
        "GEO_clinical_fields_in_used_attachment":list(sheet(paths["yang-T14.xlsx"])[1][1:]),
        "risk_counts_all":dict(Counter(r[1] for r in r14)),
        "risk_counts_human_tumor":dict(Counter(r[1] for r in human)),
        "risk_counts_cell_line":dict(Counter(r[1] for r in lines)),
        "human_only_external_endpoint_counts":ext_human}
    metadata={name:{"url":SOURCES[name],"sha256":sha256(path.read_bytes()).hexdigest(),"bytes":path.stat().st_size}
              for name,path in paths.items()}
    print(json.dumps({"jiang_GEO_source":jy,"yang_auc_assignment":yy,"source_integrity":metadata},
                     sort_keys=True,ensure_ascii=False,indent=2))

if __name__=="__main__": main()
