#!/usr/bin/env python3
"""Aggregate R45 audit. Python 3.11+, NumPy/Pillow/lxml/openpyxl; pdftotext/pdfimages, Tesseract 5.5, curl.
No per-subject data, GEO specimen keys, or raw array fingerprints are emitted.
"""
import argparse
import collections as col
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
from PIL import Image
from lxml import etree, html
import openpyxl

BASE = Path(__file__).parent
PARSER = argparse.ArgumentParser(description=__doc__)
PARSER.add_argument("--cache", type=Path, required=True)
PARSER.add_argument("--out", type=Path, required=True)
PARSER.add_argument("--offline", action="store_true")
CONFIG = PARSER.parse_args()
CONFIG.cache.mkdir(exist_ok=True, parents=True)

def sha(path, zipped=False):
    h = hashlib.sha256()
    with (gzip.open if zipped else open)(path, "rb") as f:
        while buf := f.read(1024*1024):
            h.update(buf)
    return h.hexdigest()

def stored(name, url, check=None, size=None, directory=None):
    path = (directory or CONFIG.cache) / name
    if not path.is_file():
        if CONFIG.offline:
            raise FileNotFoundError(path)
        tmp = path.with_suffix(path.suffix + ".download")
        subprocess.run(["curl", "-fLsS", "--retry", "3", "--max-time", "120", url,
                        "-o", str(tmp)], check=True)
        tmp.replace(path)
    if size is not None:
        assert path.stat().st_size == size, f"length changed: {name}"
    if check is not None:
        assert sha(path) == check, f"source changed: {name}"
    return path

manifest = json.loads((BASE/"sources.json").read_text())
def get_base(ent):
    if ent.get("versioned_dynamic_html"):
        return ent["name"], stored(ent["name"], ent["url"])
    return ent["name"], stored(ent["name"], ent["url"], ent["sha256"], ent["bytes"])
with ThreadPoolExecutor(10) as pool:
    SOURCE = dict(pool.map(get_base, manifest["inputs"]))

def headers(accession, rows=False):
    hdr, chars, descr, probes = {}, {}, [], {}
    with gzip.open(SOURCE[f"{accession}.matrix.gz"], "rt") as f:
        for r in csv.reader(f, delimiter="\t"):
            if not r: continue
            k, vals = r[0], r[1:]
            if k == "!series_matrix_table_begin" and not rows: break
            if k == "!Sample_characteristics_ch1":
                kinds = {v.partition(":")[0].strip().casefold() for v in vals if v}
                if len(kinds) == 1:
                    key = kinds.pop()
                    assert key not in chars
                    chars[key] = [v.partition(":")[2].strip().casefold() for v in vals]
            elif k == "!Sample_description":
                descr.append(vals)
            elif k.startswith("!Sample_"):
                hdr[k.removeprefix("!Sample_")] = vals
            elif rows and k[0].isdigit():
                try:
                    value = np.array(vals, dtype=np.float64)
                    if np.isfinite(value).all(): probes[k] = value
                except ValueError:
                    pass
    n = len(hdr["geo_accession"])
    assert len(set(hdr["geo_accession"])) == n
    assert all(len(a) == n for a in chars.values())
    return hdr, chars, descr, probes

A, CA, DA, PA = headers("GSE50161", True)
B, CB, DB, PB = headers("GSE66354", True)
C, CC, _, _ = headers("GSE54934")
SP, CSP, _, _ = headers("GSE64415")
WB, CW, _, _ = headers("GSE189939")

def pdf_text(name, p):
    t = subprocess.check_output(["pdftotext", "-f", str(p), "-l", str(p), "-layout",
                                 str(SOURCE[name]), "-"], text=True)
    return " ".join(t.split())

def crop_ocr(fu):
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        subprocess.run(["pdfimages", "-f", "5", "-l", "5", "-j", str(fu),
                        str(tmp/"original")], check=True)
        paths = list(tmp.glob("original-*.jpg"))
        assert len(paths) == 1
        im = np.array(Image.open(paths[0]).convert("RGB"))
        assert im.shape == (2696,3804,3)
        output = {"embedded_jpeg_size_wh": [3804,2696], "embedded_jpeg_sha256": sha(paths[0]), "PDF_page":5}
        label_ids = []
        for panel,x0,x1,y0,y1,bar_y,n,mat,chars,normal in [
            ("A",280,1264,1276,1414,206,59,A,CA,"normal"),
            ("B",1747,2974,1293,1428,216,77,B,CB,"normal brain"),
        ]:
            lo,hi=x0,x1
            cuts = np.rint(np.linspace(lo,hi,n+1)).astype(int)
            tall = Image.new("L",((y1-y0)*3+42,n*85),255)
            centers = []
            for i,(u,v) in enumerate(zip(cuts,cuts[1:])):
                tile = Image.fromarray(im[y0:y1,u:v]).convert("L").rotate(90,expand=True)
                tile = tile.resize(((y1-y0)*3,(v-u)*3))
                tall.paste(tile,(20,15+i*85))
                rgb = im[bar_y,(u+v)//2].astype(int)
                centers.append("normal" if rgb[2]>rgb[0] else "tumor")
            tall.save(tmp/"ocr.png")
            env = dict(os.environ, OMP_THREAD_LIMIT="1")
            variants = []
            for mode in ("6","4"):
                raw = subprocess.run(["tesseract", str(tmp/"ocr.png"), "stdout","--psm", mode,
                                      "-c","tessedit_char_whitelist=GSM0123456789"],
                                     check=True,capture_output=True,text=True,env=env).stdout
                variants.append([l.strip() for l in raw.splitlines() if l.strip()])
            labels = variants[0]
            assert labels == variants[1] and len(labels) == len(set(labels)) == n
            assert all(re.fullmatch(r"GSM\d{7}", x) for x in labels)
            allowed = set(k for k,t,d in zip(mat["geo_accession"],chars["tissue"],chars["disease state"])
                          if "ependymoma" in t or d == normal)
            assert set(labels) == allowed
            lut = {g:i for i,g in enumerate(mat["geo_accession"])}
            indexes = [lut[g] for g in labels]
            label_ids.append(indexes)
            seen = [("normal" if chars["disease state"][i] == normal else "tumor") for i in indexes]
            assert seen==centers, (panel,col.Counter(seen),col.Counter(centers))
            output[panel] = dict(
                labels_read_twice=n, barcode_matches=n,
                figure_annotation_counts=dict(col.Counter(centers)),
                archive_tissue_counts=dict(col.Counter(chars["tissue"][i] for i in indexes)),
                label_strip_xyxy=[lo,y0,hi,y1], label_span_x=[lo,hi], color_strip_y=bar_y,
                color_and_geo_group_agreement=sum(a==b for a,b in zip(centers,seen)),
                archive_platforms=sorted(set(mat["platform_id"])),
                total_archive_records=len(mat["geo_accession"]))
        return output, label_ids

def zs(x):
    x=x-x.mean(axis=0)
    return x/np.linalg.norm(x,axis=0)

def overlaps(aidx,bidx):
    common = sorted(PA.keys() & PB.keys())
    aa,bb = (np.array([M[k][idx] for k in common]) for M,idx in ((PA,aidx),(PB,bidx)))
    r = zs(aa).T @ zs(bb)
    a2b,b2a = r.argmax(axis=1),r.argmax(axis=0)
    keep = []
    not_chosen = np.ones(r.shape, bool)
    def fmt(x): return round(float(x),9)
    for i,j in enumerate(a2b):
        if b2a[j]==i and r[i,j]>=0.995:
            keep.append((aidx[i],bidx[j],r[i,j],r[i,j]-np.partition(r[i],-2)[-2]))
            not_chosen[i,j] = False
    keep.sort(key=lambda x:A["geo_accession"][x[0]])
    ph = [(A["supplementary_file"][i].replace("ftp:","https:"),
           B["supplementary_file"][j].replace("ftp:","https:")) for i,j,_,_ in keep]
    target=(CONFIG.cache/"cel")
    target.mkdir(exist_ok=True)
    def get_cel(url):
        p=stored(url.rsplit("/",1)[-1],url,directory=target)
        return sha(p,True)
    query=[u for p in ph for u in p]
    with ThreadPoolExecutor(14) as pool:
        raw=list(pool.map(get_cel, query))
    left,right=raw[::2],raw[1::2]
    same=[CA["tissue"][i] if CA["disease state"][i]!="normal" else "normal brain"
          for (i,j,rr,gap),x,y in zip(keep,left,right) if x==y]
    atyp = [(i,j) for i,j,_,_ in keep if CA["disease state"][i] == "normal"]
    explicit = sum(bool(re.search(r"\breanalysis of "+A["geo_accession"][i]+r"\b",DB[0][j],re.I))
                   for i,j in atyp)
    numsA = [i for i in aidx if CA["disease state"][i] == "normal"]
    donor = re.compile(r"^NORMAL-([^-]+)-")
    assert all(donor.match(A["title"][i]) for i in numsA)
    donor_counts = sorted(col.Counter(donor.match(A["title"][i]).group(1) for i in numsA).values())
    return dict(
        eligible_cross_comparisons=int(r.size), archive_common_finite_numeric_probes=len(common),
        selected_mutual_nearest_min_r=.995, pairs_above_cutoff=len(keep),
        selected_r_min=fmt(min(x[2] for x in keep)), selected_r_max=fmt(max(x[2] for x in keep)),
        min_selected_A_top1_minus_top2=fmt(min(x[3] for x in keep)),
        unselected_r_max=fmt(r[not_chosen].max()),
        no_shared_GSM=not bool(set(A["geo_accession"])&set(B["geo_accession"])),
        selected_tumor_source_types=dict(col.Counter(CB["tissue"][j] for i,j,_,_ in keep
                                                    if CA["disease state"][i]!="normal")),
        original_CEL_exact_decompressed_counts=dict(col.Counter(same)),
        original_CEL_checks=len(ph), original_CEL_source_bytes=sum((target/u.rsplit("/",1)[-1]).stat().st_size for u in query),
        cross_shift_of_saved_raw_matches=sum(x==right[(i+1)%len(right)] for i,x in enumerate(left)),
        archive_preexisting_explicit_normal_reanalysis_links=explicit,
        normal_brain_original_labelprefix_cluster_sizes=donor_counts)

def wu():
    for case, p, required in [
      ("wu-2022-pmc.pdf",6,["36 EPN patients","2.2e−16","Fisher–Pitman"]),
      ("wu-2022-pmc.pdf",7,["36 EPN samples","36 EPN patients","Mann–Whitney"]),
      ("fu.pdf",2,["14 SP-EP patients","GSE54934","GSE66354","GSE50161"]),
      ("fu.pdf",4,["5,151 DEGs","2,679","2,472"])]:
        content=pdf_text(case,p)
        for term in required:
            assert term.casefold() in content.casefold(), (p,term)
    pws=openpyxl.load_workbook(SOURCE["wu-table1.xlsx"],read_only=True,data_only=True)
    data=list(pws.active.values)
    assert data[0][4:7] == ("Sexuality","Clinical diagnosis","Recurrent stage")
    ctab=col.Counter((str(row[6]).casefold(),str(row[4]).casefold()) for row in data[1:] if row[0])
    geo=col.Counter(zip(CW["relapse"],CW["sex"]))
    assert ctab==geo
    gill=etree.parse(SOURCE["gillen.xml"])
    giller=" ".join(" ".join(gill.getroot().itertext()).split())
    assert ("26 childhood EPN patient samples" in giller
            and "three of the five RELA samples that were from first recurrences" in giller)
    go=etree.parse(SOURCE["gojo-jats.xml"])
    goer=" ".join(" ".join(go.getroot().itertext()).split())
    assert re.search(r"20 fresh surgical tumor specimens from 18 EPN patients",goer)
    assert "two subsequent recurrent surgical samples of a patient" in goer
    n=36
    return dict(
        figure4B_reported_n_patients=n, figure4B_reported_P_upper=2.2e-16,
        most_balanced_group_assignments=math.comb(n,n//2),
        exact_permutation_minimum_conservative=1/math.comb(n,n//2),
        standard_scalar_FP_z2_max=n-1,
        scalar_FP_two_sided_asymptotic_P_min=math.erfc(math.sqrt((n-1)/2)),
        multi_feature_FP_chi_square_statistic_max=n-1,
        local_deposited_libraries=len(WB["geo_accession"]),
        local_stage_x_sex_cohort_counts={a+"_"+b:k for (a,b),k in sorted(ctab.items())},
        source_Gojo_primary_article_fresh_surgical_specimens=20,
        source_Gojo_primary_article_fresh_surgical_donors=18,
        source_Gillen_primary_article_tumor_specimens=26,
        source_Gillen_primary_article_recurrence=3,
        source_Gillen_primary_article_recurrences_molecular_group="RELA",
        source_Gillen_primary_article_initial=23)

def domestic():
    xsrc=SOURCE["cn-shenzhen.html"].read_text()
    js=re.search(r"window\.metaData\s*=\s*(\{[^\r\n]+\});",xsrc)
    assert js
    j=json.loads(js.group(1))["article"]
    zh=" ".join(html.fromstring(j["zhaiyao_cn"]).text_content().split())
    en=" ".join(html.fromstring(j["zhaiyao_en"]).text_content().split())
    cnt_zh, pc_zh=re.search(r"坏死/囊变\s*(\d+)\s*例\s*[(（]([\d.]+)%[)）]",zh).groups()
    cnt_en, pc_en=re.search(r"necrosis/cystic degeneration in (\d+) cases \(([\d.]+)%\)",en).groups()
    base_sz=int(re.search(r"among the (\d+) ependymoma cases",en).group(1))
    assert "14例中瘤内" in zh and cnt_zh==cnt_en
    zp=pdf_text("cn-shenzhen-orig.pdf",1)
    assert re.search(r"坏死/囊变\s*13\s*例\s*[(（]92\.9%[)）]",zp)
    assert re.search(r"necrosis/cystic degeneration in 13 cases \(2\.9%\)",zp)
    assert re.search(r"坏死/囊变\s*13\s*例\s*[(（]92\.9%[)）]",pdf_text("cn-shenzhen-orig.pdf",2))
    p=html.parse(str(SOURCE["cn-21.html"]))
    t=" ".join(p.getroot().text_content().split())
    assert "后颅窝室管膜瘤A型" in t and "16例(76.2%)" in t and "5例(23.8%)" in t
    return {"Xu_Journal_of_Molecular_Imaging_necrosis_or_cystic_change":{
                "cohort_n":base_sz,"affected_n":int(cnt_en),"Chinese_abstract_percent":float(pc_zh),
                "English_abstract_percent":float(pc_en),"recomputed_percent_round1":round(100*int(cnt_en)/base_sz,1)},
            "Wang_Caihong_Clinical_and_Pathological_Journal_PF_type_counts": {"PFA":16,"PFB":5},
            "figure_count_eligibility_control":"the journal abstract explicitly defines posterior fossa cohorts, not a proof of case linkage"}

heat, coverage = crop_ocr(SOURCE["fu.pdf"])
out=dict(
    fu_figure2=heat,
    fu_figure2_CEL_overlap=overlaps(*coverage),
    manuscript_other_accession_GSE54934={
        "total_records":len(C["geo_accession"]),
        "platforms":sorted(set(C["platform_id"])),
        "labels":dict(col.Counter(CC["sample group"])),
        "tissue_subtype":dict(col.Counter(CC["tissue subtype"]))},
    anatomically_positive_control_GSE64415={
        "archive_n":len(SP["geo_accession"]),
        "archive_platforms":sorted(set(SP["platform_id"])),
        "locations":dict(col.Counter(CSP["brain location"])),
        "spinal_molecular_types":dict(col.Counter(y for x,y in zip(CSP["brain location"],CSP["molecular subgroup"]) if x=="spinal"))},
    wu_figure4B_and_source_units=wu(), domestic_clinical_control=domestic())
CONFIG.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
