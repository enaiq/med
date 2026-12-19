#!/usr/bin/env python3
"""Reproduce aggregate PCaseek figure/table checks without emitting case identifiers or values."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, InvalidOperation
from hashlib import file_digest, sha256
from io import BytesIO
from itertools import combinations, product
import json
from math import comb, prod, sqrt
from pathlib import Path
import re
from urllib.request import Request, urlopen
from zipfile import ZipFile
import xml.etree.ElementTree as ET

import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image

HERE=Path(__file__).resolve().parent
CLIN_NO_TUMOR="Non-tumor Individual Urine"
CLIN_TUMOR="PCa Individual Urine"
XML="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def inputs(cfg, cache, offline):
    cache.mkdir(parents=True,exist_ok=True)

    def take(pair):
        key, x=pair
        f=cache/x["file"]
        if not f.exists():
            if offline:raise FileNotFoundError(f)
            tmp=f.with_suffix(f.suffix+".part")
            with urlopen(Request(x["url"],headers={"User-Agent":"AcademicSourceReplay/1.0"}),timeout=80) as src, tmp.open("wb") as out:
                while buf:=src.read(1024*1024):out.write(buf)
            tmp.replace(f)
        with f.open("rb") as raw:
            if file_digest(raw,"sha256").hexdigest()!=x["sha256"]:raise ValueError(f"Source digest changed: {f.name}")
        assert f.stat().st_size==x["bytes"]
        return key,f

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(take,cfg["replay"].items()))


def number(v):
    try:
        x=Decimal(str(v).strip())
        return x if x.is_finite() else None
    except InvalidOperation:
        return None


def dimensions(v):
    hits=re.findall(r"\d+(?:\.\d+)?",str(v))
    return tuple(map(Decimal,hits)) if len(hits)==3 and all(Decimal(x)>0 for x in hits) else None


def all_clinical(path):
    book=load_workbook(path,read_only=True,data_only=True)
    rows=[]
    for sheet in (CLIN_TUMOR,CLIN_NO_TUMOR):
        rr=list(book[sheet].values)
        cols=rr[1]
        assert cols[:7]==("Sample ID","Label","Dataset","Age","tPSA","fPSA","Prostate Volume")
        for i,r in enumerate(rr[2:],3):
            if not r[1]:continue
            vtuple=tuple(number(x) for x in r[3:6])+((r[6] if dimensions(r[6]) else None),)
            rows.append({"row":i,"sheet":sheet,"tumor":sheet==CLIN_TUMOR,"cohort":r[2],"id":r[0],
                         "label":r[1],"demo":vtuple,"qc":r[-8:]})
    book.close()
    assert len(rows)==len({r["id"] for r in rows})==227
    return rows


def raw_pair(path, first, second):
    with ZipFile(path) as zipped:
        x=ET.fromstring(zipped.read("xl/worksheets/sheet2.xml"))
    cells={c.get("r"):c for c in x.iter(XML+"c")}
    def filed(c):
        node=cells[c]
        assert node.find(XML+"f") is None
        return node.get("t","n"),node.findtext(XML+"v")
    return sum(filed(f"{column}{first}")==filed(f"{column}{second}") for column in "DEFG")


def duplicates(rows, table):
    hist=Counter()
    hsub=Counter()
    matches=[]
    external=[r for r in rows if r["cohort"]=="independent" and not r["tumor"]]
    valid=sum(None not in r["demo"] for r in rows)
    for a,b in combinations(rows,2):
        n=sum(u is not None and v is not None and u==v for u,v in zip(a["demo"],b["demo"]))
        hist[n]+=1
        if a in external and b in external:hsub[n]+=1
        if n<4:continue
        assert a["id"]!=b["id"] and a["sheet"]==b["sheet"]==CLIN_NO_TUMOR
        assert a["label"]==b["label"]=="Benign" and a["cohort"]==b["cohort"]=="independent"
        assert all(number(v) is not None for v in a["qc"]+b["qc"])
        matches.append({"sheet":CLIN_NO_TUMOR,"source_row_numbers":[a["row"],b["row"]],
                        "different_sample_titles":True,"exact_clinical_fields":n,
                        "OOXML_raw_value_fields_identical":raw_pair(table,a["row"],b["row"]),
                        "distinct_sequencing_QC_fields":sum(x!=y for x,y in zip(a["qc"],b["qc"])),
                        "volume_entries_with_three_numeric_dimensions":2})
    assert [(p["source_row_numbers"],p["OOXML_raw_value_fields_identical"],p["distinct_sequencing_QC_fields"]) for p in matches]==[([87,108],4,8),([94,107],4,8)]
    assert hist[4]==2 and hist[3]==0 and sum(hist.values())==25651
    return {"all_urine_sample_records":len(rows),"unique_urine_sample_titles":len(rows),
            "total_unordered_pairs":comb(len(rows),2),"exact_field_count_histogram_all_available_pairs":dict(sorted(hist.items())),
            "complete_four_field_records":valid,"unordered_complete_record_pairs":comb(valid,2),
            "independent_benign_records":len(external),"independent_benign_pairs":comb(len(external),2),
            "independent_benign_complete_four_field_records":sum(None not in r["demo"] for r in external),
            "exact_field_count_histogram_independent_benign_pairs":dict(sorted(hsub.items())),
            "matches":matches}


def rs(n,d):
    return n/d


def wilson(k,n,z=1.959963984540054):
    p=k/n; denom=1+z*z/n; center=(p+z*z/(2*n))/denom
    h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/denom
    return [center-h,center+h]


def metrics(tn, fp, tp, fn):
    return {"sensitivity":rs(tp,tp+fn),"specificity":rs(tn,tn+fp),"accuracy":rs(tn+tp,tn+fp+tp+fn)}


def photo(p, cfg):
    d=fitz.open(p)
    page=d[cfg["page"]-1]
    assert cfg["xref"] in [x[0] for x in page.get_images(full=True)]
    image=d.extract_image(cfg["xref"])["image"]
    assert sha256(image).hexdigest()==cfg["sha256"]
    rgb=np.asarray(Image.open(BytesIO(image)).convert("RGB")).astype(np.int16)
    assert list(rgb.shape)==[1178,2219,3]
    r,g,b=np.moveaxis(rgb,-1,0)
    red=(r>210)&(r-g>38)&(r-b>37)&(abs(g-b)<12)
    green=(g>160)&(g-r>18)&(b-r>12)&(g>b+4)
    bands={}
    for k,(x0,x1) in cfg["read_columns"].items():
        colors=[]
        for color in (green,red):
            hit=np.flatnonzero(color[70:515,x0:x1].sum(axis=1)>=(x1-x0)*.6)+70
            colors.append([int(hit[0]),int(hit[-1])])
        g0,g1=colors[0]; r0,r1=colors[1]
        assert g0<g1<r0<=r1 and r0-g1<=3
        gheight=g1-g0+1; rheight=r1-r0+1
        z=rheight/(gheight+rheight)
        bands[k]={"x_pixel_half_open":[x0,x1],"top_green_pixel_rows":colors[0],
                  "bottom_red_pixel_rows":colors[1],
                  "red_fraction_height":z,
                  "red_fraction_if_color_boundary_moves_by_two_rows":[(rheight-2)/(gheight+rheight),
                                                                   (rheight+2)/(gheight+rheight)]}
    return bands


def clinical_bars(cfg, p):
    photo_bands=photo(p,cfg["supplement_fig_S6b_raster"])
    items=[]
    for name, raw in cfg["figure_transcriptions"]["S6b_counts_tn_fp_tp_fn"].items():
        rates=metrics(*raw)
        px=photo_bands[name]
        printed=cfg["figure_transcriptions"]["S6a_Fig1mn_percent_sens_spec_acc"][name]
        items.append({"method":name,"S6b_text_counts_tn_fp_tp_fn":raw,
                      "S6b_text_counts_metrics":rates,
                      "S6a_Fig1mn_printed_percent_sensitivity_specificity_accuracy":printed,
                      "S6b_cancer_bar_geometry":px})
        if name!="PSAD":assert abs(rates["sensitivity"]-px["red_fraction_height"])<.01
    d=next(r for r in items if r["method"]=="PSAD")
    raw=d["S6b_text_counts_tn_fp_tp_fn"]
    lo,hi=d["S6b_cancer_bar_geometry"]["red_fraction_if_color_boundary_moves_by_two_rows"]
    n=raw[-2]+raw[-1]
    candidates=[i for i in range(n+1) if lo<=i/n<=hi]
    assert candidates==[20] and raw==[12,6,17,11]
    inferred=metrics(raw[0],raw[1],candidates[0],n-candidates[0])
    assert round(inferred["sensitivity"]*100)==71 and round(inferred["accuracy"]*100)==70
    return {"comparative_metrics":items,"PSAD_integer_TP_compatible_with_drawn_height_using_28_cancer_records":candidates,
            "PSAD_example_counts_tn_fp_tp_fn":[12,6,20,8],"PSAD_example_metrics":inferred}


def doubled_wins(p,n):
    return sum(2 if x>y else 1 if x==y else 0 for x,y in product(p,n))


def staged_clinical(rows,cfg):
    out={"dataset_counts":dict(sorted(Counter(f"{r['cohort']}/{r['label']}" for r in rows).items()))}
    val=[(r["tumor"],r["demo"]) for r in rows if r["cohort"]=="validation"]
    metrics={}
    for sub in ("all", "PSA_grey_2_to_10_inclusive"):
        for label in ("tPSA","negative_fPSA_divided_by_tPSA"):
            pos=[]; neg=[]
            for iscase,(_,t,f,_) in val:
                if t is None:continue
                if sub!="all" and not Decimal(2)<=t<=Decimal(10):continue
                if label!="tPSA" and (not t or f is None):continue
                (pos if iscase else neg).append(t if label=="tPSA" else -f/t)
            uq=doubled_wins(pos,neg)
            pairs=len(pos)*len(neg)
            ties=sum(x==y for x,y in product(pos,neg))
            r={"tumor":len(pos),"benign":len(neg),"doubled_mann_whitney_U":uq,"tied_cross_class_pairs":ties,
               "rank_auc":uq/(2*pairs),"range_over_all_resolutions_of_displayed_ties":[(uq-ties)/(2*pairs),(uq+ties)/(2*pairs)]}
            if label=="tPSA":
                r["threshold_4_tn_fp_tp_fn"]=[sum(x<=4 for x in neg),sum(x>4 for x in neg),
                                              sum(x>4 for x in pos),sum(x<=4 for x in pos)]
            metrics[f"{sub}/{label}"]=r
    out["workbook_ordinary_rank_comparators"]=metrics
    gray=metrics["PSA_grey_2_to_10_inclusive/tPSA"]
    assert [gray["tumor"],gray["benign"],gray["doubled_mann_whitney_U"]]==[17,19,434]
    assert gray["threshold_4_tn_fp_tp_fn"]==cfg["figure_transcriptions"]["S6c_grey_tPSA_tn_fp_tp_fn"]==[6,13,16,1]
    assert gray["range_over_all_resolutions_of_displayed_ties"][1]<.675
    assert round(metrics["all/tPSA"]["rank_auc"],2)==.71
    assert round(metrics["all/negative_fPSA_divided_by_tPSA"]["rank_auc"],2)==.75
    return out


def external_summary(cfg):
    tn,fp,tp,fn=cfg["figure_transcriptions"]["S4d_external_D_tn_fp_tp_fn"]
    assert [tn,fp,tp,fn]==[22,2,23,9]
    n,p=tn+fp,tp+fn
    z=1.959963984540054
    return {"printed_counts_tn_fp_tp_fn":[tn,fp,tp,fn],"replayed_metrics":metrics(tn,fp,tp,fn),
            "planned_minimum_by_0_1_normal_approx":[int(np.ceil(z*z*.85*.15/.1**2)),int(np.ceil(z*z*.9*.1/.1**2))],
            "evaluation_full_independent_tumor_benign":[p,n],
            "usual_Wilson_95pc":{"sensitivity":wilson(tp,p),"specificity":wilson(tn,n)},
            "if_two_pairs_are_repeat_people_and_one_sample_per_pair_is_retained":{
                "benign_groups":n-2, "possible_specificity":[k/(n-2) for k in range(tn-2,tn+1)],
                "possible_accuracy":[(tp+k)/(p+n-2) for k in range(tn-2,tn+1)]}}


def main():
    a=argparse.ArgumentParser()
    a.add_argument("--cache",type=Path,default=HERE/"cache")
    a.add_argument("--offline",action="store_true")
    a=a.parse_args()
    cfg=json.loads((HERE/"sources.json").read_text())
    p=inputs(cfg,a.cache,a.offline)
    x=ET.parse(p["article_xml"])
    assert cfg["doi"] in {z.text for z in x.iter("article-id")}
    rows=all_clinical(p["supplement_table_S2"])
    du=duplicates(rows,p["supplement_table_S2"])
    print(json.dumps({"doi":cfg["doi"],"published_comparator_figures":clinical_bars(cfg,p["supplement_pdf"]),
                      "strict_clinical_fingerprints":du,"external_validation":external_summary(cfg),
                      "clinical_workbook_rank_replay":staged_clinical(rows,cfg)},indent=2))


if __name__=="__main__":
    main()
