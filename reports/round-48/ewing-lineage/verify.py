#!/usr/bin/env python3
"""Ewing sarcoma dataset lineage; publish aggregates, never patient rows."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
import argparse
import csv
import gzip
import json
import re
import subprocess

import numpy as np
from PIL import Image

BASE=Path(__file__).resolve().parent

def get(p,u,offline=False):
    if p.exists():
        return
    if offline:
        raise FileNotFoundError(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    q=p.with_suffix(p.suffix+".part")
    subprocess.run(["curl","-fLsS","--max-time","65","--retry","3","--retry-delay","1",
                    u.replace("ftp:","https:",1),"-o",str(q)],check=True)
    q.replace(p)

def h_file(p, raw=False):
    h=sha256()
    with (gzip.open if raw else open)(p,"rb") as f:
        while chunk:=f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()

def read_matrix(cache,g,vals=False):
    data=defaultdict(list)
    with gzip.open(cache/(g+".matrix.gz"),"rt",newline="") as f:
        it=csv.reader(f,delimiter="\t")
        for z in it:
            if z and z[0]=="!series_matrix_table_begin":
                break
            if z and z[0].startswith("!Sample_"):
                data[z[0]].append(z[1:])
        keys=data["!Sample_geo_accession"][0]
        title=data["!Sample_title"][0]
        groups=data["!Sample_source_name_ch1"][0]
        urls=data["!Sample_supplementary_file"][0]
        rel=data.get("!Sample_relation",[[""]*len(keys)])[0]
        out=[]
        for j,(gsm,t,u,s,with_rel) in enumerate(zip(keys,title,urls,groups,rel,strict=True)):
            props={}
            for row in data["!Sample_characteristics_ch1"]:
                if len(value:=row[j].split(":",1))==2:
                    k,v=value
                    props[k.strip().lower()]=v.strip()
            out.append({"gsm":gsm,"title":t,"url":u,"source":s,"relation":with_rel,"props":props})
        if not vals:
            return out
        table_header=next(it)
        assert table_header[1:]==keys
        rows=[]
        probe=[]
        for row in it:
            if row and row[0]=="!series_matrix_table_end":
                break
            if row:
                probe.append(row[0])
                rows.append(np.fromstring("\t".join(row[1:]),sep="\t"))
    v=np.asarray(rows,dtype=float)
    assert v.shape==(len(probe),len(keys)) and np.all(np.isfinite(v))
    return out, v, probe

def rn(r):
    m=re.search(r"\bR[0-9]+\b",r["title"])
    return m.group(0) if m else ""

def area_x(r):
    t=r["title"].casefold()
    if "no evidence of disease" in t:
        return "Primary_Followup_NED"
    if "primary tumor relapse" in t:
        return "Primary_Followup_REL"
    if "metastasis tumor" in t:
        return "Metastatic_Tissue"
    raise AssertionError(t[:18])

def section_audit(c,offline):
    A, ma, pa=read_matrix(c,"GSE17618",vals=True)
    B, mb, pb=read_matrix(c,"GSE17674",vals=True)
    P, mp, pp=read_matrix(c,"GSE17679",vals=True)
    X=read_matrix(c,"GSE12102")
    assert pa==pb==pp and len(pa)==54675
    def sel(rows):
        pairs={rn(x):x for x in rows if rn(x)}
        assert len(pairs)==sum(bool(rn(x)) for x in rows)
        return pairs
    a,b,x=map(sel,[A,B,X])
    base=sorted(a.keys()&b.keys())
    cross=sorted(a.keys()&b.keys()&x.keys())
    assert (len(A),len(B),len(P),len(X))==(55,62,117,37)
    assert len(base)==len(a)==len(b)==44 and len(x)==len(cross)==37
    assert all(a[k]["props"]==b[k]["props"] for k in base)
    def idx(s):
        return {r["gsm"]:i for i,r in enumerate(s)}
    ia,ib,ip=map(idx,[A,B,P])
    assert not set(ia)&set(ib) and set(ip)==set(ia)|set(ib)
    assert set(re.findall(r"!Series_relation = SuperSeries of: (GSE\d+)", (c/"GSE17679.soft").read_text()))=={"GSE17618","GSE17674"}
    assert "profiling 30 primary tumors of patients that were classified according to event-free survival and 7 metastasis" in (c/"GSE12102.soft").read_text()
    nz_a=int(sum(np.all(ma==mp[:,[ip[r["gsm"]] for r in A]],axis=0)))
    nz_b=int(sum(np.all(mb==mp[:,[ip[r["gsm"]] for r in B]],axis=0)))
    ca=np.asarray([ia[a[k]["gsm"]] for k in base])
    cb=np.asarray([ib[b[k]["gsm"]] for k in base])
    xa,xb=ma[:,ca],mb[:,cb]
    rr=np.corrcoef(np.hstack((xa,xb)).T)[:44,44:]
    diagon=np.diag(rr)
    nond=rr[~np.eye(len(base),dtype=bool)]
    useful={**{r["gsm"]:r for r in A+B if rn(r)},**{r["gsm"]:r for r in X}}
    assert len(useful)==125
    def f(raw):
        p=c/"cel"/raw["url"].rsplit("/",1)[-1]
        get(p,raw["url"],offline)
        return raw["gsm"],h_file(p,raw=True)
    with ThreadPoolExecutor(25) as t:
        by_acc=dict(t.map(f,useful.values()))
    ha={q:by_acc[a[q]["gsm"]] for q in base}
    hb={q:by_acc[b[q]["gsm"]] for q in base}
    hx={q:by_acc[x[q]["gsm"]] for q in cross}
    matched=[q for q in cross if ha[q]==hx[q]]
    assert len(matched)==36 and all(ha[q]==hb[q] for q in base)
    assert len(set(ha.values()))==44 and len(set(hx.values()))==37
    out_all=Counter(area_x(r) for r in X)
    matched_out=Counter(area_x(x[k]) for k in matched)
    assert out_all=={"Metastatic_Tissue":7,"Primary_Followup_NED":13,"Primary_Followup_REL":17}
    assert matched_out=={"Metastatic_Tissue":7,"Primary_Followup_NED":12,"Primary_Followup_REL":17}
    assert {ha[k] for k in base if a[k]["props"]["state"]=="Metastasis"}==\
           {hx[k] for k in cross if area_x(x[k])=="Metastatic_Tissue"}
    matched_ned_ew=sum(area_x(x[k])=="Primary_Followup_NED" and a[k]["props"]["diagnosis"]=="Ewing" for k in matched)
    clin=Counter(rn(r)!="" for r in P)
    types=Counter(r["props"]["diagnosis"] for r in a.values())
    stage=Counter(r["props"]["state"] for r in a.values())
    controls=[r for r in B if not rn(r)]
    lines_count=len(A)-len(a)
    assert len(controls)==18 and lines_count==11 and clin[True]==88
    controls_rels={m[1] for r in controls if (m:=re.search(r"Reanalysis of: (GSM\d+)",r["relation"]))}
    origins={}
    for g in ("GSE6798","GSE3526"):
        ref=set(re.findall(r"!Series_sample_id = (GSM\d+)",(c/(g+".soft")).read_text()))
        origins[g]=len(ref&controls_rels)
    assert origins=={"GSE6798":13,"GSE3526":5}
    d55,d56,d57=(read_matrix(c,g) for g in ("GSE63155","GSE63156","GSE63157"))
    z55,z56,z57=map(idx,[d55,d56,d57])
    assert not set(z55)&set(z56) and set(z57)==set(z55)|set(z56) and len(z57)==85
    result={
      "GSE17618_counts_tumor_celllines":[len(a),lines_count],
      "GSE17674_counts_tumor_normal":[len(b),len(controls)],
      "GSE17679_counts_clinical_celllines_normal":[clin[True],lines_count,len(controls)],
      "GSE17679_distinct_clinical_original_CEL":len(set(ha.values())),
      "A_vs_B_matched_original_CEL":44,
      "A_vs_B_off_pair_exact":[sum(ha[i]==hb[j] for i in base for j in base if i!=j),len(base)*(len(base)-1)],
      "Cui_claimed_validation_GSM_overlapping_training":len(set(ib)&set(ip)),
      "A_and_B_parent_expression_columns_identical":[nz_a,nz_b],
      "probes_in_each_matrix":len(pa),
      "A_B_same_raw_independently_normalized_published_values_fraction_different":float(np.mean(xa!=xb)),
      "A_B_expression_correlation_matched_min_median_max":[float(np.min(diagon)),float(np.median(diagon)),float(np.max(diagon))],
      "A_B_expression_correlation_nonmatched_min_median_max":[float(np.min(nond)),float(np.median(nond)),float(np.max(nond))],
      "A_B_best_offdiagonal_or_diagonal_agreement":[int(sum(np.argmax(rr,axis=1)==np.arange(len(base)))),
                                               int(sum(np.argmax(rr,axis=0)==np.arange(len(base))))],
      "original_diagnosis_within_one_44":types,"original_state_within_one_44":stage,
      "original_status_within_one_44":Counter(r["props"]["status"] for r in a.values()),
      "GSE12102_state_and_outcome_records":out_all,"GSE12102_full_CEL_overlapping_with_A_and_B":matched_out,
      "GSE12102_same_public_code_cross_archives_but_different_CEL":len(cross)-len(matched),
      "GSE12102_wrong_pair_against_A_equal":[sum(hx[i]==ha[j] for i in cross for j in base if i!=j),37*43],
      "GSE12102_NED_clinical_Ewing_and_full_CEL_also_in_A_B":matched_ned_ew,
      "normals_source_GEO_series":origins,
      "NEU1_published_87_if_drawn_from_the_88_clinical_GSM": {
            "minimum_shared_clinical_GSM_with_B":43,"shared_parent_original_clinical_CEL":44,
            "shared_normal_GSM_if_all_normal_used":18},
      "COG_two_children_disjoint_GSM_control":{
            "child_records":[len(z55),len(z56)],"parent_records":len(z57),"GSM_child_intersection":0}}
    return result

def info_pdf(c,name):
    return " ".join(subprocess.check_output(["pdftotext","-layout",str(c/name),"-"],text=True).split())

def pub(c):
    cui=info_pdf(c,"cui.pdf")
    assert "GSE17679 (n = 99) was used as an independent external" in cui
    assert "Figure 8." in cui and "curves for six biomarkers in the validation dataset" in cui
    assert "ROC curves for ITGAE (0.953)" in cui and "ITGB7 (0.974)" in cui
    deng=info_pdf(c,"deng.pdf").replace("‑","-")
    assert deng.count("adjacent non-cancerous")>=2 and "tissues from the patients." in deng
    assert "seven independent gene expression series were identified" in info_pdf(c,"life2026.pdf")
    meta=info_pdf(c,"meta2019.pdf")
    assert "GSE17618 and GSE12102" in meta and "298" in meta and "428" in meta
    sr=ET.parse(c/"life2026.xml")
    table=next(t for t in sr.findall(".//table") if "GSE12102" in "".join(t.itertext()))
    collected={}
    for row in table.findall(".//tr"):
        cells=[" ".join("".join(t.itertext()).split()) for t in list(row)]
        if len(cells)>=3 and (q:=re.search(r"GSE\d+",cells[0])):
            met=int(re.search(r"\d+",cells[1])[0]); pri=int(re.search(r"\d+",cells[2])[0])
            collected[q[0]]={"metastatic":met,"primary":pri}
    assert len(collected)==7 and sum(v["metastatic"] for v in collected.values())==37
    assert sum(v["primary"] for v in collected.values())==82
    assert collected["GSE12102"]=={"metastatic":7,"primary":13}
    assert "ES relapse tumor samples" in " ".join(table.itertext())
    triple_sum=sum(collected[g]["metastatic"] for g in ("GSE12102","GSE17618","GSE17674"))
    assert triple_sum==15
    n=ET.parse(c/"neu1-pubmed.xml")
    texts=["".join(t.itertext()) for t in n.findall(".//AbstractText")]
    assert any("44 ES tissues and 18 normal tissues" in x and "87 ES tissues and 18 normal tissues" in x for x in texts)
    return {"Life_table1_published_counts":collected,
            "Life_three_shared_sources_metastatic_record_occurrences":triple_sum,
            "Life_three_shared_sources_metastatic_unique_complete_CEL_upper_bound":7,
            "Life_seven_series_metastatic_unique_CEL_upper_bound":29,
            "Cui_figure8_AUC_ITGAE_ITGB7":[0.953,0.974],
            "Li_2019_figure1_native_wh":list(Image.open(c/"meta2019-F1.jpg").size)}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",default=Path("cache"),type=Path)
    p.add_argument("--out",default=Path("results.json"),type=Path)
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    ls=json.loads((BASE/"sources.json").read_text())["files"]
    def v(kv):
        n,m=kv
        f=a.cache/n
        get(f,m["url"],a.offline)
        assert h_file(f)==m["sha256"],f"public source file version changed: {n}"
    with ThreadPoolExecutor(15) as pool:list(pool.map(v,ls.items()))
    output={"published_cross_checks":pub(a.cache),"archive_CEL_and_processed":section_audit(a.cache,a.offline)}
    a.out.write_text(json.dumps(output,indent=2,sort_keys=True,ensure_ascii=False)+"\n")
if __name__=="__main__":
    main()
