#!/usr/bin/env python3
"""Audit public tissue provenance and published aggregate statistics."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
from statistics import mean
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import subprocess
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from openpyxl import load_workbook
from scipy.stats import fisher_exact

BASE=Path(__file__).resolve().parent

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ensure(cache,n,e,offline):
    out=cache/n
    if not out.exists():
        if offline:
            raise FileNotFoundError(out)
        q=out.with_suffix(out.suffix+".part")
        subprocess.run(["curl","-fLsS","--max-time","70","--retry","2",e["url"],"-o",str(q)],check=True)
        q.replace(out)
    if "canonical_sorted_tsv_sha256" in e:
        rows=out.read_text().splitlines()
        canon=hashlib.sha256(("\n".join([rows[0]]+sorted(rows[1:]))+"\n").encode()).hexdigest()
        assert canon==e["canonical_sorted_tsv_sha256"], f"unexpected public rows: {n}"
    else:
        assert digest(out)==e["sha256"],f"unexpected public file version: {n}"

def matrix(cache,g):
    d=defaultdict(list)
    with gzip.open(cache/(g+".matrix.gz"),"rt",newline="") as h:
        for r in csv.reader(h,delimiter="\t"):
            if r and r[0]=="!series_matrix_table_begin":
                break
            if r and (r[0].startswith("!Sample_") or r[0]=="!Series_title"):
                d[r[0]].append(r[1:])
    return d

def pdf(cache,n):
    return subprocess.check_output(["pdftotext","-layout",str(cache/n),"-"],text=True)

def exact_rank_report(cache):
    m=matrix(cache,"GSE165341")
    g6=matrix(cache,"GSE183655")
    lanes=m["!Sample_source_name_ch1"][0]
    t=(cache/"GSE165341.soft").read_text()
    title=next(x.split(" = ",1)[1] for x in t.splitlines() if x.startswith("!Series_title"))
    assert "malignant peritoneal mesothelioma cell line" in title.lower() and len(lanes)==6
    pat=r"Meningioma (\d+)(?: Dura| BTI)? \(scRNA-seq\)"
    gids=[re.fullmatch(pat,z).group(1) for z in g6["!Sample_title"][0]]
    assert (len(gids),len(set(gids)))==(10,6)
    txt=pdf(cache,"surface.pdf")
    s2=pdf(cache,"surface-s1.pdf")
    k=" ".join(s2.split())
    assert "eight meningioma patients" in txt and "six patients, eight meningioma libraries" in txt
    all_ranks={}
    for line,l2 in zip(s2.splitlines(),s2.splitlines()[1:]):
        r=re.search(r"(GSE\d+)\s+vs\s+\d+\s+\d+\s+(\d+\.\d)\s+(\d\.\d{3})",line)
        if r:
            other=re.search(r"GSE\d+",l2)
            if other:
                all_ranks[tuple(sorted([r[1],other[0]]))]=(float(r[2]),float(r[3]))
    assert len(all_ranks)==6 and all_ranks[("GSE136661","GSE16581")]==(100.,.898)
    fig=Image.open(cache/"surfaceF3.webp")
    return {"GSE165341_accession_title":title, "GSE165341_array_count":len(lanes),
            "GSE183655_all_tissue_records":len(gids), "GSE183655_distinct_tumor_donors":len(set(gids)),
            "printed_independent_validation_pair_only":{
                 "GSE136661_vs_GSE16581":all_ranks[("GSE136661","GSE16581")]},
            "supplement_reported_pairs_with_mesothelioma_input":{
                 " | ".join(x):v for x,v in all_ranks.items() if "GSE165341" in x},
            "all_supplement_pairs":len(all_ranks), "Figure3_native_wh":list(fig.size)}

def bti(cache):
    s1=load_workbook(cache/"bti-esm2.xlsx",read_only=True,data_only=True)["samples"]
    s2=load_workbook(cache/"bti-esm3.xlsx",read_only=True,data_only=True)["Celltype"]
    rows={r[1]:r[:8] for r in list(s1.values)[2:] if r[5] in ("N","TC","BTI")}
    cell={r[0]:(r[2],sum(r[1:10])) for r in list(s2.values)[3:] if r[0] in rows}
    assert len(cell)==len(rows)==33
    local=matrix(cache,"GSE206647")
    title=local["!Sample_title"][0]
    origin=local["!Sample_source_name_ch1"][0]
    g6=matrix(cache,"GSE183655")
    g6_dura_core={x.removesuffix(" (scRNA-seq)") for x in g6["!Sample_title"][0]}
    def norm(s):
        return re.sub(r"(?<=[A-Z])0(?=\d)", "",s.upper())
    with (cache/"project-PRJNA826269.tsv").open() as f:
        ena={norm(r["sample_alias"].removeprefix("DUNN_")) for r in csv.DictReader(f,delimiter="\t")}
    C=Counter(); by_src={}; by_donor=defaultdict(lambda:[0,0]); by_region=defaultdict(lambda:[0,0])
    metastasis_cells=0; metastasis_count=0; guide=defaultdict(list)
    for ref,sample,pid,_,grade,g,_,initial_n in rows.values():
        if re.match(r"^S\d+_",ref):
            src="GSE206647"
            key=ref.split("_")[0]
            i=[i for i,x in enumerate(title) if x.startswith(key+":")]
            assert len(i)==1
            assert (g=="N" and origin[i[0]]=="Meninges") or (g=="TC" and origin[i[0]]=="Meningoma")
            if g=="TC":
                guide[str(grade)].append((int(key[1:]),initial_n))
        elif ref.startswith("Meningioma "):
            src="GSE183655"
            assert ref in g6_dura_core
        else:
            src="PRJNA826269"
            assert norm(ref) in ena
        by_src[sample]=src
        C[src,g]+=1
        nc,nt=cell[sample]
        by_donor[g,pid][0]+=nc; by_donor[g,pid][1]+=nt
        by_region[g][0]+=nc; by_region[g][1]+=nt
    # Published Ke Fig2D defines metastasis as the last two sample positions in
    # each four-tissue WHO II and III subgroup in the original sample ordering.
    # See sources.json for the primary figure. No sample/donor IDs are emitted.
    for label in ("Ⅱ","Ⅲ"):
        assert len(guide[label])==4
        stage=sorted(guide[label])[-2:]
        metastasis_count+=len(stage)
        metastasis_cells+=sum(n for _,n in stage)
    cn=Counter(origin)
    assert cn["Meninges"]==2 and cn["Meningoma"]==16 and len(title)==27
    grade_row=[r for r in local["!Sample_characteristics_ch1"] if "grade: grade III" in r][0]
    local_grade=Counter(x.removeprefix("grade: grade ") for x in grade_row if x.startswith("grade: grade "))
    assert local_grade=={"I":8,"II":4,"III":4}
    n0=sum(r[7] for r in rows.values())
    assert n0==195452==sum(n for _,n in cell.values())
    core_for_bti={ref.removesuffix(" BTI") for ref in g6_dura_core if ref.endswith(" BTI")}
    assert core_for_bti<=g6_dura_core
    published_tc_refs={r[0] for r in rows.values() if r[5]=="TC"}
    kept=[r for r in rows.values() if r[5] in ("TC","BTI")]
    source_one=np.array([by_src[r[1]]=="GSE183655" for r in kept],dtype=int)
    source_two=np.array([by_src[r[1]]=="GSE206647" for r in kept],dtype=int)
    reg=np.array([r[5]=="BTI" for r in kept],dtype=int)
    base=np.column_stack([np.ones(len(kept)),source_one,source_two])
    ranks=[int(np.linalg.matrix_rank(base)),int(np.linalg.matrix_rank(np.column_stack([base,reg])))]
    assert ranks==[3,3] and np.array_equal(source_one,reg)
    g1,g2=by_region["BTI"],by_region["TC"]; gd=by_region["N"]
    or_direct=fisher_exact([[g1[0],g1[1]-g1[0]],[g2[0],g2[1]-g2[0]]]).statistic
    other=[x+y for x,y in zip(g2,gd)]
    or_report=fisher_exact([[g1[0],g1[1]-g1[0]],[other[0],other[1]-other[0]]]).statistic
    donors=[[a/b for (grp,_),(a,b) in by_donor.items() if grp==g] for g in ["BTI","TC"]]
    x,y=donors; assert (len(x),len(y))==(2,16)
    pooled=x+y
    def statistic(ij):
        u=sum(pooled[i] for i in ij)
        return abs(u/len(x)-(sum(pooled)-u)/len(y))
    observed=statistic(range(len(x)))
    assigned=list(combinations(range(len(pooled)),len(x)))
    exceed=sum(statistic(j)>=observed-1e-12 for j in assigned)
    supports=math.prod(math.comb(sum(by_src[r[1]]==k for r in kept),
                                 sum(by_src[r[1]]==k and r[5]=="BTI" for r in kept))
                       for k in ("GSE183655","GSE206647","PRJNA826269"))
    assert supports==1 and len(core_for_bti)==2 and not core_for_bti&published_tc_refs
    return {"specimens_by_source_table_S1":{
                src:{g:C[src,g] for g in ("N","BTI","TC")} for src in ("GSE183655","GSE206647","PRJNA826269")},
            "all_specimens":len(rows),"all_donors":len({r[2] for r in rows.values()}),"all_cells":n0,
            "BTI_available_same_donor_TC_GEO":len(core_for_bti),
            "BTI_same_donor_TC_in_published_subset":len(core_for_bti&published_tc_refs),
            "rank_source_only_then_with_region":ranks,
            "number_of_source_preserving_label_assignments_including_observed":supports,
            "TC_specimens_labeled_metastasis_in_Ke_Fig2D":metastasis_count,
            "cells_from_those_TC_specimens":metastasis_cells,
            "cMGC_then_total_by_published_region":dict(by_region),
            "BTI_vs_TC_cell_pooled_OR":float(or_direct), "BTI_vs_all_others_cell_pooled_OR":float(or_report),
            "donor_unweighted_mean_cMGC_fractions_BTI_TC":[mean(x),mean(y)],
            "donor_cMGC_fraction_range_BTI_TC":[[min(x),max(x)],[min(y),max(y)]],
            "unrestricted_donor_reallocation_demo_exceed_over_all":[exceed,len(assigned)],
            "GSE206647_clinical_count_normal_tumor":[cn["Meninges"],cn["Meningoma"]],
            "GSE206647_separate_cell_line_records":len(title)-cn["Meninges"]-cn["Meningoma"],
            "GSE206647_clinical_tumor_grades":local_grade}

def citations(cache):
    full=" ".join(pdf(cache,"consensus.pdf").split())
    assert "Based on the results from 232" in full and re.search(r"232.{0,66}meningioma studies",full)
    d=ET.parse(cache/"katz-and-16263.xml").getroot()
    for art in d.findall("PubmedArticle"):
        if art.findtext(".//MedlineCitation/PMID")=="29627952":
            text=" ".join(art.itertext())
            assert "232 meningiomas from 232 patients" in text
    c=ET.parse(cache/"bmc.xml").getroot()
    p=["".join(x.itertext()) for x in c.findall(".//p")]
    assert any("18 meningioma samples, 2 normal meninges" in x for x in p)
    return {"CMJ_English_cited_count_and_unit":[232,"meningioma studies"],
            "Katz_verified_patient_tumor":[232,232],"BMC_source_wording_tumor_normal":[18,2]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=Path("cache"))
    p.add_argument("--out",type=Path,default=Path("results.json"))
    p.add_argument("--offline",action="store_true")
    a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    spec=json.loads((BASE/"sources.json").read_text())["files"]
    with ThreadPoolExecutor(14) as pool:
        list(pool.map(lambda it:ensure(a.cache,*it,a.offline),spec.items()))
    out={"Huang_BTI":bti(a.cache),"citations":citations(a.cache),
         "Sanker_2026":exact_rank_report(a.cache)}
    a.out.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
if __name__=="__main__":
    main()
