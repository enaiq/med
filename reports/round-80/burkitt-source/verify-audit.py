#!/usr/bin/env python3
"""Xu 2023 Burkitt series, public probe sensitivity and endpoint audit (aggregates only)."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
from math import erfc, isfinite, sqrt
from pathlib import Path
import re
from statistics import mean, median, stdev
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"
PM = "https://pmc-oa-opendata.s3.amazonaws.com"
PM1 = PM + "/PMC10631346.1/"
SOURCES = {
    "GSE4475.matrix.gz": FTP + "/series/GSE4nnn/GSE4475/matrix/GSE4475_series_matrix.txt.gz",
    "GSE69051.matrix.gz": FTP + "/series/GSE69nnn/GSE69051/matrix/GSE69051_series_matrix.txt.gz",
    "GPL14951.soft": GEO+"?acc=GPL14951&targ=self&form=text&view=full",
    "PMC10631346.1.xml": PM1+"PMC10631346.1.xml",
    "WJCO-14-357-g001.jpg": PM1+"WJCO-14-357-g001.jpg",
    "WJCO-14-357-g007.jpg": PM1+"WJCO-14-357-g007.jpg",
    "WJCO-14-357-g008.jpg": PM1+"WJCO-14-357-g008.jpg",
    "PMC13575530.1.xml": PM+"/PMC13575530.1/PMC13575530.1.xml",
}
P_PRINTED = dict(zip(
    ("SRC","TLR4","CD40","STAT3","SELL","CXCL10","IL2RA","IL10RA","CCR7","FCGR2B"),
    (".79",".45",".32",".64",".58",".029",".0066",".4",".9",".43")))
# Independent manual transcription of the Figure 1 accession labels, sorted, UTF-8,
# one per line, final LF. Only the complete set's fingerprint is retained.
FIG1_TRANSCRIBED_SHA = "8ff18d98ec059cc2e452a3a2a96292357f55731624e90c20f3d16c974ab3f980"

def set_fingerprint(x):
    return sha256(("\n".join(sorted(x))+"\n").encode()).hexdigest()

def matrix(blob, wanted=()):
    datasets, char, probes = {}, [], {}
    f = TextIOWrapper(gzip.GzipFile(fileobj=BytesIO(blob)),encoding="utf-8")
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith(("!Sample_characteristics_ch1","!Sample_title","!Sample_geo_accession")):
            k,*vs = next(csv.reader([line],delimiter="\t"))
            if k == "!Sample_characteristics_ch1":
                char.append(vs)
            else:
                datasets[k] = vs
    if wanted:
        for line in f:
            pid=line.partition("\t")[0].strip('"')
            if pid in wanted:
                key,*raw=next(csv.reader([line],delimiter="\t"))
                assert key==pid and key not in probes
                probes[key]=[float(s) for s in raw]
        assert set(probes)==set(wanted)
    f.close()
    meta = []
    for i,(gsm,title) in enumerate(zip(datasets["!Sample_geo_accession"],datasets["!Sample_title"])):
        d={"gsm":gsm,"title":title}
        for row in char:
            k,sep,v=row[i].partition(":")
            if sep:
                d[k.strip().lower()]=v.strip()
        meta.append(d)
    return meta, probes

def platform(blob):
    out=defaultdict(list)
    for line in TextIOWrapper(BytesIO(blob),encoding="utf-8",errors="replace"):
        if line.startswith("ILMN_"):
            col=line.rstrip("\r\n").split("\t")
            if len(col)>12 and col[11] in P_PRINTED:
                # Internal and annotated gene symbol agree on the chosen rows.
                assert col[5]==col[11]
                out[col[11]].append(col[0])
    return dict(out)

def xx(x):
    return round(x,10)
def lr(t,e,g):
    oe=var=0.
    for s in sorted(set(t[i] for i in range(len(t)) if e[i])):
        risk=[i for i in range(len(t)) if t[i]>=s]
        death=[i for i in risk if t[i]==s and e[i]]
        nn, dd = len(risk),len(death)
        if nn<=1:
            continue
        hi=sum(g[i] for i in risk)
        oe+=sum(g[i] for i in death)-dd*hi/nn
        var+=dd*hi*(nn-hi)*(nn-dd)/(nn*nn*(nn-1))
    return erfc(abs(oe)/sqrt(2*var)) if var else 1.

def bh(d):
    o=sorted(d,key=d.get)
    m=len(o)
    values={}
    least=1.
    for i in range(m,0,-1):
        k=o[i-1]
        least=min(least,d[k]*m/i)
        values[k]=xx(least)
    return values

def holm(d):
    o=sorted(d,key=d.get)
    m=len(o)
    values={}
    largest=0.
    for i,k in enumerate(o):
        largest=max(largest,d[k]*(m-i))
        values[k]=xx(min(1.,largest))
    return values

def printed_fit(p,s):
    val=Decimal(s)
    return Decimal(str(p)).quantize(Decimal(1).scaleb(val.as_tuple().exponent),rounding=ROUND_HALF_UP)==val

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--inputs",type=Path,help="optional directory of source copies")
    ap.add_argument("--offline",action="store_true")
    ap.add_argument("--figure1-transcript",type=Path,help="optional fresh manual OCR transcription; accession keys stay local")
    args=ap.parse_args()
    def fetch(name,url):
        f=args.inputs/name if args.inputs else None
        if f and f.is_file():return f.read_bytes()
        if args.offline:raise FileNotFoundError(name)
        r=Request(url,headers={"User-Agent":"Academic public metadata audit/1.0"})
        with urlopen(r,timeout=120) as res:
            return res.read()
    allb={name:fetch(name,u) for name,u in SOURCES.items()}
    co,_=matrix(allb["GSE4475.matrix.gz"])
    phy={"BL","atypical BL"}
    morph=[v for v in co if v["morphologic.diagnosis"] in phy]
    marker=set_fingerprint({v["gsm"] for v in morph})
    assert marker==FIG1_TRANSCRIBED_SHA
    if args.figure1_transcript:
        k=re.findall(r"GSM[0-9]+",args.figure1_transcript.read_text())
        assert len(k)==36 and len(set(k))==36 and set_fingerprint(set(k))==marker
    mbl_cl=Counter(v["molecular.diagnosis"] for v in morph)
    source_mbl=sum(v["molecular.diagnosis"]=="mBL" for v in co)
    ann=platform(allb["GPL14951.soft"])
    assert set(ann)==set(P_PRINTED)
    d,e=matrix(allb["GSE69051.matrix.gz"],{i for k in ann.values() for i in k})
    path=[i for i,r in enumerate(d) if r["clinic.diagnosis"].lower().startswith("burkitt lymphoma")]
    class_bl=[i for i,r in enumerate(d) if r["bdc.class"]=="BL"]
    assert sorted(set(r.get("follow.up.status","") for r in d))==["","0","1"]
    times=[float(r.get("follow.up.years","nan")) for r in d]
    event=[int(r["follow.up.status"]) if "follow.up.status" in r else None for r in d]
    valid=[i for i in path if event[i] is not None and isfinite(times[i])]
    nonneg=[i for i in valid if times[i]>=0]
    neg=[i for i in valid if times[i]<0]
    assert len(path)==77 and len(valid)==61 and sum(event[i] for i in valid)==19
    cross={
      "clinical_BL_archive_records":len(path),
      "classifier_BL_archive_records":len(class_bl),
      "intersection":len(set(path)&set(class_bl)),
      "numeric_time_and_binary_status":len(valid),
      "numeric_nonnegative_time_and_binary_status":len(nonneg),
      "incomplete_time_or_event":len(path)-len(valid),
      "numeric_time_event_negative":len(neg),
      "event_status_1_among_negative":sum(event[i] for i in neg),
      "negative_times_years_distinct":sorted(set(times[i] for i in neg)),
      "all_readable_endpoint_events":sum(event[i] for i in valid),
      "nonnegative_only_events":sum(event[i] for i in nonneg),
      "max_time_years_in_readable":max(times[i] for i in valid)}
    def one(v,pool,mode,precut_scope):
        indices = [i for i in pool if event[i] is not None and isfinite(times[i])]
        cutoff_ids=pool if precut_scope=="all_selected_labels" else indices
        if mode=="remove_negative":
            indices=[i for i in indices if times[i]>=0]
            if precut_scope!="all_selected_labels":
                cutoff_ids=indices
        th=median(v[i] for i in cutoff_ids)
        t=[max(0.,times[i]) if mode=="clamp_negative_to_zero" else times[i] for i in indices]
        es=[event[i] for i in indices]
        gs=[v[i]>th for i in indices]
        high=sum(gs)
        return {"p":xx(lr(t,es,gs)),"n":len(indices),"high":high,"low":len(indices)-high,
                "events_high":sum(f and g for f,g in zip(es,gs)),"events_low":sum(f and not g for f,g in zip(es,gs))}
    out={}
    matched={}
    for gene, pp in ann.items():
        for p in pp:
            v=e[p]; prox=one(v,path,"clamp_negative_to_zero","all_selected_labels")
            out.setdefault(gene,{})[p]=prox
        q=[k for k,v in out[gene].items() if printed_fit(v["p"],P_PRINTED[gene])]
        assert len(q)==1, (gene,q)
        matched[gene]=q[0]
    resolution={}
    for gene, probe in matched.items():
        v=e[probe]
        resolution[gene]={
            "original_p_printed":P_PRINTED[gene],"matching_probe":probe,
            "negative_clamp_to_zero":out[gene][probe],
            "retain_negative":one(v,path,"retain_negative","all_selected_labels"),
            "remove_negative_fixed_cutoff":one(v,path,"remove_negative","all_selected_labels"),
            "take_median_from_endpoint_complete_61":one(v,path,"clamp_negative_to_zero","endpoint_complete")}
    p0={k:float(v) for k,v in P_PRINTED.items()}
    assert sum(printed_fit(v["retain_negative"]["p"],P_PRINTED[g]) for g,v in resolution.items())==8
    assert sum(printed_fit(v["remove_negative_fixed_cutoff"]["p"],P_PRINTED[g]) for g,v in resolution.items())==1
    s=ET.fromstring(allb["PMC10631346.1.xml"]).find("body")
    body=" ".join(" ".join("".join(p.itertext()).split()) for p in s.iter("p"))
    for phrase in ("36 BL samples","77 BL samples","50th percentile","0.029","0.0066"):
        assert phrase in body
    cn=ET.fromstring(allb["PMC13575530.1.xml"])
    guideline=cn.find("body")
    ref10=next(r for r in cn.iter("ref") if r.get("id")=="b10")
    ref10_text=" ".join("".join(ref10.itertext()).split())
    assert "10.1016/S2352-3026(24)00351-X" in ref10_text and "2025" in ref10_text
    assert any("尚无指南" in "".join(p.itertext()) for p in cn.find("front").iter("p"))
    assert any("尚无指南" in "".join(p.itertext()) for p in guideline.iter("p"))
    assert any("2025年7月16日" in "".join(p.itertext()) for p in guideline.iter("p"))
    assert any("脑脊液" in "".join(p.itertext()) and any(x.get("rid")=="b10" for x in p.iter("xref"))
               for p in guideline.iter("p"))
    gline=next("".join(p.itertext()) for p in guideline.iter("p") if "457例" in "".join(p.itertext()))
    for phrase in ("633例","LDH>3倍","92％、72％和53％","96％、76％和59％"):
        assert phrase in gline
    amean=[mean(v) for v in zip(*(e[x] for x in ann["IL2RA"]))]
    return {
       "gse4475":{"matrix_n":len(co),"figure_1_n":len(morph),"figure_1_manual_set_sha256":marker,
          "figure_1_morphology":dict(Counter(p["morphologic.diagnosis"] for p in morph)),
          "figure_1_molecular":dict(mbl_cl),"source_total_mBL":source_mbl,
          "source_mBL_excluded_from_figure":source_mbl-mbl_cl["mBL"]},
       "endpoint_counts_gse69051":cross,
       "figure_8b_original_printed":{"n":61,"d":19,"variables":3,"resampling_B":1000},
       "probe_candidates":ann,
       "figure7_reproduction_by_gene":resolution,
       "all_probes_pathology_clamp_fixed_median":out,
       "IL2RA_mean_of_two_probes":one(amean,path,"clamp_negative_to_zero","all_selected_labels"),
       "printed_figure7_multiple_testing":{"BH":bh(p0),"Holm":holm(p0)},
       "cn_heme_positive_control":{
          "doi":"10.3760/cma.j.cn121090-20260410-00186","derivation_n":633,"external_validation_n":457,
          "reported_3y_derivation_PFS_percent":[92,72,53],"reported_3y_derivation_OS_percent":[96,76,59],
          "primary_doi":"10.1200/JCO.20.03288"},
       "cn_heme_older_guideline_link":{
           "reference_number":10,"reference_publication_issue":"2025-02",
           "reference_doi":"10.1016/S2352-3026(24)00351-X","domestic_review_search_cutoff":"2025-07-16",
           "domestic_explicit_general_gap_in_abstract_and_intro":True,
           "paragraph_using_reference_10":"脑脊液检查",
           "prior_caca_guideline_doi":"10.1007/s44178-023-00063-8","prior_caca_guideline_section":"5.6"},
       "source_sha256":{k:sha256(v).hexdigest() for k,v in allb.items()}}

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,indent=2,sort_keys=True))
