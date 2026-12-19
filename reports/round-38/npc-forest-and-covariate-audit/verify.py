#!/usr/bin/env python3
"""Reproduce the published NPC covariate block and forest-plot correspondences."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import subprocess
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import NormalDist
from xml.etree import ElementTree as ET
import fitz
from openpyxl import load_workbook

HOME=Path(__file__).resolve().parent
META=json.loads((HOME/"sources.json").read_text())["files"]
SITES=("All","Oral Cavity","Oropharynx","Larynx & Hypopharynx")
SIGS=("Cell cycling","Macrophage","pDC","DC1","NK cell","Plasma cell")

def raw(name, loc):
    o=META[name]
    if loc is not None:
        b=(loc/o["filename"]).read_bytes()
    else:
        req=urllib.request.Request(o["url"],headers={"User-Agent":"Scientific reproducibility audit"})
        with urllib.request.urlopen(req,timeout=90) as f: b=f.read()
    assert hashlib.sha256(b).hexdigest()==o["sha256"],name
    return b

def pdf_text(b):
    return subprocess.run(["pdftotext","-layout","-","-"],input=b,capture_output=True,check=True).stdout.decode()

def vec(b):
    d=fitz.open(stream=b,filetype="pdf")
    p=d[0]
    rows=[]
    text=p.get_text("words")
    draws=p.get_drawings()
    for o in draws:
        r=o["rect"]; es=o["items"]
        if r.x0>320 and 80<r.y0<223 and len(es)==4 and all(i[0]=="l" for i in es) and abs(r[3]-r[1])<=2:
            a,b,c=es[0][2].x,es[0][1].x,es[1][2].x
            y=es[0][1].y
            rows.append((o["seqno"],(a,b,c),y))
    rows.sort(key=lambda x:x[2])
    assert len(rows)==24
    d2=[]
    for i,(seq,x,y) in enumerate(rows):
        k=i%6
        words=[w for w in text if 320<w[0]<370 and abs(w[1]-(y-2.74))<.50]
        tag=" ".join(w[4] for w in sorted(words))
        expect={"NK cell":"NK cell","Plasma cell":"Plasma cell"}.get(SIGS[k],SIGS[k])
        assert all(s in tag for s in expect.split()), (i,tag)
        val=[w for w in text if 490<w[0]<550 and abs(w[1]-(y-2.74))<.55]
        score=" ".join(w[4] for w in sorted(val))
        if k==2:
            sq=[o for o in draws if o["width"]==.75 and len(o["items"])==1 and o["items"][0][0]=="re"
                and abs(((o["rect"].y0+o["rect"].y1)/2)-y)<.35
                and abs(o["rect"].width-2.4)<.03 and 350<o["rect"].x0<490]
            assert len(sq)==1
            square=(sq[0]["rect"].x0,sq[0]["rect"].x1)
        else:
            square=None
        d2.append({"site_label":SITES[i//6],"signature":SIGS[k],"CI_path_seqno":seq,
                   "CI_left_center_right_x_points":x,"CI_y_points":y,
                   "corresponding_printed_text":score,"square_x_left_right_if_pDC":square})
    c=Counter(x for _,x,_ in rows)
    assert sum(n*(n-1)//2 for n in c.values())==1
    l,r=d2[8],d2[20]
    assert l["corresponding_printed_text"]==r["corresponding_printed_text"]=="1.00 (0.65-1.55) 1.00"
    assert l["CI_left_center_right_x_points"]==r["CI_left_center_right_x_points"]
    assert l["square_x_left_right_if_pDC"]==r["square_x_left_right_if_pDC"]
    return {"forest_rows":d2,"total_pairwise_CI_x_comparisons":math.comb(24,2),"identical_x_triplet_pairs":1,
            "shared_pDC_rows":[l,r]}

def geo(b):
    pat=[]
    for l in gzip.decompress(b).decode().splitlines():
        if l.startswith("^SAMPLE = "):
            pat.append({})
        elif l.startswith("!Sample_characteristics_ch1 = "):
            k,v=l.split(" = ",1)[-1].split(": ",1)
            pat[-1][k]=v
    c=Counter((d["event"],d["clinical stage"]) for d in pat)
    valid=[d for d in pat if d["event"]!="N/A"]
    count=Counter(d["event"] for d in valid)
    assert len(pat)==113 and count=={"Disease progression":16,"Last follow-up":72}
    fields=set.union(*(set(p) for p in pat))
    return {"total_specimens":len(pat),"public_time_to_event_N":len(valid),
            "public_progressions":count["Disease progression"],
            "public_last_followup_censored":count["Last follow-up"],
            "public_stage_unknown_all":sum(d["clinical stage"]=="Unknown" for d in pat),
            "public_stage_unknown_in_88":sum(d["clinical stage"]=="Unknown" for d in valid),
            "public_stage_known_in_88":sum(d["clinical stage"]!="Unknown" for d in valid),
            "public_events_in_stage_known_subset":sum(d["clinical stage"]!="Unknown" and d["event"]=="Disease progression" for d in valid),
            "GEO_characteristics_keys":sorted(fields),
            "event_and_stage_counts":{" | ".join(k):v for k,v in c.items()}}

def xls(b):
    return load_workbook(io.BytesIO(b),read_only=True,data_only=True)

def atlas(phen, outcomes):
    a=csv.DictReader(io.StringIO(phen.decode()),delimiter="\t")
    whole={}
    for r in a:
        if r["sample_type"]=="Primary Tumor":
            assert r["_PATIENT"] not in whole
            whole[r["_PATIENT"]]=r
    h={k:r for k,r in whole.items() if r["anatomic_neoplasm_subdivision"] in {"Larynx","Hypopharynx"}}
    assert len(whole)==528 and len(h)==127
    w=xls(outcomes)
    linked={}
    for tab,keys in (("TCGA-CDR",("OS","DFI","PFI","DSS")),
                     ("ExtraEndpoints",("PFS","PFI.1","PFI.2"))):
        it=w[tab].values; header=next(it)
        j,p=header.index("bcr_patient_barcode"),header.index("type")
        ix={k:header.index(k) for k in keys}
        matched={r[j]:r for r in it if r[p]=="HNSC" and r[j] in h}
        assert len(matched)==len(h)
        for k,i in ix.items():
            linked[k]={case for case,r in matched.items() if r[i]==1}
    w.close()
    new={k for k,r in h.items() if r["new_tumor_event_after_initial_treatment"]=="YES"}
    dead={k for k,r in h.items() if r["vital_status"]=="DECEASED"}
    assert linked["OS"]==dead
    union=set.union(new,dead,*linked.values())
    z=NormalDist().inv_cdf(.975)
    se_max=math.log(1.555/.645)/(2*z)
    required=math.ceil(4/se_max**2)
    assert len(union)<required
    return {"Xena_HNSC_primary_tumor_unique_patients":len(whole),
            "laryngeal_and_hypopharyngeal_patient_counts":Counter(r["anatomic_neoplasm_subdivision"] for r in h.values()),
            "Xena_open_CD_archive_linked_to_NCI_CDR_for_stratum":len(h),
            "Xena_recorded_new_tumor_events":len(new),"Xena_recorded_deaths":len(dead),"Xena_any_new_event_or_death":len(new|dead),
            "TCGA_CDR_events":{k:len(v) for k,v in linked.items()},
            "union_of_all_checked_event_definitions":len(union),
            "largest_se_compatible_with_95pct_Wald_CI_rounded_0_65_1_55":round(se_max,9),
            "smallest_events_required_unweighted_binary_Efron_Breslow_Wald_model":required}

def signatures(b3,b5,b7):
    S3={}
    previous=None
    for l in pdf_text(b3).splitlines():
        m=re.match(r"^\s*(Myeloid|T cell|B cell)\s+([0-9]+)\s+(.+?)\s+[0-9,]+\s+[0-9,]+\s+[0-9,]+\s+(.*?)\s*$",l)
        if m:
            previous=m[3].strip()
            S3[previous]=m[4]
        elif l.strip() and re.match(r"^\s{40,}[^ ]",l) and previous and re.match(r"^[A-Za-z0-9.,-]+(?:, [A-Za-z0-9.,-]+)*,?$",l.strip()):
            S3[previous]+=" "+l.strip()
    all5=[l.split() for l in pdf_text(b5).splitlines()
          if len(l.split())==10 and re.match(r"^\s*[A-Z][A-Z0-9.-]+\s+",l)]
    assert len(all5)==16
    duplicates=[[i+1 for i,v in enumerate(all5[:-1]) if v[j]==all5[-1][j]] for j in range(10)]
    assert duplicates==[[15],[15],[1],[1],[1],[1],[1],[1],[1],[1]]
    a=list(xls(b7).active.values)
    a_h={}
    for j,k in enumerate(a[1]):
        if k: a_h[{"NK":"NK cell"}.get(k,k)]={r[j] for r in a[3:] if isinstance(r[j],str) and not r[j].startswith("*")}
    npc_a={k:set(re.split(r"[\s,]+",S3[k]))-{""} for k in ("Macrophage","pDC","NK cell","Plasma cell")}
    npc_a["DC1"]=set(re.split(r"[\s,]+",S3["DC1 (CLEC9A+)"]))-{""}
    npc_a["Cell cycling"]={r[i] for r in all5 for i in (6,7)}
    a_h["DC1"]=npc_a["DC1"] # disclosed reuse from the NPC list in Figure S7b, positive control.
    assert len(npc_a["Cell cycling"])==30
    return {"S5_last_gene_row_exact_repeated_cells":10,"S5_matching_earlier_row_numbers":duplicates,
            "overlap_by_marker_set":{"signature_link_%s"%s:{"NPC_genes":len(npc_a[s]),
                            "HNSCC_genes":len(a_h[s]),"shared_exact_symbols":len(npc_a[s]&a_h[s]),
                            "union":len(npc_a[s]|a_h[s]),"disclosed_reuse":s=="DC1"} for s in SIGS}}

def main(loc):
    with ThreadPoolExecutor(max_workers=6) as ex:
        b=dict(zip(META,ex.map(lambda k:raw(k,loc),META)))
    root=ET.fromstring(b["article"])
    paragraphs=["".join(o.itertext()) for o in root.findall(".//body//p")]
    assert any("pretreatment EBV DNA copy number (> 4000 vs ≤ 4000 copies/mL)" in s for s in paragraphs)
    assert any("according to the median value of the ssGSEA score" in s for s in paragraphs)
    t8=pdf_text(b["TableS8"])
    stage,dna=t8.split("Plasma EBV DNA level",1)
    read=lambda u: re.findall(r"^\s*(I-II|III-IV)\s+(\d+)\s*$",u,re.M)
    assert read(stage)==read(dna)==[("I-II","9"),("III-IV","119")]
    return {"NPC_cohort_B_TableS8":{
                "printed_stage_rows":[[k,int(v)] for k,v in read(stage)],
                "printed_EBV_DNA_rows":[[k,int(v)] for k,v in read(dna)],
                "susceptible_external_cox_rows":22,
                "paper_EBV_DNA_threshold_copies_per_mL":4000},
            "FigureS7B_forest":vec(b["FigureS7"]),
            "forest_event_information_control":atlas(b["TCGA_site"],b["TCGA_outcomes"]),
            "cohort_A_GEO_covariates":geo(b["GEO_A"]),
            "reported_cross_disease_signatures":signatures(b["TableS3"],b["TableS5"],b["TableS7"])}
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    print(json.dumps(main(p.parse_args().source_dir),sort_keys=True,indent=2))
