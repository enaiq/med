#!/usr/bin/env python3
"""Rebuild the GBM spatial/cell dataset audit. Files: ~385 MB, no raw reads.
Requires Python 3.10+, curl, pandas, openpyxl, numpy, scipy, PyMuPDF,
and opencv-python-headless for the optional morphology check.
python verify.py --cache ./source-cache --output ./results.local.json
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
from xml.etree import ElementTree as ET
import fitz
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy import stats

O = "https://pmc-oa-opendata.s3.amazonaws.com/"
F = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
G = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
V = "https://glioblastoma.alleninstitute.org/api/v2/gbm/rna_seq_samples_details.csv"
P = {
    "OPN-NLMversion.pdf": O+"PMC12857759.1/PMC12857759.1.pdf",
    "fig-0007-003.jpg": O+"PMC12857759.1/cancomm.0007.fig.003.jpg",
    "SLC-NLMversion.pdf": O+"PMC13778286.1/PMC13778286.1.pdf",
    "fig-0066-002.webp": O+"PMC13778286.1/cancomm.0066.fig.002.webp",
    "MARCO.xml": O+"PMC8136167.1/PMC8136167.1.xml",
    "MARCO.pdf": O+"PMC8136167.1/PMC8136167.1.pdf",
    "MARCO-table-S1.xlsx": O+"PMC8136167.1/13073_2021_906_MOESM1_ESM.xlsx",
    "Ivy-sample-info.csv": V,
    "GEO-Ivy-columns.xlsx": F+"GSE107nnn/GSE107559/suppl/GSE107559_ivygap_columns-samples.xlsx",
    "GEO-Ivy-fpkm.csv.gz": F+"GSE107nnn/GSE107559/suppl/GSE107559_ivygap_fpkm_table.csv.gz",
    "GEO-Ivy-genes.csv.gz": F+"GSE107nnn/GSE107559/suppl/GSE107559_ivygap_rows-genes.csv.gz",
    "GEO-GSE141383.tar": F+"GSE141nnn/GSE141383/suppl/GSE141383_RAW.tar",
    "GEO-GSE117891-cells.xlsx": F+"GSE117nnn/GSE117891/suppl/GSE117891_Sample_barcode_cell_information.xlsx",
    "Pai-spatial-GSE286413.tar": F+"GSE286nnn/GSE286413/suppl/GSE286413_RAW.tar",
    **{k+".soft": G+k+"&targ=self&form=text&view=full" for k in ("GSE107559","GSE117891","GSE141383","GSE286413")},
}
arg=argparse.ArgumentParser()
arg.add_argument("--cache",type=Path,required=True)
arg.add_argument("--output",type=Path,required=True)
arg.add_argument("--offline",action="store_true")
arg.add_argument("--skip-morphology",action="store_true")
args=arg.parse_args(); args.cache.mkdir(parents=True,exist_ok=True)
def asset(q):
    n,u=q;p=args.cache/n
    if not p.is_file() or p.stat().st_size==0:
        if args.offline:raise FileNotFoundError(p)
        t=p.with_suffix(p.suffix+".part")
        subprocess.run(["curl","-fLsS","--retry","2","--max-time","170",u,"-o",str(t)],check=True)
        t.replace(p)
    return n,p
with ThreadPoolExecutor(5) as d:
    px=dict(d.map(asset,P.items()))
def hfile(p):
    with p.open("rb") as f:
        s=hashlib.sha256()
        for b in iter(lambda:f.read(2**20),b""):s.update(b)
        return s.hexdigest()
def sha(x):return hashlib.sha256(x).hexdigest()
out={"public_sources":{n:{"url":P[n],"bytes":p.stat().st_size,"sha256":hfile(p)} for n,p in px.items()}}
def soft(k):
    return px[k+".soft"].read_text()
def anygsm(k):
    return re.findall(r"(?m)^!Series_sample_id = (GSM\d+)",soft(k))
def pdfpage(p,k):
    return " ".join(p[k-1].get_text().split())
opn=fitz.open(px["OPN-NLMversion.pdf"])
slc=fitz.open(px["SLC-NLMversion.pdf"])
p2=pdfpage(opn,2).replace("transcrip- tomes","transcriptomes")
assert "270 cases" in p2 and "29,451 single-cell transcriptomes of 63 gliomas" in p2
assert "GSE141383" in p2 and "IVY GBM atlas" in p2
assert "42 tumors donated by 41 patients" in soft("GSE107559")
assert len(anygsm("GSE107559"))==270 and len(anygsm("GSE286413"))==2

# Allen and GEO contain patient codes needed solely to deduplicate sample records.
# No patient code or per-patient expression is retained in results.
a=pd.read_csv(px["Ivy-sample-info.csv"],
    usecols=["donor_id","tumor_id","sample_id","study_name","structure_acronym"])
assert a.sample_id.is_unique
wb=load_workbook(px["GEO-Ivy-columns.xlsx"],read_only=True,data_only=True)
rr=iter(wb.active.values);hdr=next(rr);needed=["rna_well_id","study","structure_abbreviation","tumor_id"]
g=pd.DataFrame([dict(zip(hdr,r)) for r in rr],columns=needed).set_index("rna_well_id")
assert g.index.is_unique
g=g.join(a.set_index("sample_id")[["donor_id","tumor_id"]],rsuffix="_allen",how="left")
assert g.donor_id.notna().all() and (g.tumor_id==g.tumor_id_allen).all()
g["region"]=g.structure_abbreviation.str.split("-").str[0].map(
    {"CT":"CT","CTpan":"PAN","CTmvp":"MVP","CTpnz":"PNZ","CThbv":"HBV","IT":"IT","LE":"LE"})
g["design"]=g.study.map({"anatomic structures":"reference_histology",
                       "cancer stem cell clusters":"expression_selected"})
assert g.region.notna().all() and g.design.notna().all()
group=lambda x:dict(rows=len(x),unique_donors=int(x.donor_id.nunique()),unique_tumors=int(x.tumor_id.nunique()))
part={k:group(r) for k,r in g.groupby("design")}
table={k:{d:group(r[r.design==d]) for d in sorted(part)} for k,r in g.groupby("region")}
gx=g[g.design=="reference_histology"];gy=g[g.design=="expression_selected"]
# Geno source primary definitions for the two studies are independent of gene values.
assert group(g)=={"rows":270,"unique_donors":37,"unique_tumors":37}
assert [len(gx),len(gy)]==[122,148]
assert all(table[x]["reference_histology"]["rows"]==0 for x in ["HBV","PNZ"])
assert all(table[x]["expression_selected"]["rows"]==0 for x in ["IT","LE"])
shown={"CT":111,"HBV":22,"IT":24,"LE":19,"MVP":28,"PNZ":26,"PAN":40}
assert shown=={k:int(v) for k,v in g.region.value_counts().items()}
p9=opn[8]
assert "Fig. 3. OPN facilitates" in " ".join(p9.get_text().split())
native=p9.get_images()[0]
native_im=opn.extract_image(native[0])
out["ivy"]={
    "full_resource_tumors":42,"full_resource_donors":41,
    "GEO_edition":group(g),"designs":part,"regions":table,
    "Yang_fig3C_manually_read_printed_sample_counts":shown,
    "Yang_fig3_native":{"pdf_page":9,"xref":native[0],"size":[native[2],native[3]],
                         "sha256":sha(native_im["image"]),"panelC_xyxy":[2132,0,2925,1332]},
    "overlap_donors":len(set(gx.donor_id)&set(gy.donor_id)),
    "overlap_tumors":len(set(gx.tumor_id)&set(gy.tumor_id)),
    "Allen_current_metadata_rows":len(a),
    "Allen_extra_wells_by_study":dict(Counter(a.set_index("sample_id").loc[list(set(a.sample_id)-set(g.index))].study_name)),
}
with gzip.open(px["GEO-Ivy-genes.csv.gz"],"rt") as f:
    ids={r["gene_id"]:r["gene_symbol"] for r in csv.DictReader(f) if r["gene_symbol"] in {"SPP1","SLC38A2"}}
assert set(ids.values())=={"SPP1","SLC38A2"}
with gzip.open(px["GEO-Ivy-fpkm.csv.gz"],"rt") as f:
    dr=csv.reader(f);head=next(dr);runs=list(map(int,head[1:]))
    assert set(runs)==set(g.index)
    for r in dr:
        if r[0] in ids:g[ids[r[0]]]=pd.Series(list(map(float,r[1:])),index=runs)
def contrasts(data,gene):
    ans={}
    m=data.groupby(["donor_id","region"])[gene].median().unstack()
    for l,r in [("PAN","CT"),("PAN","LE"),("MVP","CT"),("MVP","LE")]:
        a=data[data.region==l][gene];b=data[data.region==r][gene]
        z=m[[l,r]].dropna();d=(z[l]-z[r]).to_numpy()
        ans[f"{l}-{r}"]={
            "naive_sample_rows_N":[int(len(a)),int(len(b))],
            "naive_sample_MWU_2s_P":float(stats.mannwhitneyu(a,b,alternative="two-sided",method="asymptotic").pvalue),
            "same_donor_pairs_N":len(d),"positive_pairs":int((d>0).sum()),
            "median_paired_delta_normalized_FPKM":float(np.median(d)),
            "paired_signed_rank_exact_2s_P":float(stats.wilcoxon(d,alternative="two-sided",method="exact").pvalue),
            "direction_only_exact_sign_2s_P":float(stats.binomtest(int((d>0).sum()),len(d),.5).pvalue),
        }
    return ans
out["piecewise_expression"]={}
for gene in sorted(ids.values()):
    assert g[gene].notna().all()
    out["piecewise_expression"][gene]={
        "by_design_and_region":{f"{lab}/{design}":{k:float(v) for k,v in zip(
            ("mean","median"),(r[gene].mean(),r[gene].median()))} for (lab,design),r in g.groupby(["region","design"])},
        "GEO_pooled_median":{k:float(v) for k,v in g.groupby("region")[gene].median().items()},
        "exploratory_pooled_naive_2s_MWU_P":{f"{l}-{r}":float(stats.mannwhitneyu(
          g[g.region==l][gene],g[g.region==r][gene],alternative="two-sided",method="asymptotic").pvalue)
          for l,r in [("PAN","CT"),("PNZ","CT"),("PAN","LE")]},
        "prespecified_two_sided_reference_histology_contrasts":contrasts(g[g.design=="reference_histology"],gene),
    }

# Read only matrix headers and one width check row. Do not output barcodes.
with tarfile.open(px["GEO-GSE141383.tar"],"r:") as a:
    cellcols={}
    for m in a.getmembers():
        mm=re.match(r"(GSM\d+)_.*\.counts\.txt\.gz$",m.name)
        if not mm or not m.isfile():continue
        with gzip.open(a.extractfile(m),"rt") as f:
            aa=f.readline().rstrip("\r\n").split("\t")
            cc=f.readline().rstrip("\r\n").split("\t")
        assert aa[:2]==["GID","Gene"] and len(aa)==len(cc), aa[:2]
        assert len(aa)-2==len(set(aa[2:]))
        cellcols[mm.group(1)]=len(aa)-2
assert set(cellcols)==set(anygsm("GSE141383"))
assert sum(cellcols.values())==29415
chip=load_workbook(px["MARCO-table-S1.xlsx"],data_only=True,read_only=True)["Summary"]
assert chip["A5"].value=="New Data" and chip["C5"].value==9 and chip["D5"].value==sum(cellcols.values())
source=ET.parse(px["MARCO.xml"])
txt=" ".join(" ".join(source.getroot().itertext()).split())
assert "98,015 single cells from a total of 66 gliomas" in txt
assert "nine GBM cases and combined it with 41 GBM cases" in txt and "79,968 single-cell transcriptomes" in txt
geo_text=soft("GSE141383")
assert "86,279 single cells from a total of 63 gliomas" in geo_text
out["MARCO"]={
    "Yang_pub_page":2,"Yang_case_claim":63,"Yang_cell_claim":29451,
    "GSE_matrix_cell_columns_metadata_columns_excluded":["GID","Gene"],
    "GSE_matrix_cell_columns":cellcols,"GSE_current_total_columns":sum(cellcols.values()),
    "Chen_Table_S1_Summary_A5_D5":{"Description":"New Data","N_patients":9,"N_cells":29415},
    "GSE_atlas_overview_combined_version":{"gliomas":63,"cells":86279},
    "Chen_final_abstract_combined_version":{"gliomas":66,"cells":98015},
    "Chen_final_GBM_results_subset":{"new_cases":9,"prior_cases":41,"cells":79968},
}
wb=load_workbook(px["GEO-GSE117891-cells.xlsx"],read_only=True,data_only=True)
cc=wb["Cell_information"].iter_rows(values_only=True)
h=next(cc);r=list(cc)
patient=h.index("patient");point=h.index("point");cells=h.index("cell")
out["GSE117891_control"]={
    "cells":len({x[cells] for x in r if x[cells]}),
    "unique_patient_codes":len({x[patient] for x in r if x[patient]}),
    "unique_patient_point_pairs":len({(x[patient],x[point]) for x in r if x[point]}),
    "original_description": "13 glioma patients and 1 brain metastasis per GEO and Yang p.2"}
assert out["GSE117891_control"]["cells"]==6148 and out["GSE117891_control"]["unique_patient_codes"]==14

sti={}
with tarfile.open(px["Pai-spatial-GSE286413.tar"],"r:") as ar:
    for m in ar.getmembers():
        match=re.match(r"(GSM\d+)_.*_(ST\d)_spatial\.tar\.gz$",m.name)
        if not match:continue
        acc,code=match.groups()
        with tarfile.open(fileobj=io.BytesIO(ar.extractfile(m).read()),mode="r:gz") as a:
            im=a.extractfile("spatial/tissue_hires_image.png").read()
            xyz=a.extractfile("spatial/tissue_positions.csv").read()
        spots=list(csv.DictReader(io.StringIO(xyz.decode())))
        sti[code]={"GSM":acc,"N_all_spots":len(spots),
                   "N_in_tissue":sum(r["in_tissue"]=="1" for r in spots),
                   "coordinates_sha256":sha(xyz),"histology_sha256":sha(im)}
        if not args.skip_morphology:
            sti[code]["__histology_bytes"]=im
assert sti["ST1"]["N_in_tissue"]==4322 and sti["ST2"]["N_in_tissue"]==3626
if not args.skip_morphology:
    import cv2
    cv2.setNumThreads(1)
    original=cv2.imread(str(px["fig-0066-002.webp"]))
    roi=[52,845,382,1165]
    q=original[roi[1]:roi[3],roi[0]:roi[2],1]
    q=cv2.GaussianBlur(cv2.resize(cv2.medianBlur(q,11),(110,107),interpolation=cv2.INTER_AREA),(5,5),1.2)
    for code,d in sti.items():
        im=cv2.imdecode(np.frombuffer(d.pop("__histology_bytes"),np.uint8),cv2.IMREAD_COLOR)[:,:,1]
        tests=[]
        for scale in np.arange(.08,.23,.00125):
            for ratio in (.97,1.,1.03):
                xscale,yscale=float(scale),float(scale*ratio)
                w=cv2.GaussianBlur(cv2.resize(im,None,fx=xscale,fy=yscale,interpolation=cv2.INTER_AREA),(5,5),1.2)
                if min(w.shape[0]-q.shape[0],w.shape[1]-q.shape[1])<0:continue
                _,corr,_,(x,y)=cv2.minMaxLoc(cv2.matchTemplate(w,q,cv2.TM_CCOEFF_NORMED))
                tests.append((corr,xscale,yscale,x,y))
        corr,a,b,x,y=max(tests)
        d["published_fig2D_roi_xyxy"]=roi
        d["coarse_structural_alignment_roi_xyxy_in_parent"]=[x/a,y/b,(x+q.shape[1])/a,(y+q.shape[0])/b]
        d["optimal_pearson_image_geometry_correlation"]=corr
out["spatial_control"]={"source_spots":sti,"Qi_fig2F_reported_paired_spots":4322,
                        "Qi_fig2D_E_F_native_Source":P["fig-0066-002.webp"]}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
