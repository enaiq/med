#!/usr/bin/env python3
"""Reproduce the biliary-cancer paper audit with journal assets and registry metadata.
Requires Python 3.10+, numpy, scipy, openpyxl, Pillow, PyMuPDF and curl.
Run: python verify.py --cache assets --output results.json
Pass --offline to use validated already-downloaded input files only.
Optional: --figure-crops directory to write source-coordinate crops.
Source Sheet S1A is inside a 128 MB public supplement. Neither expression matrices,
sequences, nor demographic records are written to output.
"""
import argparse
import collections as C
import concurrent.futures as F
import hashlib
import io
import itertools as I
import json
import math
from pathlib import Path
import re
import subprocess
import zipfile
import fitz
import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy import ndimage, stats

O="https://pmc-oa-opendata.s3.amazonaws.com/"
G="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
E="https://ars.els-cdn.com/content/image/"
PUB={
    "Li_TREM2-NLMversion.pdf":O+"PMC13650241.1/PMC13650241.1.pdf",
    "Li_figure001.webp":O+"PMC13650241.1/cancomm.0056.fig.001.webp",
    "Li-TREM2-sup.zip":O+"PMC13650241.1/cancomm.0056.f1.zip",
    "Dong-mmc2.xlsx":E+"1-s2.0-S1535610821006590-mmc2.xlsx",
    "Zhang-mmc1.pdf":E+"1-s2.0-S0168827820303603-mmc1.pdf",
    "Chen-ICC-review.pdf":O+"PMC12857190.1/PMC12857190.1.pdf",
    "ICD-2025.pdf":O+"PMC12223085.1/PMC12223085.1.pdf",
    "ICD-control.pdf":O+"PMC12827478.1/PMC12827478.1.pdf",
    "Wang_GBC-NLMversion.pdf":O+"PMC9534837.1/PMC9534837.1.pdf",
    "Wang_GBC__41421_2022_445_MOESM2_ESM.xlsx":O+"PMC9534837.1/41421_2022_445_MOESM2_ESM.xlsx",
    "Wang_GBC__41421_2022_445_MOESM3_ESM.xlsx":O+"PMC9534837.1/41421_2022_445_MOESM3_ESM.xlsx",
    "PRJNA576876.tsv":"https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA576876&result=read_run&fields=run_accession,sample_accession,experiment_accession,sample_title,library_layout,instrument_model&format=tsv",
    **{g+"-gsm.soft":G+g+"&targ=gsm&form=text&view=brief" for g in ("GSE138709","GSE107943")},
    **{g+".soft":G+g+"&targ=self&form=text&view=full" for g in ("GSE138709","GSE136103","GSE89749","GSE89747","GSE89748")},
}
A=argparse.ArgumentParser()
A.add_argument("--cache",type=Path,required=True)
A.add_argument("--output",type=Path,required=True)
A.add_argument("--figure-crops",type=Path)
A.add_argument("--offline",action="store_true")
args=A.parse_args()
args.cache.mkdir(exist_ok=True,parents=True)
def read_asset(x):
    name,url=x
    p=args.cache/name
    if not p.exists():
        if args.offline: raise FileNotFoundError(p)
        t=p.with_suffix(p.suffix+".part")
        subprocess.run(["curl","-fLsS","--retry","2","--max-time","140",url,"-o",str(t)],check=True)
        t.replace(p)
    return name,p
with F.ThreadPoolExecutor(max_workers=6) as pool:
    paths=dict(pool.map(read_asset,PUB.items()))
sha=lambda b:hashlib.sha256(b).hexdigest()
source={name:{"url":PUB[name],"sha256":sha(p.read_bytes()),"bytes":p.stat().st_size} for name,p in paths.items()}

def gsm(name):
    text=paths[name+"-gsm.soft"].read_text()
    out=[]
    for b in re.split(r"(?m)^\^SAMPLE\s*=\s*",text)[1:]:
        acc=b.splitlines()[0].strip()
        title=re.search(r"(?m)^!Sample_title = ([^\r\n]+)",b).group(1)
        assert re.fullmatch(r"GSM\d+",acc)
        out.append((acc,title))
    return out
public={a:re.match(r"ICC_(\d+)_(Adjacent|Tumor)(\d*)\b",t).groups() for a,t in gsm("GSE138709")}
ea=[s.split("\t") for s in paths["PRJNA576876.tsv"].read_text().splitlines()[1:] if s.strip()]
ena={r[2]:re.match(r"ICC_(\d+)_(Adjacent|Tumor)(\d*)\b",r[3]).groups() for r in ea}
assert C.Counter(public.values())==C.Counter(ena.values())
prows={}
for code,t,_ in public.values():prows.setdefault(code,[]).append(t)
paired_public=sum(set(a)=={"Adjacent","Tumor"} for a in prows.values())
g107943=C.Counter(re.fullmatch(r"\d+([TN])",title).group(1) for _,title in gsm("GSE107943"))
def series(name):
    text=paths[name+".soft"].read_text()
    sample_ct=len(re.findall(r"(?m)^!Series_sample_id\s*=",text))
    overall=re.search(r"(?m)^!Series_overall_design = (.+)",text).group(1)
    return dict(sample_count=sample_ct, overall_design=overall)
assert (len(public),len(prows),len(ea),len(ena),paired_public)==(8,5,45,8,2)
assert g107943=={"T":30,"N":27}

with zipfile.ZipFile(paths["Li-TREM2-sup.zip"]) as z:
    li_book_name=next(k for k in z.namelist() if k.endswith(".xlsx"))
    lb=z.read(li_book_name)
li=load_workbook(io.BytesIO(lb),read_only=True,data_only=True)
s=li["Table S1"]
sc_local=[]
sc_geo=[]
li_inhouse=[]
ihc=[]
flow=[]
cohort=None
for k,row in enumerate(s.iter_rows(values_only=True),1):
    if k<=2: continue
    if row[0]:cohort=row[0]
    if not row[1]:continue
    if cohort=="GSE138709":sc_geo.append((k,row))
    else:
        li_inhouse.append(row[1])
        if row[11]=="scRNA-seq":sc_local.append((k,row))
        if row[11]=="IHC":ihc.append((k,row))
        if row[11]=="Flow Cytometry":flow.append((k,row))
assert all(t=="Tumor" if sc_geo[i][1][7]=="Tumor" else t=="Adjacent" for i,(_,t,_) in enumerate([public[r[1]] for _,r in sc_geo]))
georows=[dict(row=k,gsm=r[1],public_group=public[r[1]][1],control_label_in_sheet=r[8]=="Normal") for k,r in sc_geo]
assert set(r["gsm"] for r in georows)==set(public)
assert all((r["public_group"]=="Adjacent")==r["control_label_in_sheet"] for r in georows)
pat_code=C.defaultdict(list)
for k,row in ihc:pat_code[row[1]].append((k,row))
dedup_rows=[]
for group in pat_code.values():
    if len(group)==1:continue
    dedup_rows.append(dict(rows=[k for k,_ in group],different=[key for i,key in [(2,"C: Sex"),(3,"D: Age"),(4,"E: LN metastasis"),(5,"F: liver cirrhosis")] if len({r[i] for _,r in group})>1]))
dedup_rows.sort(key=lambda x:x["rows"])
assert (len(li_inhouse),len(set(li_inhouse)),len(sc_local),len(ihc),len(pat_code),len(flow))==(100,70,16,39,35,5)
inc_t=sum(r[7]=="Tumor" for _,r in sc_local)
inc_n=sum(r[8]=="Normal" for _,r in sc_local)
out_t=inc_t+sum(v[1]=="Tumor" for v in public.values())
out_n=inc_n+sum(v[1]=="Adjacent" for v in public.values())

dong=load_workbook(paths["Dong-mmc2.xlsx"],read_only=True,data_only=True)
dr=dong["S1A. Clinical info"]
assert dr["U2"].value=="TNM stage"
dst=C.Counter(r[20] for r in dr.iter_rows(min_row=3,max_col=21,values_only=True) if r[0] not in (None,""))
assert all(k and re.fullmatch(r"I[AB]|II|III[AB]|IV",k) for k in dst)
bucket=lambda k:re.sub(r"[AB]$","",k)
merged={k:sum(v for rk,v in dst.items() if bucket(rk)==k) for k in ("I","II","III","IV")}
assert list(merged.values())==[83,81,85,13]

pdf={k:fitz.open(paths[k]) for k in ("Li_TREM2-NLMversion.pdf","Zhang-mmc1.pdf","Chen-ICC-review.pdf","ICD-2025.pdf","ICD-control.pdf","Wang_GBC-NLMversion.pdf")}
def page(name,i):
    return " ".join(pdf[name][i-1].get_text().split())
l=lambda i:page("Li_TREM2-NLMversion.pdf",i)
assert re.search(r"additional 8 ICC cases from the public dataset GSE138709.*?24 cases",l(2))
assert "264,155 cells" in l(3) and "320,143" in l(8)
for n in ("I, n = 83","II, n = 81","III, n = 85","IV, n = 13","n = 5","Wilcoxon signed-rank test"):
    assert n in l(9), n
assert "19 adjacent nontumor tissues and 21 tumor tissues" in l(10)
assert "Supporting table S1." in page("Zhang-mmc1.pdf",24)
assert sum(page("Zhang-mmc1.pdf",k).count("24T") for k in (24,25))>=2
assert "8 corresponding peritumor liver samples" in page("ICD-2025.pdf",11)
assert "five ICCA tumor specimens and three adjacent non-tumorous tissue samples" in page("ICD-control.pdf",14)
assert "3 healthy tissue samples and 5 iCCA tissue samples" in page("Chen-ICC-review.pdf",3)
assert "120 iCCA tissue samples" in page("Chen-ICC-review.pdf",2)
assert "31 healthy samples" in page("Chen-ICC-review.pdf",2)

im=Image.open(paths["Li_figure001.webp"]).convert("RGB")
assert im.size==(1600,2265)
crop_rect={"1E":[400,725,733,949],"1L":[1363,2004,1540,2230]}
if args.figure_crops:
    args.figure_crops.mkdir(exist_ok=True,parents=True)
    for panel,c in crop_rect.items():
        im.crop(c).save(args.figure_crops/f"Li-fig-{panel}.png")
# On the archival 1600px figure, connect each red endpoint to its shaded line,
# using horizontal endpoints x=1443 and 1499. This measures differences in pixels;
# an affine axis conversion cancels in a paired Student t test.
photo=np.asarray(im,dtype=float).mean(2)
tum_y=[("P3",2045),("P4",2063),("P1",2087),("P2",2111),("P5",2117)]
grid=np.arange(2132.,2155.,.25)
xx=np.arange(1450.,1494.)
paired=[]
for label,B in tum_y:
    A=max(grid,key=lambda a:float((255-ndimage.map_coordinates(photo,[a+(B-a)*(xx-1443)/(1499-1443),xx],order=1)).mean()))
    paired.append(dict(plot_label=label,adjacent_y_px=float(A),tumor_y_px=B,delta_px=float(A-B)))
diff=[z["delta_px"] for z in paired]
t=stats.ttest_1samp(diff,0)
ranks=stats.rankdata(np.abs(diff))
null=[float(np.dot(ranks,s)) for s in I.product([-1,1],repeat=len(diff))]
obs=float(ranks.sum())
sensitivity={}
for q in (.5,1.,2.):
    p=[float(stats.ttest_1samp(np.array(diff)+b,0).pvalue) for b in I.product([-q,q],repeat=len(diff))]
    sensitivity[str(q)]=[min(p),max(p)]
# Separate tissue fact/count positive control in Cell Discovery.
ww=load_workbook(paths["Wang_GBC__41421_2022_445_MOESM3_ESM.xlsx"],read_only=True,data_only=True)
ws=ww["num of cells in each sample"]
wr=[r for r in ws.iter_rows(min_row=2,values_only=True) if r[0]]
wcount=sum(v for r in wr for v in r[1:] if isinstance(v,(int,float)))
assert len(wr)==24 and wcount==140870, (len(wr),wcount)
wb=load_workbook(paths["Wang_GBC__41421_2022_445_MOESM2_ESM.xlsx"],read_only=True,data_only=True)
sic={}
for s in wb:
    cc=[r[0] for r in s.iter_rows(min_row=2,values_only=True) if re.fullmatch(r"CC\d+|GBC\d+",str(r[0]))]
    sic[s.title]=len(set(cc))
assert sic=={"CC patients":6,"GBC patients":12}
res={
 "sources":source,
 "Li": {"source_workbook_member":li_book_name,"workbook_sha256":sha(lb),"PDF_print_pages":[2,3,8,9,10],
   "fig1E":{"caption_N_IHC":39,"caption_stages":[83,81,85,13],"graph_stages":["I","II","III"],
     "graph_LN_metastasis_counts_low_high_yes_no":[[1,18],[6,14]],"cropping_bbox":crop_rect["1E"],
     "Dong_S1A_range":"A3:U264; take only rows with nonempty A; U2=TNM stage",
     "Dong_source_stage_counts":dict(dst),"Dong_stage_counts_folded":merged},
   "S1":{"local_rows":len(li_inhouse),"unique_local_codes":len(set(li_inhouse)),
     "IHC_rows":len(ihc),"IHC_unique_codes":len(pat_code),"duplicate_IHC_code_rows_only":dedup_rows,
     "GEO_rows":georows},
   "scRNA":{"local_donors":len(sc_local),"external_GEO_rows":len(public),"external_SRA_runs_ena":len(ea),"external_ENA_experiments":len(ena),
     "external_unique_coded_donors":len(prows),"labeled_tumor_only_donors":sum(set(a)=={"Tumor"} for a in prows.values()),
     "labeled_adjacent_only_donors":sum(set(a)=={"Adjacent"} for a in prows.values()),"external_donors_with_both":paired_public,
     "external_coded_donor_grouping":prows,"maximum_donors_disjoint_sources":len(sc_local)+len(prows),
     "maximum_donors_with_both_disjoint_sources":min(inc_t,inc_n)+paired_public,
     "external_tumor_libraries":out_t-inc_t,"external_adjacent_libraries":out_n-inc_n,
     "reconciled_tumor_records":out_t,"reconciled_adjacent_records":out_n,
     "reported_methods_10_percent_cutoff_cell_count":264155,"reported_results_15_percent_cutoff_cell_count":320143},
   "fig1L":{"reported_p":.012,"paired_patient_n":len(flow),"cropping_bbox":crop_rect["1L"],
     "pixel_pairs":paired,
     "signed_rank_exact_perm_two_sided_p":sum(abs(x)>=abs(obs) for x in null)/len(null),
     "signed_rank_exact_perm_one_sided_minimum":1/len(null),
     "signed_rank_asymptotic_two_sided_global_minimum_any_ties":float(2*stats.norm.sf(math.sqrt(len(diff)))),
     "signed_rank_asymptotic_two_sided_minimum_no_tie_no_correction":float(2*stats.norm.sf(sum(ranks)/math.sqrt(float(np.dot(ranks,ranks))))),
     "alternative_paired_t_on_plot_estimate":{"t":float(t.statistic),"P":float(t.pvalue),"df":int(t.df)},
     "per_pair_delta_pixel_perturbation_corner_range_p":sensitivity}},
 "downstream_comparators":{"GSE138709_correct_source_group_control_doi":"10.1038/s41598-025-32764-7",
   "Xi_Li_source_pages":[2,3],"mother_GSE107943_tumor_adjacent":dict(g107943),
   "mother_GSE89749_samples":series("GSE89749"),"mother_GSE89747":series("GSE89747"),"mother_GSE89748":series("GSE89748"),
   "Ramachandran_source_healthy_subset_series":series("GSE136103"),
   "ICD_source_p11_counts":{"reported_total":8,"reported_tumor":5,"reported_adjacent":8},
   "Wang_GBC_S1_unique_patient_codes_by_sheet":sic,"Wang_GBC_S2_sample_rows":len(wr),"Wang_GBC_S2_cell_total":wcount}
}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
