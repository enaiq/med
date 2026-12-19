#!/usr/bin/env python3
"""Reproduce published ACC cohort, calendar and modality checks; reports aggregate results only."""
import argparse
from collections import Counter,defaultdict
import csv
from datetime import date
import gzip
import hashlib
import io
from itertools import groupby
import json
from pathlib import Path
from urllib.request import Request,urlopen

import fitz
from lxml import etree
import numpy as np
from scipy.stats import chi2_contingency,fisher_exact
from PIL import Image

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--cache",type=Path,default=Path("acc-cache"))
p.add_argument("--out",type=Path,default=Path("results.json"))
p.add_argument("--offline",action="store_true")
p.add_argument("--review-dir",type=Path,help="Render the original Chinese pages and extract Fig. 5 locally.")
a=p.parse_args()
a.cache.mkdir(parents=True,exist_ok=True)


def load(z):
    ff=a.cache/z["local_name"]
    if not ff.exists():
        if a.offline:raise FileNotFoundError(ff)
        with urlopen(Request(z["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=70) as w:
            ff.write_bytes(w.read())
    b=ff.read_bytes()
    if hashlib.sha256(b).hexdigest()!=z["sha256"]:raise ValueError("Changed version: "+str(ff))
    return b


m=json.loads(Path(__file__).with_name("sources.json").read_text())
R={z["local_name"]:load(z) for z in m["sources"]}


def flat(x):
    return " ".join("".join(x.itertext()).split())


j=etree.fromstring(R["PMC9800506.xml"])
txt=flat(j.find("body"))
for phrase in ["GSE88804 and GSE34816","corrected for batch effects","10 cases of submandibular gland ACC and 16 cases of parotid",
               "48.2%, 838/1438","41.0%, 712/1738","RNA sequencing results"]:
    assert phrase in txt,phrase


def matrix(nm):
    meta=defaultdict(list)
    ids=set()
    nrows=0
    with gzip.open(io.BytesIO(R[nm]),"rt",encoding="utf-8",errors="replace") as f:
        for L in f:
            if L.startswith("!series_matrix_table_begin"):break
            if L.startswith(("!Series_","!Sample_")):
                z=next(csv.reader([L],delimiter="\t"))
                meta[z[0]].append(z[1:])
        head=next(csv.reader([next(f)],delimiter="\t"))
        assert head[0]=="ID_REF"
        for L in f:
            if L.startswith("!series_matrix_table_end"):break
            nrows+=1
            ids.add(L.split("\t",1)[0].strip('"'))
    cols=meta["!Sample_geo_accession"][0]
    assert head[1:]==cols
    return meta,ids,nrows


q={}; raw={}
for key in ["g34816","g88804","g59701"]:
    md,ids,rows=matrix(key+".gz")
    raw[key]=(md,ids)
    sm={k:dict(Counter(md["!Sample_"+k][0])) for k in ["platform_id","type","source_name_ch1"]}
    q[key]={"title":md["!Series_title"][0][0],"experiment_type":md["!Series_type"][0][0],
            "n_samples":sum(sm["type"].values()),"platform_sample_counts":sm["platform_id"],
            "assay_material_counts":sm["type"],"source_category_counts":sm["source_name_ch1"],"probe_rows":rows,
            "distinct_probe_ids":len(ids)}
cna,cnids=raw["g34816"]; expr,exids=raw["g88804"]; paired,peids=raw["g59701"]
assert q["g34816"]["experiment_type"]=="Genome variation profiling by genome tiling array"
assert q["g34816"]["platform_sample_counts"]=={"GPL4091":40}
assert q["g88804"]["platform_sample_counts"]=={"GPL6244":22}
assert q["g59701"]["platform_sample_counts"]=={"GPL6244":24}
assert all("Nexus Copy Number" in v for v in cna["!Sample_data_processing"][0])
assert all("log2 ratio" in v for v in cna["!Sample_data_processing"][0])
assert q["g88804"]["source_category_counts"]=={"ACC case":13,"ACC xenograft":2,"NSG":7}

sites=["submandibular gland","parotid gland"]
rna=[sum(c=="ACC case" and s.casefold()=="tissue: "+k
         for c,s in zip(expr["!Sample_source_name_ch1"][0],expr["!Sample_characteristics_ch1"][0])) for k in sites]
dna=[sum(v.casefold()=="tumor site: "+k for v in cna["!Sample_characteristics_ch1"][1]) for k in sites]
assert rna==[5,3] and dna==[5,13]
sums=[u+v for u,v in zip(rna,dna)]
assert sums==[10,16]
assert len(cnids & exids)==0 and peids==exids
pn=sum(v.casefold().startswith("sample type: match") for v in paired["!Sample_characteristics_ch1"][1])
assert pn==12
# Fig. 2A site labels read from the original, corroborated by the 1738 total in the corresponding Results section.
fig2a=[838,712,69,119]
assert sum(fig2a)==1738
zhou={
 "key_article":"10.3389/fonc.2022.1021169","matrix_inventory":q,
 "sites_order":sites,"rna_array_surgery_counts":rna,"genomic_aCGH_counts":dna,"pooled_group_sizes":sums,
 "dna_fractions_by_site":[u/n for u,n in zip(dna,sums)],"dna_count_over_total":[sum(dna),sum(sums)],
 "shared_probes_DNA_aCGH_vs_RNA_GPL6244":len(cnids & exids),
 "shared_probes_same_GPL6244_control":len(exids & peids),"control_g59701_matched_normal_records":pn,
 "parotid_ratio_as_written_in_body":[838,1438],
 "parotid_ratio_figure2_consistent":[838,1738],
 "both_quotients_pct":[100*838/1438,100*838/1738],
 "figure2_major_salivary_breakdown":[838,712,69,119],
}

# Print date, clinical time definition and Table 1 read from the originating print version.
doc=fitz.open(stream=R["z798-ver7"],filetype="pdf")
assert len(doc)==5
pd=etree.fromstring(R["govzhou.xml"])
pu=next(x for x in pd.findall(".//PubmedArticle") if x.findtext(".//PMID")=="32071460")
ab=flat(pu.find(".//Abstract"))
assert ("undergone tumor resection during January, 2001 to January, 2019" in ab
        or "underwent tumor resection during January, 2001 to January, 2019" in ab)
dates={e.get("PubStatus"):date(int(e.findtext("Year")),int(e.findtext("Month")),int(e.findtext("Day"))).isoformat()
       for e in pu.findall(".//PubMedPubDate") if e.get("PubStatus") in ("received","accepted","epublish","ppublish")
       and e.findtext("Day") is not None}
start=date(2001,1,1)
dd={"received_printed_page34":date(2019,10,14),"online_printed_footer":date(2019,12,27),"journal_issue_day_index":date(2020,2,18)}
if "received" in dates:dd["received_index"]=date.fromisoformat(dates["received"])
windows={k:{"days":(dt-start).days,"mean_gregorian_months":(dt-start).days/(365.2425/12)}
         for k,dt in dd.items()}
duration_end=date(2027,1,1)
assert all(x["mean_gregorian_months"]<230 for x in windows.values())
xref=next(im[0] for im in doc[3].get_images() if im[2:4]==(2859,1326))
im=doc.extract_image(xref)
if a.review_dir:
    a.review_dir.mkdir(parents=True,exist_ok=True)
    for i,pg in enumerate(doc):
        pg.get_pixmap(matrix=fitz.Matrix(1.8,1.8)).save(a.review_dir/f"north-p{30+i}.png")
    (a.review_dir/f"north-fig5.{im['ext']}").write_bytes(im["image"])
img=np.asarray(Image.open(io.BytesIO(im["image"])).convert("RGB"),dtype=np.int16)
r,g,bl=img.transpose(2,0,1)
green=(g-r>45)&(g-bl>25)
black=img.max(axis=2)<100
axs={}
for key,xx,yy,units,ntick in [("DFS",[220,1370],[925,1050],300,7),("OS",[1700,2840],[710,890],400,5)]:
    X=np.flatnonzero(black[1169,slice(*xx)])+xx[0]
    grp=[list(v) for _,v in groupby(enumerate(X),lambda it:int(it[1])-it[0])]
    ticks=[float(np.mean([v for _,v in z])) for z in grp if len(z)>=3]
    assert len(ticks)==ntick
    z=green[slice(*yy),slice(*xx)]
    step=float(np.median(np.flatnonzero(z.sum(0)>40)+xx[0]))
    tail=int(np.flatnonzero(z.any(0))[-1]+xx[0])
    as_month=lambda x:units*(x-ticks[0])/(ticks[-1]-ticks[0])
    axs[key]={"x_ticks":ticks,"green_band_xy":[xx,yy],"latest_drop_x":step,"last_visible_x":tail,
              "latest_drop_month_approx":as_month(step),"last_visible_month_approx":as_month(tail)}
    assert as_month(step)>235 and as_month(tail)>285
pku_tab={
 "age":[[41,344],[41,372]],"sex":[[38,296],[44,420]],"tumor_size":[[58,542],[24,174]],
 "perineural_invasion":[[60,475],[22,241]],
}
stat={k:{"counts":v,"pearson_p":float(chi2_contingency(v,correction=False).pvalue),
         "fisher_2s_p":float(fisher_exact(v).pvalue)}
      for k,v in pku_tab.items()}
assert [round(v["fisher_2s_p"],3) for v in stat.values()]==[.816,.409,.345,.264]
medpar=[118,120,137,261,73,34,55]
pku={"start_bound":"2001-01-01","duration_reported_months":[10,312],"public_dates":{k:v.isoformat() for k,v in dd.items()},
     "publication_windows":windows,"earliest_calendar_date_if_duration_312_months":duration_end.isoformat(),
     "figure5_printed_page":33,"figure5_pdf_xref":xref,"figure5_green_trace":axs,
     "sites_results_counts":medpar,"sites_results_sum":sum(medpar),"parotid_results_vs_discussion":[118,122],
     "major_salivary_total_results_vs_substituted_discussion_parotid":[sum(medpar[:3]),122+120+137],
     "submandibular_metastasis_fraction_25_120_pct":100*25/120,"submandibular_printed_pct_results_vs_discussion":[20.8,20.1],
     "nominally_nodal_examined_vs_confirmed_vs_enrolled":[256,82,798],"table1_P_reproduction":stat}
sol=[[45,94],[37,622]] # Solid and tubular/cribriform; positive, negative.
pku["histology_table1_rows_solid_tubular_cribriform"]=sol
pku["histology_absolute_metastatic_percent_from_printed_table"]=[100*v[0]/sum(v) for v in sol]
pku["histology_percent_as_published_in_results"]=[47.9,5.3]
pku["histology_replication_if_94_read_as_group_total"]=[100*45/94,100*37/(798-94)]
pku["histology_from_table_risk_ratio"]=(45/139)/(37/659)
assert sum(sum(v) for v in sol)==798
assert [round(v,1) for v in pku["histology_replication_if_94_read_as_group_total"]]==[47.9,5.3]

h=etree.fromstring(R["PMC7897951.xml"])
ht=flat(h.find("body"))
assert "54 + 23+2 + 7" in ht or "Yates" in ht
hs=[[54,23],[2,7]]
hp=float(chi2_contingency(hs,correction=True).pvalue)
assert round(hp,3)==.013
controls={"huang_S100_primary_vs_metastatic_counts":hs,"published_Yates_p":.013,"recovered_Yates_p":hp}
a.out.write_text(json.dumps({"zhou_assay_analysis":zhou,"zhang_798":pku,"independent_control":controls},
                           sort_keys=True,ensure_ascii=False,indent=2)+"\n")
