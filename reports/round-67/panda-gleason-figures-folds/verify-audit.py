#!/usr/bin/env python3
"""Recheck QIMS prostate grading paper tables, figures, and PANDA release fields.

Only aggregate statistics leave this program. No patient or image IDs are printed.
"""
import argparse
import collections
import csv
from decimal import Decimal
import hashlib
import itertools
import json
import re
import shutil
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from lxml import html
from PIL import Image

U = "https://cdn.amegroups.cn/journals/amepc/files/journals/4/articles/"
SOURCES = {
    "mai.html": "https://qims.amegroups.org/article/view/135642/html",
    "xie.html": "https://qims.amegroups.org/article/view/142959/html",
    "panda.xml": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC8799467.1/"
                  "PMC8799467.1.xml"),
    "panda-train.csv": ("https://raw.githubusercontent.com/AtlasAnalyticsLab/GatedSRP/"
                       "b743b43f864789780cb498ac2fd3eea1b7ddbb33/data/labels/panda/train.csv"),
    "mai-f4.jpg": U+"135642/public/135642-PB8-2503-R1.jpg",
    "mai-f5.jpg": U+"135642/public/135642-PB9-1658-R1.jpg",
    "mai-f7.jpg": U+"135642/public/135642-PB11-6475-R1.jpg",
    "mai-f8.jpg": U+"135642/public/135642-PB12-9565-R1.jpg",
    "xie-f4.jpg": U+"142959/public/142959-PB9-4459-R1.jpg",
    "xie-f6.jpg": U+"142959/public/142959-PB11-5900-R1.jpg",
}

# Manual transcription from the publisher originals; SHA256 below pins their bytes.
FIGURES = {
    "mai-f4": {
        "PUMCH":{"train":[2073,272,607,156,47,243],"test":[230,30,68,17,6,26]},
        "PANDA":{"train":[2525,2349,1189,1094,1079,1066],"test":[280,261,132,121,119,118]},
    },
    "mai-f5":{"PUMCH":[96,92,90,93,94,99],"PANDA":[97,90,87,85,90,94]},
    "xie-f4":{"PUMCH":[90,75,84,85,84,97],"PANDA":[91,83,78,80,82,95]},
    # Figure 7/8 cell labels in hundredths.
    "mai-f7b":[[95,1,4,0,0,0],[20,3,77,0,0,0],[31,4,63,0,0,1],
                [29,0,53,12,0,6],[0,0,33,50,0,17],[23,0,8,0,0,69]],
    "mai-f7g":[[91,3,4,0,1,1],[7,30,53,10,0,0],[12,13,63,9,0,3],
                [6,0,47,29,0,18],[17,33,0,50,0,0],[8,0,4,12,0,77]],
    "mai-f7h":[[95,1,2,0,0,1],[7,57,33,0,3,0],[9,12,66,12,0,1],
                [6,0,29,53,12,0],[0,17,0,0,83,0],[15,0,4,0,0,81]],
    "mai-f8h":[[89,7,0,1,2,1],[14,71,9,3,2,2],[5,26,44,20,2,2],
                [6,4,11,46,16,17],[3,3,3,12,50,29],[3,1,1,9,5,81]],
    "xie-f6_pumch_GG4_row":[25,0,0,50,25,0],
}
LABELS=("Benign","GG1","GG2","GG3","GG4","GG5")
C=collections.Counter

def norm(s):
    return " ".join(s.replace("\xa0"," ").split())

def node_text(x):
    return norm("".join(x.itertext()))

def parse_int(s):
    return int(s.replace(",",""))

def download(url,p):
    req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0 academic source verification"})
    part=p.with_name(p.name+".part")
    try:
        with urllib.request.urlopen(req,timeout=100) as r, part.open("wb") as f:
            shutil.copyfileobj(r,f)
        part.replace(p)
    finally:
        part.unlink(missing_ok=True)

def records(p):
    doc=html.parse(str(p))
    tables=[]
    for tb in doc.xpath("//table"):
        rows=[]
        for tr in tb.xpath(".//tr"):
            rows.append([node_text(x) for x in tr.xpath("./td|./th")])
        tables.append(rows)
    return doc,tables

def restrict(tbl,model):
    return next(r[1:] for r in tbl if r[0]==model or r[0].startswith(model+" ("))

def interval(s):
    d=Decimal(s)
    half=Decimal(".5") * Decimal(10) ** d.as_tuple().exponent
    return d-half,d+half

def frac_pair(cell):
    a,b=cell.split("±")
    return a,b

def compare_fold(fig,table_entries):
    out={}
    for label,fp,val in zip(LABELS,fig,table_entries):
        m,s=frac_pair(val)
        mi,ma=interval(m)
        _,smax=interval(s)
        # For five values the bound is 2 * population SD;
        # it is strictly smaller for sample SD.
        tlo,thi=mi-2*smax,ma+2*smax
        gp=Decimal(fp);plo,phi=gp-Decimal(".5"),gp+Decimal(".5")
        out[label]={
          "figure_rounded_percent":fp,"printed_mean_sd":val,
          "figure_rounding_interval":[float(plo),float(phi)],
          "outer_interval_any_single_member_of_same_five":[float(tlo),float(thi)],
          "incompatible_if_figure_is_one_of_those_five":bool(phi<tlo or thi<plo),
          "disjoint_gap_percentage_points":float(max(tlo-phi,plo-thi,Decimal(0))),
        }
    return out

def rows_for_hundredths(row,n):
    cand=[]
    for val in row:
        # |100*k/n - displayed hundredths| <= .5, conservative at ties.
        cand.append([k for k in range(n+1) if abs(200*k-2*val*n)<=n])
    return [x for x in itertools.product(*cand) if sum(x)==n]

def matrix_bounds(fig,total):
    ranges=[]
    poss=[]
    for i,(row,n) in enumerate(zip(fig,total)):
        opt=rows_for_hundredths(row,n)
        assert opt
        poss.append(len(opt))
        ranges.append([min(x[i] for x in opt),max(x[i] for x in opt)])
    den=sum(total)
    return {"n_tissue_slides":den,"row_total":total,"count_vectors_per_row":poss,
            "diagonal_counts_min_max":ranges,
            "accuracy_range":[sum(k[0] for k in ranges)/den,sum(k[1] for k in ranges)/den]}

def split_check(split,max_patients):
    folds=[a+b for a,b in zip(split["train"],split["test"])]
    N,T=sum(folds),sum(split["test"])
    pmax=max(a/b for a,b in zip(split["test"],folds))
    assert pmax<=.25 and N-max_patients+1 > T
    return {
        "whole_slides":N,"figure_test_slides":T,
        "max_test_coverage_if_five_equal_disjoint_tests":5*T,
        "not_covered_even_at_max_disjoint_coverage":N-5*T,
        "figure_classwise_test_fraction_max":pmax,
        "conditioned_patient_count_upper_bound":max_patients,
        "conditional_expected_fraction_test_slides_with_same_patient_in_train_lower_bound":
            max(0,1-(max_patients-1)*pmax/T),
    }

def panda(p):
    off=ET.parse(p/"panda.xml").getroot()
    tbl=next(t for t in off.findall(".//table-wrap")
             if "Data characteristics of the development set" in "".join(t.itertext()))
    source={}
    wanted={0:"Nontumor",1:"GG 1",2:"GG 2",3:"GG 3",4:"GG 4",5:"GG 5"}
    for tr in tbl.findall(".//tbody/tr"):
        a=[norm("".join(x.itertext())) for x in list(tr)]
        if not a:
            continue
        for k,word in wanted.items():
            if re.sub(r"\s+"," ",a[0])==word:
                source[k]=[parse_int(a[1].split()[0]),parse_int(a[2].split()[0])]
    assert len(source)==6
    label,gs,mis,patient_slides = C(),C(),C(),set()
    gmap={"negative":0,"0+0":0,"3+3":1,"3+4":2,"4+3":3,
          "3+5":4,"4+4":4,"5+3":4,"4+5":5,"5+4":5,"5+5":5}
    providers=("radboud","karolinska")
    with (p/"panda-train.csv").open(newline="",encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            code,g,lab,prov=row["image_id"],row["gleason_score"],int(row["isup_grade"]),row["data_provider"]
            assert code not in patient_slides
            patient_slides.add(code)
            label[prov,lab]+=1
            gs[prov,gmap[g]]+=1
            if lab!=gmap[g]:
                mis[prov,lab,g,gmap[g]]+=1
    assert len(patient_slides)==10616 and sum(mis.values())==1
    counts={s:[label[s,k] for k in range(6)] for s in providers}
    assert all(source[k]==[label[s,k] for s in providers] for k in source)
    return {
        "unique_public_development_slides":len(patient_slides),
        "provider_isup_counts":counts, "official_table1_development_counts_verified":True,
        "published_development_patient_count":2113,
        "isup_grade_count":[sum(label[s,k] for s in providers) for k in range(6)],
        "gleason_score_derived_grade_count":[sum(gs[s,k] for s in providers) for k in range(6)],
        "one_label_flip_full_pool_fixed_scores_absolute_AUC_change_max": {
            "GG2":max(1/1343,1/(10616-1343+1)),
            "GG3":max(1/1243,1/(10616-1243+1)),
        },
        "discordant_label_field_aggregates":[{"provider":s,"isup_grade":k,
                 "gleason_score":gs0,"mapped_gg":v,"count":n} for (s,k,gs0,v),n in mis.items()]
    }

def area_run(p, key, specs, y1, y0, predicate):
    # Approximate centers of long raster plateaus (not whole path AUC).
    a=Image.open(p/(key+".jpg")).convert("RGB")
    observed=[]
    for xmin,xmax,yc in specs:
        pts=[]
        for y in range(yc-2,yc+3):
            count=sum(predicate(*a.getpixel((x,y))) for x in range(xmin,xmax))
            pts.append((count,-abs(y-yc),y))
        hit,_,yy=max(pts)
        assert hit >= (xmax-xmin)*.50, (key,xmin,xmax,yc,hit)
        observed.append(yy)
    grid=[]
    for n in range(1,501):
        if all(abs(y-(y0-round((y0-y)*n/(y0-y1))*(y0-y1)/n))<=2.5 for y in observed):
            grid.append(n)
    assert grid
    return {"plot_bottom_and_top_in_pixels":[y0,y1],"plateau_y_pixels":observed,
            "approximate_plateau_TPR":[round((y0-y)/(y0-y1),5) for y in observed],
            "smallest_integer_denominator_within_2_5_px":min(grid),
            "compatible_denominators_at_most_53":[n for n in grid if n<=53]}

def decimalmean(row):
    return float(sum(Decimal(frac_pair(a)[0]) for a in row)/len(row))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--input-dir",type=Path,default=Path("input"))
    ap.add_argument("--fetch",action="store_true")
    args=ap.parse_args()
    d=args.input_dir
    if args.fetch:
        d.mkdir(exist_ok=True,parents=True)
        for n,u in SOURCES.items():
            if not (d/n).exists():
                download(u,d/n)
    M,mt=records(d/"mai.html")
    X,xt=records(d/"xie.html")
    mtext=node_text(M.getroot());xtext=node_text(X.getroot())
    assert len(mt)==5 and len(xt)==7
    assert "3,775 normal and cancerous tissue sections from 102 patients" in mtext
    assert "3,775 slides from 102 patients" in xtext
    assert "A gigapixel-level human-centric video dataset" in mtext
    assert "10,516 biopsy slides" in xtext and "excluded 283 slides" in xtext
    assert "AUC of 47.16% in GG4" in xtext and "at a 9:1 ratio" in xtext
    assert "one subset was used as the test set" in mtext
    old={s:[parse_int(r[i]) for r in mt[0] if r[0] in LABELS]
                 for i,s in [(1,"PUMCH"),(2,"PANDA")]}
    new={s:[parse_int(r[i]) for r in xt[1] if r[0] in LABELS]
                 for i,s in [(1,"PUMCH"),(2,"PANDA")]}
    for ds,a in FIGURES["mai-f4"].items():
        assert [u+v for u,v in zip(a["test"],a["train"])]==old[ds]
    psrc=panda(d)
    assert old["PUMCH"]==new["PUMCH"]
    assert new["PANDA"]==psrc["gleason_score_derived_grade_count"]
    assert sum(new["PANDA"])-283==10333==sum(old["PANDA"])
    m1=restrict(mt[2],"Mean pooling")
    m2=restrict(mt[2],"TransMIL")
    assert m1==m2 and len(m1)==6
    maifull={str(r[-3]).split(" (")[0]:r[-2:] for r in mt[1][1:9]}
    assert maifull["Mean pooling"][0]=="83.87±1.17" and maifull["TransMIL"][0]=="88.43±1.39"
    assert restrict(xt[3],"TransMIL")[4]=="64.65±12.9"
    assert restrict(xt[4],"TransMIL")[4]=="80.17±2.13"
    analyses={}
    for who, tables, m, keys in [
         ("mai",mt,"FRCM-MIL",{"PUMCH":2,"PANDA":3}),
         ("xie",xt,"MFMIL",{"PUMCH":3,"PANDA":4})]:
        fkey={"mai":"mai-f5","xie":"xie-f4"}[who]
        co={}
        for target,idx in keys.items():
            row=restrict(tables[idx],m)
            res=compare_fold(FIGURES[fkey][target],row)
            co[target]={"classes":res,"count_incompatible_with_one_of_the_same_five_folds":
                        sum(f["incompatible_if_figure_is_one_of_those_five"] for f in res.values()),
                        "class_mean_macro_percent":decimalmean(row)}
        analyses[who]=co
    raster={
        "mai_Fig5a_pumch_GG3":area_run(d,"mai-f5",[(138,154,256),(161,194,181),
            (208,221,131),(225,305,81)],57,483,
            lambda r,g,b:r>210 and 98<g<204 and b<110),
        "xie_Fig4a_pumch_GG4":area_run(d,"xie-f4",[(128,143,406),(151,264,290),
            (286,354,173)],58,522,
            lambda r,g,b: 54<r<146 and 103<g<181 and b>200 and b-g>53),
    }
    assert raster["mai_Fig5a_pumch_GG3"]["smallest_integer_denominator_within_2_5_px"]==17
    assert raster["xie_Fig4a_pumch_GG4"]["smallest_integer_denominator_within_2_5_px"]==4
    n_g4=[i for i in range(1,54) if rows_for_hundredths(FIGURES["xie-f6_pumch_GG4_row"],i)]
    assert n_g4[0]==4 and 53 not in n_g4
    matrix={k:matrix_bounds(FIGURES[k],FIGURES["mai-f4"][s]["test"])
       for k,s in [("mai-f7b","PUMCH"),("mai-f7g","PUMCH"),("mai-f7h","PUMCH"),("mai-f8h","PANDA")]}
    out={
      "label_source_PANDA":psrc,
      "table1_slide_counts":{"Mai":old,"Xie":new},
      "Xie_PANDA_enrolment_counts":{"abstract_and_table1":10616,"stated_excluded":283,
                 "if_excluded_from_10616":10333,"stated_conclusion_experiments":10516,
                 "conclusion_minus_exclusion_arithmetic":183},
      "Xie_text_TransMIL_GG4_percent":47.16,
      "Xie_table_GG4_PUMCH_and_PANDA_TransMIL_percent":[64.65,80.17],
      "Mai_duplicate_table3_Mean_pooling_TransMIL":{"six_identical_mean_SD_cells":m1,
             "mean_pooling_overall_table2":maifull["Mean pooling"],
             "TransMIL_overall_table2":maifull["TransMIL"],"duplicated_row_macro_percent":decimalmean(m1)},
      "figure_audit":analyses,"image_plateau_audit":raster,
      "Xie_Fig6a_GG4_compatible_row_denominators_at_most_53":n_g4,
      "test_matrices_bounds":matrix,
      "Mai_Fig4_split_analysis":{c:split_check(a,{"PUMCH":102,"PANDA":2113}[c])
                                for c,a in FIGURES["mai-f4"].items()},
      "source_figure_transcriptions":FIGURES,"input_urls":SOURCES,
      "stable_input_sha256":{f:hashlib.sha256((d/f).read_bytes()).hexdigest() for f in SOURCES if not f.endswith(".html")},
    }
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
