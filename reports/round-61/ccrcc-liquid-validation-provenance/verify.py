#!/usr/bin/env python3
"""Reproduce aggregate source-code and published ROC checks for STTT 02404-7."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest,sha256
from io import BytesIO
import json
from math import ceil,log10,log2
from pathlib import Path
import re
from urllib.request import Request,urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from PIL import Image

HERE=Path(__file__).resolve().parent
W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def acquire(cfg, cache, offline):
    cache.mkdir(parents=True,exist_ok=True)
    def get(item):
        k,s=item
        p=cache/s["file"]
        if not p.exists():
            if offline:raise FileNotFoundError(p)
            tmp=p.with_suffix(p.suffix+".part")
            req=Request(s["url"],headers={"User-Agent":"AcademicSourceReplay/1.0"})
            with urlopen(req,timeout=85) as src,tmp.open("wb") as out:
                while block:=src.read(1<<20):out.write(block)
            tmp.replace(p)
        with p.open("rb") as f:
            if file_digest(f,"sha256").hexdigest()!=s["sha256"]:raise ValueError(f"Source digest changed: {p.name}")
        assert p.stat().st_size==s["bytes"]
        return k,p
    with ThreadPoolExecutor(max_workers=5) as pool:
        return dict(pool.map(get,cfg["replay"].items()))


def article(xml, sup):
    x=ET.parse(xml)
    assert "10.1038/s41392-025-02404-7" in {p.text for p in x.iter("article-id")}
    raw=" ".join(" ".join("".join(p.itertext()).split()) for p in x.iter("p"))
    assert "134 ccRCC patients and 111 age-" in raw
    assert "unpaired Wilcoxon Rank Sum test" in raw
    assert "internally validated using 10-fold cross-validation and held-out validation set" in raw
    assert "elastic-net penalized logistic regression (ENLR)" in raw
    with ZipFile(sup) as z:
        e=ET.fromstring(z.read("word/document.xml"))
    ps=[" ".join("".join(n.text or "" for n in q.iter(W+"t")).split()) for q in e.iter(W+"p")]
    s=" ".join(ps)
    for t in ("142 ccRCC patients","initial 121 healthy samples","Wilcoxon signed-rank test",
              "randomly selected training set composed of 80%","validation set composed of the remaining 20%",
              "(log2 scale)"):
        assert t in s,t
    return {"paper_cases":134,"paper_controls":111,"supplement_cases_before_QC":142,
            "supplement_controls_before_QC":121,"one_reported_heldout_fraction":.2,
            "article_figure1a_test":"unpaired Wilcoxon rank sum",
            "supplement_differential_test_label":"Wilcoxon signed rank",
            "signed_rank_mentions_in_supplement":s.count("Wilcoxon signed-rank test")}


def check_code(path):
    L=[""]+path.read_text().splitlines()
    cases={
        53:'Data_D <- Data[Data$group == "D", ]',
        54:'Data_N <- Data[Data$group == "Ctrl", ]',
        61:'corlm <- lm(Data_D[,i] ~ Data_D$Age+Data_D$Sex)',
        79:'corlm <- lm(Data_N[,i] ~ Data_N$Age + Data_N$Sex)',
        94:'x <- corlist_D[corlist_D$pAdj_age < 0.05, ]',
        95:'y <- corlist_Ctrl[corlist_Ctrl$pAdj_age < 0.05, ]',
        96:'common <- merge(x, y, by.x= "Pro", by.y = "Pro")',
        102:'Data1_D <- Data1[Data1$group == "D",]',
        103:'Data1_N <- Data1[Data1$group == "Ctrl",]',
        110:'Data1_D[,i] <- Data1_D[,i] - beta_D * Data1_D$Age',
        112:'Data1_N[,i] <- Data1_N[,i] - beta_N * Data1_N$Age',
        113:'Data1 <- rbind(Data1_D, Data1_N)',
        118:'BiomarkerAnalysis_ageAdj.csv',
        139:'targetGenes <- common',
        182:'paired = FALSE, exact = FALSE, correct = FALSE',
        184:'mean(Data1_D[,i])/mean(Data1_N[,i])',
        187:'p.adjust(corlist[,3], method = "fdr")',
        189:'log2(corlist[,2])',
        202:'wilcox_dat$log2fc > 0.15 & wilcox_dat$pAdj_w < 0.05',
        204:'wilcox_dat$log2fc < -0.15 & wilcox_dat$pAdj_w < 0.05',
        211:'y = -log10(pAdj_w)',
        388:'top50_proteins <- c(wilcox_dat$Pro[1:50])',
        396:'randomForest(group~., ageAdj_top50',
        427:'splitSample <- createDataPartition(model.data$class, p = 0.8',
        488:'matrix(NaN, 48, 1)',
        490:'for(i in 1:100)',
        491:'splitSample <- createDataPartition(model.data$class, p = 0.8',
        505:'predict(rfFit, newdata = validation.data, type = "prob")',
        608:'BiomarkerAnalysis_ageAdj.csv',
        613:'ageAdj_dat$group <- ifelse(ageAdj_dat$group == "Ctrl", 0, 1)',
        616:'ageAdj_dat <- ageAdj_dat[,c(',
        619:'glmnet(as.matrix(ageAdj_dat), ageAdj_dat$group',
        624:'matrix(NaN, 49, 1)',
        627:'createDataPartition(ageAdj_dat$group, p = 0.8',
        633:'Run cross-validated glmnet',
        634:'cv.glmnet(as.matrix(training_expression[,-numcols]), training_expression$group',
        637:'newx = as.matrix(validation_expression[,-numcols])',
        666:'full data set',
        673:'ANXA1 + METAP2 + ESM1 + FGFBP1 + MDK + SDC1 + TFPI2, data = ageAdj_dat, family="binomial"',
        682:'predict(comb7Model, newdata = ageAdj_dat, type = "response")',
        687:'ROC_glm_top8.tiff',
        694:'roc(ageAdj_dat$group ~ comb7Prob',
        750:'glm_res_table_top7.csv',
        754:'glm(group ~ ANXA1, data = ageAdj_dat, family="binomial")',
        763:'predict(prot1Model, newdata = ageAdj_dat',
        772:'ROC_glm_top8_singles.tiff',
        773:'roc(ageAdj_dat$group ~ prot1Prob',
        1448:'ageAdj_values <- ageAdj_dat[1:134,',
        1452:'rownames(prot_dat) <- prot_dat$SampleID',
        1461:'cor.test(prot_values[,var1], ageAdj_values[,var2]',
    }
    for n, s in cases.items():
        assert s in L[n], n

    def all_by_range(a,b,required):
        subset=L[a:b+1]
        return sum(not line.lstrip().startswith("#") and all(x in line for x in required) for line in subset)
    nfits=all_by_range(667,673,("glm(","data = ageAdj_dat"))
    npred=all_by_range(676,682,("predict(","newdata = ageAdj_dat"))
    nroc=all_by_range(688,694,("roc(","ageAdj_dat$group"))
    singles=[all_by_range(a,b,r) for a,b,r in [(754,760,("glm(","data = ageAdj_dat")),(763,769,("predict(","newdata = ageAdj_dat")),
                                              (773,779,("roc(","ageAdj_dat$group"))]]
    assert [nfits,npred,nroc]+singles == [7]*6
    commented_age_target_names=re.findall(r'"([A-Z0-9]+)"', L[139].split("#",1)[1])
    model_marker_names=re.findall(r'"([A-Z0-9]+)"', L[616])
    assert len(commented_age_target_names)==12 and len(model_marker_names)==7
    assert not set(commented_age_target_names)&set(model_marker_names)
    toy={"observed_x":4,"age":65,"case_slope_example":.03,"control_slope_example":.005}
    toy["if_case_branch"]=round(toy["observed_x"]-toy["age"]*toy["case_slope_example"],6)
    toy["if_control_branch"]=round(toy["observed_x"]-toy["age"]*toy["control_slope_example"],6)
    return {"tested_literal_anchors":list(cases),"RF_ranking_and_screen_before_holdout":True,
            "groupwise_age_slopes_fitted_before_partition":True,
            "preprocessing_group_switch_before_partition":True,
            "age_adjustment_rule_for_proteins_significant_in_both_groups":"NPX minus group-specific slope times Age",
            "age_adjustment_mechanism_synthetic_example_only":toy,
            "age_plot_annotation_names_only_not_verified_runtime_set":{
                "commented_names_at_L139":commented_age_target_names,
                "model_names_at_L616":model_marker_names,
                "intersection_count":0},
            "validation_cv_glmnet_drops_group_column_from_predictor_matrix":True,
            "Figure1b_matching_combination_same_data_fit_predict_and_ROC_operation_counts":[nfits,npred,nroc],
            "Figure1b_matching_single_same_data_fit_predict_and_ROC_operation_counts":singles,
            "fold_change_published_code_common_offset_sensitivity_example":{
                "proper_difference_of_log2_means_both_scenarios":.5,
                "code_log2_ratio_of_means_without_offset":log2(4/3.5),
                "code_log2_ratio_of_means_with_common_offset_5":log2(9/8.5),
                "threshold_in_original_figure":.15},
            "rank_test_actual_call":{"paired":False,"exact":False,"continuity_correction":False,
                                     "p_adjust_method":"fdr (Benjamini-Hochberg)"},
            "plasma_vs_tissue_correlations_public_code_assumes_input_rows_are_already_in_same_order":True}


def check_picture(p,cfg):
    image_cfg=cfg["picture"]
    d=fitz.open(p)
    xr=image_cfg["xref"]
    pg=d[image_cfg["pdf_page"]-1]
    assert xr in [x[0] for x in pg.get_images(full=True)]
    raw=d.extract_image(xr)["image"]
    assert sha256(raw).hexdigest()==image_cfg["image_sha256"]
    img=Image.open(BytesIO(raw)).convert("RGB")
    assert img.size==(1853,2500)
    arr=np.asarray(img.crop((977,0,1853,439))).astype(np.int16)
    r,g,b=np.moveaxis(arr,-1,0)
    magenta=(r>175)&(g<82)&(b>51)&(b<207)&(r-g>95)&(b-g>38)
    black=(r<105)&(g<110)&(b<110)
    def rows_between(mask,xlo,xhi,ylo,yhi,min_ratio=None,min_count=None):
        q=mask[ylo:yhi,xlo:xhi].sum(axis=1)
        n=min_count if min_count is not None else (xhi-xlo)*min_ratio
        return list(map(int,np.flatnonzero(q>=n)+ylo))
    p0=rows_between(black,503,512,364,377,min_count=2)
    p1=rows_between(black,503,512,72,85,min_count=2)
    s0=rows_between(magenta,748,758,78,98,min_ratio=.55)
    s1=rows_between(magenta,782,793,78,98,min_ratio=.55)
    dy=min(p0)-max(p1)
    step=max(s0)-min(s1)
    assert p0==[370,371] and p1==[78] and s0==[84,85,86] and s1==[81,82,83]
    assert dy==292 and step==5
    assert ceil(dy/step)==59>ceil(.2*(134+111))

    a=np.asarray(img.crop((0,955,773,1682))).astype(np.int16)
    r,g,b=np.moveaxis(a,-1,0)
    red=(r>120)&(g<80)&(b<80)&(r-g>75)&(r-b>75)
    dark=(r<90)&(g<90)&(b<90)
    vv=[rows_between(dark,77,83,lo,hi,min_count=2)[0] for lo,hi in [(595,611),(433,451),(273,286),(109,124)]]
    ys,xs=np.nonzero(red[31:46,361:377])
    ys=ys+31
    assert vv==[603,441,279,117] and int(ys.min())==33 and int(ys.max())==42
    scl=(vv[0]-vv[3])/30
    es_min=(vv[0]-int(ys.max()))/scl
    max_paired=(111-1)*log10(2)
    assert es_min>max_paired
    return {"ROC_right_red_ANXA1": {"zero_tick_y_rows":p0,"one_tick_y_rows":p1,
                 "distinct_horizontal_plateau_row_masks":[s0,s1],"minimal_0_to_1_pixel_height":dy,
                 "max_pixel_height_between_plateaus":step,"ordinary_empirical_unit_weight_minimum_positive_n":ceil(dy/step),
                 "reported_20pct_holdout_expected_total_n":49,"author_RF_training_script_holdout_preallocated_n":48},
            "volcano_ESM1_ordinary_paired_comparison_check":{"y_ticks_for_0_10_20_30":vv,
                 "red_dot_y_rows":list(map(int,sorted(set(ys)))),
                 "conservative_read_minus_log10_adjusted_p":es_min,"center_read_minus_log10_q":(vv[0]-float(ys.mean()))/scl,
                 "two_sided_exact_paired_sign_flip_max_minus_log10_at_111_pairs_BH_case":max_paired}}


def main():
    a=argparse.ArgumentParser()
    a.add_argument("--cache",type=Path,default=HERE/"cache")
    a.add_argument("--offline",action="store_true")
    a=a.parse_args()
    cfg=json.loads((HERE/"sources.json").read_text())
    p=acquire(cfg,a.cache,a.offline)
    d={"article_and_supplement_methods":article(p["article_xml"],p["supplement_methods"]),
       "pinned_code":check_code(p["author_r_code"]),
       "published_raster_independent_checks":check_picture(p["article_pdf"],cfg)}
    print(json.dumps(d,indent=2))

if __name__=="__main__":
    main()
