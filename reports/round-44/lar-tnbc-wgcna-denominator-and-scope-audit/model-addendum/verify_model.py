#!/usr/bin/env python3
"""Verify published LAR-S model-order and risk-stratification evidence as aggregates."""
import argparse, hashlib, json, re
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import fitz
import numpy as np
from scipy.signal import find_peaks
from scipy.stats import hypergeom

HERE=Path(__file__).resolve().parent


def f(x): return float(f"{x:.12g}")


def source(directory):
    notes=json.loads((HERE/"model-sources.json").read_text())
    out={}
    for name,item in notes["inputs"].items():
        if directory:
            b=(directory/name).read_bytes()
        else:
            req=Request(item["url"],headers={"User-Agent":"Publication aggregate audit/1.0"})
            with urlopen(req,timeout=60) as r:
                b=r.read()
        assert hashlib.sha256(b).hexdigest()==item["sha256"],name
        out[name]=b
    return out,notes


def fig5_rows(pdf,notes):
    with fitz.open(stream=pdf,filetype="pdf") as r:
        p=r[12]
        assert p.get_image_rects(281)
        assert hashlib.sha256(r.extract_image(281)["image"]).hexdigest()==notes["figure5a_native_xref281_sha256"]
        pix=fitz.Pixmap(r,281)
        if pix.n!=3: pix=fitz.Pixmap(fitz.csRGB,pix)
        a=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,3)
        assert a.shape==(1154,428,3)
        s=" ".join(p.get_text().split())
        for token in ["78.5%","81.5%","71.5%","76.5%","1.33 (1.02–1.64)"]:
            assert token in s,token
    G={}
    for x0,x1 in ((239,250),(248,280),(290,302),(241,335)):
        v=a[:,x0:x1].mean(axis=(1,2))
        maxima,_=find_peaks(v,distance=7,prominence=12)
        inner=maxima[(maxima>13)&(maxima<1151)]
        spacing=np.diff(inner)
        assert 97==len(inner) and np.all(np.isin(spacing,[11,12]))
        G[f"x={x0}:{x1}"]={"internal_white_separators":len(inner),"first":int(inner[0]),"last":int(inner[-1]),
                          "row_spacing_min":int(spacing.min()),"row_spacing_max":int(spacing.max()),"tile_rows":len(inner)+1}
    return G


def ratios(N,m):
    a=np.divide(np.arange(N+1),N)
    return np.flatnonzero(np.abs(a-m)<0.0005-1e-14)


def exact_counts():
    # G bars are conditional on subtype, to one decimal percentage.
    feasible={
        "LAR_high_78p5":[[n,int(k)] for n in range(1,82) for k in ratios(n,.785)],
        "non_LAR_high_18p5":[[n,int(k)] for n in range(1,280) for k in ratios(n,.185)],
    }
    both={}
    for total in (108,252,360):
        pairs=[{"LAR":[n,k],"non_LAR":[m,l],"high_risk_total":k+l} for n,k in feasible["LAR_high_78p5"]
               for m,l in feasible["non_LAR_high_18p5"] if n+m==total]
        both[str(total)]=pairs
    a,b=81,279
    full_range=[(n+m,n,k,m,l) for n,k in feasible["LAR_high_78p5"] for m,l in feasible["non_LAR_high_18p5"]]
    max_count=max(v[0] for v in full_range)
    H=.785*a+.185*b
    L=.215*a+.815*b
    return {"conditional_crop_printed_FUSCC":{"LAR_high":.785,"LAR_low":.215,"non_LAR_high":.185,"non_LAR_low":.815},
            "conditional_crop_printed_TCGA":{"LAR_high":.715,"LAR_low":.285,"non_LAR_high":.235,"non_LAR_low":.765},
            "by_int_denominator_subtype_supported_ratios":feasible,
            "joint_supported_pairs_for_given_total":both,
            "largest_possible_joint_total_under_S1_upper_limits":max_count,
            "configurations_at_largest_total":[{"LAR":[n,k],"non_LAR":[m,l]}for j,n,k,m,l in full_range if j==max_count],
            "if_use_full_Table_S1_base_rate_as_a_sensitivity_not_an_integer_reconstruction":{
                "conditional_approx_LAR_share_among_high":f(.785*a/H),
                "conditional_approx_non_LAR_share_among_low":f(.815*b/L),
                "approx_high_share":f(H/(a+b)),
                "approx_low_share":f(L/(a+b)),
                "approx_median_split_ties_required_at_least_if_no_other_removals":int(np.ceil((a+b)/2-H))}}


def wald_checks():
    rows=[("Tumor_size",1.63,.90,2.97),("Subtype_reference_LAR",1.49,.70,3.19),
          ("LN_positive",3.23,1.76,5.94),("LAR_signature",1.33,1.02,1.64),("Age",.99,.97,1.02)]
    values={}
    for label,hr,L,U in rows:
        low_center=np.sqrt((L-.005)*(U-.005))
        high_center=np.sqrt((L+.005)*(U+.005))
        low_hr,high_hr=hr-.005,hr+.005
        values[label]={"published_HR_CI":[hr,L,U],"log_symmetric_centers_lo_hi":[f(low_center),f(high_center)],
                       "printed_HR_rounding_lo_hi":[f(low_hr),f(high_hr)],
                       "common_possible_center":bool(high_center>=low_hr and low_center<=high_hr)}
    return values


def snippets(i):
    d={key:val.decode() for key,val in i.items() if key.endswith(".R")}
    C = d["cindex_dis_all.R"].splitlines()
    M = d["ML.Dev.Prog.Sig.R"].splitlines()
    for j, word in [(58,'Cindex.res'),(59,'%.2f'),(70,'validate_set'),(74,'FUN = mean'),
                    (78,'order'),(92,'mean_cindex_validate$Model')]:
        assert word in C[j-1]
    for j, word in [(2201,'cv.glmnet'),(2202,'nfold = 10'),(2213,'train_data'),(2216,'rfsrc'),
                    (2223,'predict(fit, newdata = x)'),(2224,'concordance'),(2380,'Cindex.res')]:
        assert word in M[j-1]
    return {"C_index_visualization_validation_only_sort_lines":[58,59,70,74,78,92],
            "LASSO_tuning_RSF_fit_prediction_and_scoring_lines":[2201,2202,2213,2216,2223,2224,2380],
            "CV_scope_in_these_R_code_lines":"LASSO penalty then training-set RSF fit; supplied-dataset concordance"}


def run(directory):
    i,N=source(directory)
    d=" ".join("".join(ET.fromstring(i["article.xml"]).itertext()).split()).lower()
    assert "cohort-specific median" in d
    assert "optimal cut-off derived from the fuscc-tnbc training set" in d
    assert "highest cross-validated c-index in the training set" in d
    assert "10-fold cross-validation in the training cohort" in d
    w=[]
    for model,T,V,A,M in [
        ("Lasso + RSF",.89,.68,.785,.68),
        ("StepCox[forward] + Enet[a=0.3]",.87,.68,.775,.68),
        ("StepCox[forward] + Enet[a=0.1]",.87,.65,.760,.65),
        ("StepCox[both] + GBM",.99,.60,.795,.60),
        ("StepCox[backward] + GBM",.99,.60,.795,.60),
        ("Lasso + GBM",.98,.61,.795,.61),
        ("RSF",.95,.62,.785,.62),
        ("CoxBoost + SuperPC",.74,.53,.635,.53)]:
        assert abs((T+V)/2-A)<1e-6 and M==V
        w.append({"model":model,"train_column":T,"validation_column":V,"all_mean":A,"validation_mean":M})
    return {"published_caption_candidate_count":101,
            "Figure_5A_raster_data_Rows":fig5_rows(i["article.pdf"],N),
            "manually_verified_Fig_5A_examples":w,
            "Figure_5G_H_risk_group_direction_and_integer_tests":exact_counts(),
            "Figure_5F_rounding_conditional_Wald_checks":wald_checks(),
            "public_Mime1_release_calls":snippets(i),
            "if_simple_252_of_360_draw_probability_all_81_LAR_in_train":f(hypergeom.pmf(81,360,81,252)),
            "if_simple_252_of_360_draw_probability_at_least_79_LAR_in_train":f(hypergeom.sf(78,360,81,252)),
            "readme_demo_negative_control":{"top_model":"StepCox[forward] + plsRcox","train":.88,"validation":.71,"all_mean":.795,
                                            "visual_template_common_and_top_model_and_scores_different":True},
            "one_gene_filter_depends_on_first_stage_full_train_in_default_code":True}


if __name__=="__main__":
    q=argparse.ArgumentParser()
    q.add_argument("--source-dir",type=Path)
    print(json.dumps(run(q.parse_args().source_dir),ensure_ascii=False,indent=2,sort_keys=True))
