#!/usr/bin/env python3
"""Audit published gastric endoscopy and downstream aggregate diagnostic metrics."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image
from scipy.special import ndtri
from scipy.stats import beta

D1 = "10.21147/j.issn.1000-9604.2024.05.03"
D2 = "10.20452/wiitm.2026.18006"


def rounds(num, den, printed, percent=False):
    if not den:
        return False
    q = Fraction(Decimal(printed))
    digits = len(printed.partition(".")[2])
    half = Fraction(1, 2 * 10**digits)
    x = Fraction(num * (100 if percent else 1), den)
    return q - half <= x < q + half


def pct(k,n):
    return round(100*k/n, 8)


def read(item, directory):
    name = item["name"]
    if directory:
        b = (directory / name).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(item["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=18) as r:
                    b = r.read()
                break
            except OSError:
                if i == 2:
                    raise
    assert len(b) == item["bytes"] and sha256(b).hexdigest() == item["sha256"], name
    return name,b


def tbl_meta(raw) :
    x = ET.fromstring(raw)
    t = lambda el:" ".join("".join(el.itertext()).split())
    assert any(t(e)==D2 for e in x.findall(".//article-meta/article-id"))
    assert any(t(e)==D1 for e in x.findall(".//ref//pub-id"))
    rows = []
    for table in x.findall(".//table-wrap"):
        if t(table.find("label")).rstrip(".") != "TABLE 1":
            continue
        for e in table.findall(".//tr"):
            if len(e) == 11 and "Yang et al, 2024" in t(e[0]):
                assert [t(e[i]) for i in range(5,8)] == ["EGC","CNN","Endoscopic images"]
                rows.append([int(t(e[i])) for i in range(8,11)])
    assert len(rows)==1
    assert any("Youden index" in t(p) for p in x.findall(".//p"))
    return rows[0]


def matrix_abc(pos, neg, acc_prec_rec_f1):
    _acc, prec, rec, f1=acc_prec_rec_f1
    out=[]
    for tp in range(pos+1):
        if not rounds(tp,pos,rec,True):
            continue
        for fp in range(neg+1):
            fn=pos-tp; tn=neg-fp
            if rounds(tp,tp+fp,prec,True) and rounds(2*tp,2*tp+fp+fn,f1):
                out.append({"tp":tp,"tn":tn,"fp":fp,"fn":fn,
                            "computed_accuracy_pct":pct(tp+tn,pos+neg),
                            "published_accuracy_pct":float(_acc),
                            "matches_printed_accuracy":rounds(tp+tn,pos+neg,_acc,True)})
    return out


def case26(w):
    obs = w["yang_Fig4D_EGC_cases"]
    a=w["yang_Fig4D_AUC_4dp"]; p=w["yang_Fig4D_accuracy_percent_2dp"]
    pairs=[]
    for m in range(1,obs):
        den=2*m*(obs-m)
        pairs.extend((m,obs-m,k,den) for k in range(den+1))
    tgt=Fraction(a)
    near=min(pairs,key=lambda q:abs(Fraction(q[2],q[3])-tgt))
    ks=[k for k in range(obs+1) if rounds(k,obs,p,True)]
    auc_grid=[v for v in pairs if rounds(v[2],v[3],a)]
    assert ks==auc_grid==[]
    first=next((n,k) for n in range(1,201) for k in range(n+1) if rounds(k,n,p,True))
    return {"single_pool_at_26_accuracy_possible_numerators":ks,
            "single_pool_at_26_empirical_AUC_candidates_with_half_ties":auc_grid,
            "nearest_half_tie_grid":{"m":near[0],"n":near[1],"numerator":near[2],
                                    "denominator":near[3],"AUC":round(near[2]/near[3],11)},
            "first_possible_denominator_and_correct_for_reported_accuracy":first}


def gaps_on_roc(b):
    z=np.asarray(Image.open(BytesIO(b)).convert("RGB")).astype(np.int32)
    assert z.shape==(710,1080,3)
    r,g,bl=np.moveaxis(z,-1,0)
    mask=(bl-r>23)&(g-r>16)&(bl>75)&(r<190)
    mask[586:639,260:438]=False   # legend box, not part of the operating points
    roi=lambda x,lo,hi:np.flatnonzero(mask[lo:hi,x])+lo
    cols=[105,116,126,136,150,163,191,211,223,261,285,300,311,320]
    ypos=np.array([np.median(roi(x,398,665)) for x in cols])
    y0=660; y1=401; x0=90; x1=476
    q=(y0-ypos)/(y0-y1)
    err=lambda n:float(np.max(np.abs(q-np.round(q*n)/n))*(y0-y1))
    exemplars={n:round(err(n),8) for n in (25,26,31,62)}
    best_small=min((err(n),n) for n in range(1,27))
    assert best_small[0]>3 and err(31)<1
    # Use a column definitely to the right of FPR .35, even after allocating
    # 2 px of measurement error to the x-position and each axis endpoint.
    x=230
    xmin=(x-2-(x0+2))/((x1+2)-(x0+2))
    ymin=int(min(roi(x,398,665)))
    # Enlarge ROC readout upwards, with two-pixel individual axis allowances.
    upper=((y0+2)-(ymin-2))/((y0+2)-(y1+2))
    assert xmin>.35 and upper<.62
    # Original Fig 4B all-stage control: confusion matrix row 93/202 and
    # no-metastasis row 208/254 imply a directly visible plotted operating point.
    ctrl_x=544
    ctrl_tpr=(293-np.median(roi(ctrl_x,40,296)))/(293-45)
    ctrl_fpr=(ctrl_x-478)/(843-478)
    assert abs(ctrl_tpr-93/202)<.01 and abs(ctrl_fpr-46/254)<.01
    return {"reproduced_Fig4D_x0_x100_y0_y100":[x0,x1,y0,y1],
            "horizontal_read_x_mid_y_aggregate_pairs":[[x,float(y)] for x,y in zip(cols,ypos)],
            "vertical_grid_maximum_errors_px":exemplars,
            "best_vertical_grid_px_error_at_m_at_most_26":[round(best_small[0],8),best_small[1]],
            "right_of_fpr_0p35_pixel_check":{"column":x,"uppermost_curve_pixel":ymin,
                                            "conservative_fpr_lower":round(xmin,9),
                                            "conservative_tpr_upper_at_column":round(upper,9)},
            "reproduced_Fig4B_all_stage_chart_control":{
              "read_tpr":round(float(ctrl_tpr),9),"read_fpr":round(ctrl_fpr,9),
              "Eqs_from_Fig4A_and_Table_S7":[93/202,46/254]}}


def matches_ci_point(k,n,target,prec):
    return float(target)-.5*10**(-prec)-1e-12 <= k/n < float(target)+.5*10**(-prec)-1e-12


def ci_candidates(mid,lower,upper,prec,n_cap=600):
    ni,ki = np.tril_indices(n_cap+1)
    ni,ki=ni[1:],ki[1:]
    rates=ki/ni
    fit=lambda x,v,p:(x>=float(v)-.5*10**(-p)-1e-12)&(x<float(v)+.5*10**(-p)-1e-12)
    obs=fit(rates,mid,prec); n,k,q=ni[obs],ki[obs],rates[obs]
    z=float(ndtri(.975))
    d=z*z/n
    ctr=(q+d/2)/(1+d)
    band=z*np.sqrt(q*(1-q)/n+z*z/(4*n*n))/(1+d)
    wald=z*np.sqrt(q*(1-q)/n)
    ci={"Wilson":(ctr-band,ctr+band),"Wald":(q-wald,q+wald),
        "Clopper_Pearson":(beta.ppf(.025,k,n-k+1),beta.ppf(.975,k+1,n-k))}
    out={}
    for algo,(a,b) in ci.items():
        good=fit(a,lower,2)&fit(b,upper,2)
        nn,kk=n[good],k[good]
        s=min(list(zip(map(int,nn),map(int,kk))))
        out[algo]={"min_n":s[0],"example_num_at_min_n":s[1],"max_n_within_search":int(max(nn)),
                   "candidate_pairs_within_search":len(kk)}
    return out


def downstream(w):
    te=w["chen_Fig2_Yang_row_sensitivity_and_95CI"]
    sp=w["chen_Fig2_Yang_row_specificity_and_95CI"]
    s=ci_candidates(*te,2)
    p=ci_candidates(*sp,1)
    case=[]
    for n in (24,26,30):
        v=[]
        for m in range(1,n):
            a=[k for k in range(m+1) if matches_ci_point(k,m,.79,2)]
            b=[k for k in range(n-m+1) if matches_ci_point(k,n-m,.7,1)]
            v.extend((m,n-m,k,j) for k in a for j in b)
        case.append({"proposed_total":n,"pairs_of_point_estimates_allowing_one_digit_spec":v})
    assert all(s[k]["min_n"]+p[k]["min_n"]>w["yang_Fig4D_EGC_cases"] for k in s)
    return {"binomial_CI_search_n_le_600":{"sens":s,"spec_allowing_printed_one_decimal":p},
            "point_estimate_checks_without_CI":case,
            "Yang_2024_reference_values_from_forest_plot":{"sensitivity":te,"specificity":sp}}


def specimens(w):
    N,e,a=w["yang_gross_pair_total_EGC_AGC"]
    assert e+a==N
    out={}
    for sec in ("endoscopy","specimen"):
        tot,q,r=w[f"yang_gross_pair_{sec}_total_right_and_EGC_AGC_accuracy_pct"]
        rr=[next(k for k in range(n+1) if rounds(k,n,pc,True)) for n,pc in [(e,q),(a,r)]]
        out[sec]={"printed_combined_hits":tot,"implied_stage_hits_EGC_AGC":rr,
                  "recombined_hits":sum(rr),"difference_published_minus_recombined":tot-sum(rr),
                  "published_total_pct_implied_by_hits":pct(tot,N),"recombined_total_pct":pct(sum(rr),N)}
    assert out["endoscopy"]["difference_published_minus_recombined"]==0
    assert out["specimen"]["difference_published_minus_recombined"]==1
    return out


def main():
    p = ArgumentParser()
    p.add_argument("--source-dir", type=Path)
    p.add_argument("--manifest",type=Path,default=Path(__file__).with_name("sources.json"))
    arg=p.parse_args()
    s=json.loads(arg.manifest.read_text(encoding="utf-8"))
    with ThreadPoolExecutor(max_workers=4) as pool:
        obj=dict(pool.map(lambda x:read(x,arg.source_dir),[q for q in s["objects"] if q["required"]]))
    w = s["published_aggregate_transcription"]
    assert tbl_meta(obj["meta-vor.xml"])==w["chen_Table1_GC_LNM_model_train_test_validation"]==w["yang_methods_Hp_cases_total_positive_negative"]
    with Image.open(BytesIO(obj["meta-fig2.jpg"])) as f:
        assert f.size==(760,543)
    with Image.open(BytesIO(obj["yang-fig1-illustration.jpg"])) as f:
        assert f.size==(1080,1351)
    gc,ng=w["yang_S8_fixed_test_image_GC_nGC"]
    folds=[]
    for stat in w["yang_S9_fold1_to_5_accuracy_pct_precision_pct_recall_pct_F1"]:
        a=matrix_abc(ng,gc,stat)
        assert len(a)==1 and not matrix_abc(gc,ng,stat)
        folds+=a
    assert [q["matches_printed_accuracy"] for q in folds]==[False,True,False,True,True]
    q=folds[-1]
    g,g0,h,h0=q["tn"],q["tn"]+q["fn"],q["tp"],q["tp"]+q["fp"]
    assert all(rounds(k,n,pc,True) for k,n,pc in zip((g,h),(g0,h0),w["yang_Fig1D_GC_nGC_printed_accuracy_pct"]))
    printed_4=w["yang_Fig1D_GC_nGC_printed_matrix_4dp"]
    conditional_4=[[(g,g0),(q["fn"],g0)],[(q["fp"],h0),(h,h0)]]
    actual_4=[[(g,gc),(q["fp"],gc)],[(q["fn"],ng),(h,ng)]]
    four_fits=[[rounds(k,n,pc) for (k,n),pc in zip(row,pr)] for row,pr in zip(conditional_4,printed_4)]
    assert all(all(q) for q in four_fits)
    full=matrix_abc(w["yang_S7_all_gastric_LNM_positive_images_train_valid_test_total"][2],
                    w["yang_S7_all_gastric_LNM_negative_images_train_valid_test_total"][2],
                    w["yang_S13_full_InceptionV3_accuracy_pct_precision_pct_recall_pct_F1"])
    assert len(full)==1 and full[0]["matches_printed_accuracy"] and rounds(full[0]["tn"],254,w["yang_Fig4A_nonmetastasis_printed_accuracy_pct"],True)
    result={"primary_DOI":D1,"secondary_DOI":D2,
            "meta_Table1_training_test_valid_identical_to_Yang_Hp_total_positive_negative":tbl_meta(obj["meta-vor.xml"]),
            "yang_EGC_single_pool_checks":case26(w),
            "ROC_visible_checks_on_illustration_copy":gaps_on_roc(obj["yang-fig4-illustration.jpg"]),
            "secondary_point_and_uncertainty_checks":downstream(w),
            "S9_counts_inferred_with_nGC_positive":folds,
            "Fig1D_reconstruction_by_predicted_class_percent_GC_nGC":[pct(g,g0),pct(h,h0)],
            "Fig1D_true_class_rates_GC_nGC":[pct(g,gc),pct(h,ng)],
            "Fig1D_transcribed_4cell_matrix":printed_4,
            "Fig1D_all_four_rounded_cells_match_predicted_classes_as_rows":four_fits,
            "Fig1D_counterfactual_true_class_normalized_rows":
              [[round(k/n,8) for k,n in row] for row in actual_4],
            "S13_and_Fig4A_all_stage_control":full[0],
            "paired_specimen_stage_consistency":specimens(w)}
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
