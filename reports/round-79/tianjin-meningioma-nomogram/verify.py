#!/usr/bin/env python3
"""R79 aggregate-only audit. Python, NumPy, SciPy, PyMuPDF, Pillow.
Default verifies seven original publisher files; --source-dir reads a frozen copy.
PDF/PNG table values are transcribed against both publisher formats.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
from itertools import product
import json
import math
from pathlib import Path
import re
import time
import urllib.error
import urllib.request

import fitz
import numpy as np
from PIL import Image
from scipy.stats import chi2, chi2_contingency, fisher_exact

BETA0 = -2.892
BETA = np.array([.214,.631,.855,.927])
SE = np.array([.083,.217,.264,.198])
WALD = np.array([6.648,8.455,10.489,21.919])
NAMES = ["heterogeneous_enhancement","brain_invasion","Simpson_II_IV","pathology_II_III"]
DEV = (41,287)
VALID = (9,53)
MARGINAL = np.array([66,128,237,48])
LABEL = "https://www.tjyybjb.ac.cn/CN/Y2022/V50/I8/863"


def read_file(spec, src):
    if src is None:
        req = urllib.request.Request(spec["url"],headers={"User-Agent":"Mozilla/5.0","Referer":LABEL})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req,timeout=28) as h:
                    data = h.read(spec["bytes"]+1)
                break
            except (urllib.error.URLError,TimeoutError) as exc:
                if attempt==2 or (isinstance(exc,urllib.error.HTTPError) and
                                  exc.code not in (429,500,502,503,504)):
                    raise RuntimeError(f"Publisher file unavailable: {spec['url']}") from exc
                time.sleep(1.5*(attempt+1))
    else:
        data = (src/spec["filename"]).read_bytes()
    assert (len(data),hashlib.sha256(data).hexdigest()) == (spec["bytes"],spec["sha256"]), spec["filename"]
    return data


def pdf_anchors(data):
    with fitz.open(stream=data,filetype="pdf") as doc:
        assert len(doc) == 5
        p = [re.sub(r"\s+","",x.get_text(sort=False)) for x in doc]
    anchors = {
        0: ["10.11958/20211806","328","0.856","0.833"],
        1: ["2013","2019","2020","328","62"],
        2: ["0.856","0.833","0.421","Logistic","53","9","Hosmer"],
        3: ["2.892","0.214","0.631","0.855","0.927","同一个研究中心"],
    }
    for page,words in anchors.items():
        for token in words:
            assert token in p[page], (page,token)


def sigmoid(x):
    return 1/(1+np.exp(-x))


def logistic():
    d,m = DEV
    n = d+m
    se_lower = 2/math.sqrt(d*(1-d/n))
    ratios = (BETA/SE)**2
    x = np.array(list(product([0,1],repeat=4)))
    b_round_min, a_round_min = BETA-.0005, BETA0-.0005
    etas = BETA0+x@BETA
    # Jensen: sigmoid convex for all negative linear predictors.
    assert BETA0+.0005+np.sum(BETA+.0005) < 0
    eta_bar = BETA0 + BETA@MARGINAL/n
    jensen = float(n*sigmoid(eta_bar))
    jensen_round = float(n*sigmoid(a_round_min+b_round_min@MARGINAL/n))
    # A feasible dual linear lower bound on fitted positives for all possible
    # 16 joint cells, independently of the actual overlap of the four factors.
    # Round certificate down with a strict common intercept pad for reproducibility.
    dual = np.array([.009221662,.023624242,.081358129,.106048878,.113597512])
    p_floor = sigmoid(a_round_min+x@b_round_min)
    assert np.all(dual[0]+x@dual[1:] <= p_floor)
    sharp = float(n*dual[0]+MARGINAL@dual[1:])
    # A feasible hypothetical overlap matching the published margins, serving
    # only as a mathematical upper certificate for the relaxed minimum.
    hypothetic = np.zeros(16,dtype=int)
    for index,count in [(1,48),(2,129),(6,85),(10,23),(12,43)]:
        hypothetic[index]=count
    assert hypothetic.sum()==n and np.array_equal(hypothetic@x,MARGINAL)
    sharp_upper = float(hypothetic@p_floor)
    assert 0 <= sharp_upper-sharp < 0.00001
    assert jensen_round > d and sharp > d and np.all(SE+.0005 < se_lower)
    return {"N":n,"observed_recurrences":d,"intercept":BETA0,
            "marginal_X_one_counts_table_1":dict(zip(NAMES,MARGINAL.tolist())),
            "printed":{k:{"beta":float(b),"SE":float(s),"Wald_chi2":float(w)}
                       for k,b,s,w in zip(NAMES,BETA,SE,WALD)},
            "unweighted_unpenalized_intercept_score_target_sum_predictions":d,
            "all_16_linear_predictor_range":etas[[0,-1]].tolist(),
            "all_16_probability_range":np.asarray(sigmoid(etas[[0,-1]])).tolist(),
            "mean_linear_predictor":float(eta_bar),
            "Jensen_min_fitted_events":jensen,
            "Jensen_min_with_3_decimal_rounding":jensen_round,
            "sharp_min_fitted_events_lower_certificate":sharp,
            "sharp_min_upper_certificate_under_rounding_relaxation":sharp_upper,
            "dual_certificate_coefficients":dual.tolist(),
            "intercept_max_from_Jensen_at_printed_slopes":float(math.log(d/m)-BETA@MARGINAL/n),
            "sum_Bernoulli_information_upper_bound":d*(1-d/n),
            "binary_beta_SE_min_from_N_and_D":se_lower,
            "binary_beta_SE_min_from_N_only":4/math.sqrt(n),
            "reported_vs_recomputed_algebra":{
                "Wald_recomputed":ratios.tolist(),
                "exp_beta":np.exp(BETA).tolist(),
                "abs_Wald_reproduction_error":np.abs(ratios-WALD).tolist()}}


def png(data,spec):
    im=Image.open(io.BytesIO(data)).convert("RGB")
    assert tuple(spec["size"])==im.size
    return np.asarray(im,dtype=np.int16)


def bounds(p,a,b,d):
    vals=[(v-x)/(y-x) for v,x,y in product((p-d,p+d),(a-d,a+d),(b-d,b+d))]
    return [min(vals),max(vals)]


def nomogram(a):
    # Native image pixel centers; check both ends of each black rule.
    left,right=159,720
    ends=[(259,120),(444,187),(552,255),(720,322)]
    for x,y in ends:
        for z in (left,x):
            assert a[y-2:y+3,z-2:z+3,:].max(2).min() <= 145
    for x,y in [(left,52),(right,52)]:
        assert a[y-2:y+3,x-2:x+3,:].max(2).min() <= 145
    pix=[100*(x-left)/(right-left) for x,_ in ends]
    pix_bound=[[100*a for a in bounds(x,left,right,2)] for x,y in ends]
    theo=list(100*BETA/BETA[-1])
    theo_round=[[100*(b-.0005)/(BETA[-1]+.0005),100*(b+.0005)/(BETA[-1]-.0005)]
                for b in BETA]
    for i in range(3):
        assert pix_bound[i][1] < theo_round[i][0]
    assert (BETA[0]+BETA[2]-.001 > BETA[3]+.0005 and
            pix_bound[0][1]+pix_bound[2][1] < pix_bound[3][0])
    return {"top_axis_0_and_100_px":[left,right],"row_right_end_px":ends,
            "figure_points":dict(zip(NAMES,pix)),"figure_point_bounds_delta_2px":dict(zip(NAMES,pix_bound)),
            "Table_2_beta_proportional_points":dict(zip(NAMES,theo)),
            "Table_2_points_rounding_bounds":dict(zip(NAMES,theo_round)),
            "score_rank_reversal_example":{
                "profiles":["enhancement_and_Simpson_only","pathology_only"],
                "figure_point_pair":[pix[0]+pix[2],pix[3]],
                "logit_difference_pair_vs_baseline":[float(BETA[0]+BETA[2]),float(BETA[3])]}}


def peak(vals,offset):
    z=max(vals)
    assert z > 22, (z,offset)
    k=np.flatnonzero(vals>=max(15.,.78*z))
    assert len(k)>0 and k[-1]-k[0]<=3
    return float(offset+np.mean(k))


def roc_trace(a, which):
    # Reference windows and frame calibration from visually identified native-image
    # ticks and stair segments. Pixel estimates use the blue-vs-red intensity.
    if which==2:
        X=[135,147,160,172,184,197]
        Y=[481,456,431,406,381,356]
        x0,x1,y0,y1=123,369,581,331
    else:
        X=[164,289,368]
        Y=[167,119,72]
        x0,x1,y0,y1=132,461,356,24
    for x,y in ((x0,y0),(x1,y0),(x0,y1)):
        assert a[y-2:y+3,x-2:x+3,:].max(2).min()<=85
    J=a[:,:,2]-a[:,:,0]
    xs,ys=[],[]
    for i,(x,y) in enumerate(zip(X,Y)):
        xprev=X[i-1] if i else x0
        ym=(y+(Y[i+1] if i+1<len(Y) else y1))//2
        xm=(x+xprev)//2
        xs.append(peak(np.median(J[ym-3:ym+4,x-3:x+4],axis=0),x-3))
        ys.append(peak(np.median(J[y-3:y+4,xm-2:xm+3],axis=1),y-3))
    assert all(a<b for a,b in zip(xs,xs[1:])) and all(a>b for a,b in zip(ys,ys[1:]))
    raw=[[float((x-x0)/(x1-x0)),float((y-y0)/(y1-y0))] for x,y in zip(xs,ys)]
    def auc(xlist,ylist):
        return 1-sum(x*(b-a) for x,a,b in zip(xlist,ylist,ylist[1:]+[1]))
    result={"x_axis_0_1_px":[x0,x1],"y_axis_0_1_px":[y0,y1],
            "x_jump_px":xs,"y_plateau_px":ys,"FPR_jump_TPR_before_pairs":raw,
            "AUC":auc(*map(list,zip(*raw))),"printed_AUC":(.856 if which==2 else .833)}
    for delta in (1,2,3):
        xb=[bounds(xx,x0,x1,delta) for xx in xs]
        yb=[bounds(yy,y0,y1,delta) for yy in ys]
        Xl,Xu=map(list,zip(*xb))
        Yl,Yu=map(list,zip(*yb))
        ps,ns=DEV if which==2 else VALID
        def grid(bins,n):
            return [[k for k in range(n+1) if lo-1e-12<=k/n<=hi+1e-12] for lo,hi in bins]
        result[f"delta_{delta}px"]={"AUC_bounds":[auc(Xu,Yl),auc(Xl,Yu)],
               "FPR_jump_bounds":xb,"TPR_plateau_bounds":yb,
               "table_grid_positives":ps,"TP_possible_per_plateau":grid(yb,ps),
               "table_grid_negatives":ns,"FP_possible_per_jump":grid(xb,ns)}
        if which==3:
            result[f"delta_{delta}px"]["possible_positive_denominators_up_to_62"]=[
                n for n in range(1,63) if all(grid(yb,n))]
    xb=result["delta_2px"]["FPR_jump_bounds"]
    yb=result["delta_2px"]["TPR_plateau_bounds"]
    demo_x=[1/20,2/20,3/20,4/20,5/20,6/20] if which==2 else [2/21,10/21,15/21]
    demo_y=[4/10,5/10,6/10,7/10,8/10,9/10] if which==2 else [4/7,5/7,6/7]
    assert all(lo<=v<=hi for v,(lo,hi) in zip(demo_x,xb))
    assert all(lo<=v<=hi for v,(lo,hi) in zip(demo_y,yb))
    result["compatible_synthetic_grid"]={"FPR":demo_x,"TPR":demo_y,"AUC":auc(demo_x,demo_y)}
    lo,hi=result["delta_2px"]["AUC_bounds"]
    assert result["printed_AUC"]+.0005<lo or result["printed_AUC"]-.0005>hi
    if which==3:
        assert not all(result["delta_3px"]["TP_possible_per_plateau"])
    return result


def positive_controls():
    cv=[]
    for a,b,p in [(20,7,.034),(7,4,.044),(14,6,.025),(25,8,.029),(11,5,.042)]:
        t=[[a,53-a],[b,9-b]]
        q=float(fisher_exact(t,alternative="two-sided").pvalue)
        assert round(q,3)==p
        cv.append({"counts":t,"printed_P":p,"Fisher_P":q})
    cdev=[]
    for a,b,q in [(112,25,7.107),(55,10,.617),(52,14,5.734),(106,22,4.217),(201,36,5.651),(35,13,10.933)]:
        t=[[a,287-a],[b,41-b]]
        x=float(chi2_contingency(t,correction=False).statistic)
        assert round(x,3)==q
        cdev.append({"counts":t,"printed_statistic":q,"Pearson_Chi2":x})
    tails={df:float(chi2.sf(6.958,df)) for df in range(1,21)}
    return {"Table_3_five_printed_Fisher":cv,"Table_1_six_selected_printed_Pearson":cdev,
            "Figure_2A_HL_chi_square_tail_comparison":{"printed_statistic":6.958,"printed_p":.421,
            "closest_df_1_to_20":min(tails,key=lambda d:abs(tails[d]-.421)),"p_df_7":tails[7],"p_df_8":tails[8]}}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    f=manifest["files"]
    with ThreadPoolExecutor(2) as pool:
        data=dict(zip(f,pool.map(lambda spec:read_file(spec,a.source_dir),f.values())))
    pdf_anchors(data["pdf"])
    result={"source_SHA256":{k:v["sha256"] for k,v in f.items()},
            "regression":logistic(),
            "nomogram":nomogram(png(data["figure1"],f["figure1"])),
            "internal_ROC":roc_trace(png(data["figure2"],f["figure2"]),2),
            "temporal_validation_ROC":roc_trace(png(data["figure3"],f["figure3"]),3),
            "controls":positive_controls()}
    print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
