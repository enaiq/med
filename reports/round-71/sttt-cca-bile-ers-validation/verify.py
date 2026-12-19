#!/usr/bin/env python3
"""Recompute public case counts, diagnostic figures and source-specific ROC grids."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import io
import json
from pathlib import Path
import re
import time
import urllib.request
import urllib.error
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC11636852.1/"
XML="PMC11636852.1.xml"
DOC="41392_2024_1814_MOESM1_ESM.docx"
FIG={i:f"41392_2024_1814_Fig{i}_HTML.jpg" for i in (1,5,6,7)}
SOURCES={
    XML:"a5882b34cd824a88bc3ba48e8fe765b03a5440fd72e70592cf2a894b1ad0d79c",
    DOC:"9294f5d0401e102236c9299a171acbd69f096c93e8386850b0da4a9e71cbdeb0",
    FIG[1]:"0225034599c07237893022fe96dd11ff17b618cbffb6cfa9a00e789919944cbd",
    FIG[5]:"f5db904d565f66fa224b92aa6007d54ac3d342c1d4e1a96ad5fb4a6abefc8950",
    FIG[6]:"f5b8173ebcc028f93619ed510e7d3c0dac03a691ce31d69d1f250c17e5a737ea",
    FIG[7]:"3c418c295c015e64e94c9e25d7482b8688c39b6c2e333c74306ad7bc0520ff74",
}
EMBEDDED={
    "S9":("word/media/image9.png","bab2fb9601d42670281d2ccd0e70cc1c3610ee5382321ca09a530a7679cbc6af"),
    "S11":("word/media/image11.png","14a664942aaaaf24d0b16187f71624ae8f494ded3833b4e775649508d8a7b354"),
    "S13":("word/media/image13.jpeg","12bf3674de591201e0c51ba9cb985d0bc2a4274d188354d5698c9a6be7ad97ff"),
    "S14":("word/media/image14.jpeg","db8422107044125bfa96f21f6d36c1e6d87407955e6814291a72308d2d77689b"),
    "S16":("word/media/image16.png","c5371ab36f499822817415c12532453b5f237d16acbb24113d50fb784104c400"),
    "S19":("word/media/image19.jpeg","70e2e3b44f4c3d7297b1159264c040fa5e8dd3a6604626369b8f9d6bc530a69e"),
}
# Manually transcribed published figure cells, ordered as the layout.
# TP, positives, TN, negatives, accuracy, sensitivity %, specificity %.
F5_VALID=[
 ("Bile_single_1",22,29,25,28,".810","75.86","89.29"),
 ("Bile_single_2",21,29,23,28,".759","72.41","82.14"),
 ("Bile_single_3",22,29,23,28,".776","75.86","82.14"),
 ("Bile_DS",25,29,26,28,".897","86.21","92.86"),
 ("Serum_single_1",33,51,43,54,".724","64.71","79.63"),
 ("Serum_single_2",39,51,43,54,".781","76.47","79.63"),
 ("Serum_single_3",35,51,41,54,".724","68.63","75.93"),
 ("Serum_DS",41,51,44,54,".810","80.39","81.48"),
 ("CA19_9",32,51,42,54,".705","62.75","77.78"),
]
S11_VALID=[
 ("Bile_DS",10,13,13,14,".852",None,None),
 ("Serum_DS",23,24,15,24,".792",None,None),
 ("CA19_9",13,24,15,24,".604",None,None),
]
# For ordinary and PSM cohorts, upper bounds are acquired counts from Fig. 1b
# and the full matched counts in S8; actual candidates are independently enumerated.
F5_TRAIN=[
 ("Bile_single_1","75.34","91.89",73,37,None),
 ("Bile_single_2","79.45","67.57",73,37,None),
 ("Bile_single_3","90.41","72.97",73,37,None),
 ("Bile_DS","90.41","97.30",73,37,"6.05"),
 ("Serum_single_1","56.64","87.32",113,71,None),
 ("Serum_single_2","83.19","69.01",113,71,None),
 ("Serum_single_3","71.68","73.24",113,71,None),
 ("Serum_DS","80.53","76.06",113,71,"4.04"),
 ("CA19_9","48.62","97.01",113,71,"2.08"),
]
S9_TRAIN=[
 ("Bile_DS","65.22","88.00",38,37,"8.40"),
 ("Serum_DS","92.11","60.53",38,38,"2.33"),
 ("CA19_9","42.11","92.11",38,38,None),
]

def verify_hash(data,sha):
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError("SHA-256 mismatch")
    return data

def get(name,folder):
    if folder is not None:
        return verify_hash((folder/name).read_bytes(),SOURCES[name])
    for i in range(3):
        try:
            req=urllib.request.Request(BASE+name,headers={"User-Agent":"Public academic verification for PMC11636852"})
            with urllib.request.urlopen(req,timeout=65) as f: d=f.read()
            return verify_hash(d,SOURCES[name])
        except (urllib.error.URLError,TimeoutError):
            if i==2: raise
            time.sleep(i+1)

def xt(x): return " ".join("".join(x.itertext()).split())
def rounded(s,d):
    return Decimal(str(s)).quantize(Decimal(10)**-d,rounding=ROUND_HALF_UP)
def dp(n,d,scale=1): return Decimal(scale)*Decimal(n)/Decimal(d)
def ae(x,p,d): return rounded(x,d)==Decimal(p)
def frac(x):
    return {"numerator":x.numerator,"denominator":x.denominator,"value":round(float(x),12)}

def validate(rows):
    out={}
    for name,tp,pos,tn,neg,p,se,sp in rows:
        exact=dp(tp+tn,pos+neg)
        if se is not None:
            assert ae(dp(tp,pos,100),se,2) and ae(dp(tn,neg,100),sp,2), (name,se,sp)
        out[name]={
          "true_positive_positive_total_true_negative_negative_total":[tp,pos,tn,neg],
          "published_accuracy":p,"same_cells_accuracy":round(float(exact),12),
          "same_cells_accuracy_matches":ae(exact,p,3),
          "balanced_accuracy":round((tp/pos+tn/neg)/2,12),
          "possible_denominator_for_fixed_correct_count_and_published_accuracy":[n for n in range(tp+tn,106) if ae(dp(tp+tn,n),p,3)],
          "same_correct_count_denominator_58":str(rounded(dp(tp+tn,58),3)) if pos+neg==57 else None,
          "possible_correct_count_over_58":[k for k in range(59) if ae(dp(k,58),p,3)] if pos+neg==57 else None,
        }
    return out

def candidates(display,lim):
    return [(k,n) for n in range(1,lim+1) for k in range(n+1) if ae(dp(k,n,100),display,2)]

def rr(tp,pos,tn,neg):
    if not (0<tp<pos): return None
    return (Fraction(tp,tp+neg-tn)/Fraction(pos-tp,pos-tp+tn))

def train(rows):
    ret={}
    for name,se,sp,mp,mn,pr in rows:
        a,b=candidates(se,mp),candidates(sp,mn)
        if name=="CA19_9" and mp==mn==38:
            # S9b's full matched ROC is explicitly n=76 (38 + 38).
            ap,bp=[v for v in a if v[1]==38],[v for v in b if v[1]==38]
        else: ap,bp=a,b
        assert len(ap)==len(bp)==1,(name,a,b)
        (t,p),(z,n)=ap[0],bp[0]
        r=rr(t,p,z,n)
        result={
         "published_sensitivity_specificity_percent":[se,sp],"all_sensitivity_specificity_integer_pair_candidates_before_fixed_full_matched_total":[a,b],"true_positive_positive_total_true_negative_negative_total":[t,p,z,n],
         "J":round(t/p+z/n-1,12),"published_RR":pr,"unadjusted_RR_from_same_operating_point":frac(r) if r else None}
        if pr is not None:
            result["same_operating_point_RR_matches"]=ae(dp(r.numerator,r.denominator),pr,2)
            result["all_candidate_tp_tn_for_reported_RR_on_fixed_denominators"]=[
                [i,j] for i in range(1,p) for j in range(n+1)
                if (h:=rr(i,p,j,n)) and ae(dp(h.numerator,h.denominator),pr,2)]
        ret[name]=result
    return ret

def runs(row):
    x=np.flatnonzero(row)
    return [a for a in np.split(x,np.flatnonzero(np.diff(x)>1)+1) if a.size]

def dark_line_locator(a, plateaus, changes, threshold):
    ink=a.max(axis=2)<threshold
    yy=[]
    for xx,yl,yh in plateaus:
        col=np.median(ink[yl:yh,xx-2:xx+3],axis=1)>.5
        inds=np.flatnonzero(col)+yl
        assert 1<=len(inds)<=3,(xx,yl,yh,inds)
        yy.append(float(np.mean(inds)))
    xx=[]
    for row,xl,xh in changes:
        lut=ink[row,xl:xh]
        sets=runs(lut); assert len(sets)==1 and 1<=len(sets[0])<=3,(row,xl,xh,sets)
        xx.append(float(xl+np.mean(sets[0])))
    return yy,xx

def grids(v,lim,tol):
    return [n for n in range(1,lim+1) if all(abs(round(x*n)/n-x)<=tol for x in v)]

def psm_curve(im, config):
    a=np.asarray(Image.open(io.BytesIO(im)).convert("RGB"))
    x0,x100,y0,y100=config["axis_pixel_0_100_then_0_100"]
    plat,step=config["horizontal_probes"],config["vertical_probes"]
    alt=[]
    for gray in [72,92,120]:
        yy,xx=dark_line_locator(a,plat,step,gray)
        sy=[(y0-y)/(y0-y100) for y in yy]; sx=[(x-x0)/(x100-x0) for x in xx]
        alt.append({"ink_threshold":gray,"y_pixels":yy,"x_turns_pixels":xx,
                    "tpr":sy,"fpr_turns":sx,
                    "positive_grids":grids(sy,config["maximum_available_positive"],.0045),
                    "negative_grids":grids(sx,config["maximum_available_negative"],.0045)})
    d=alt[1]
    pn,=d["positive_grids"]; nn,=d["negative_grids"]
    ys=[round(t*pn) for t in d["tpr"]]
    xs=[0]+[round(t*nn) for t in d["fpr_turns"]]+[nn]
    assert len(ys)==len(xs)-1 and ys[-1]==pn
    area=Fraction(sum(y*(r-l) for y,l,r in zip(ys,xs,xs[1:])),pn*nn)
    assert ae(dp(area.numerator,area.denominator),config["published_auc"],3)
    return {"config":config,"raster_profiles":alt,"integer_grid_positive_negative":[pn,nn],
            "step_tp_counts":ys,"step_fp_breaks":xs,
            "integer_curve_auc":frac(area),
            "earliest_platform_tp_over_n":frac(Fraction(ys[0],pn)),
            "best_J_among_vertical_step_upper_ends":round(max(y/pn-x/nn for y,x in zip(ys,xs)),12)}

def get_w_tables(z):
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    root=ET.fromstring(z.read("word/document.xml"))
    tables=[]
    for t in root.findall(".//"+w+"tbl"):
        tab=[["".join(x.text or "" for x in td.iter(w+"t")).strip() for td in tr.findall(w+"tc")] for tr in t.findall(w+"tr")]
        tables.append(tab)
    return root,tables,w

def demographics(root,tabs):
    tab=[[xt(c) for c in tr] for tr in root.findall(".//table-wrap[@id='Tab1']//tr")]
    assert "n = 51" in tab[1][4] and "n = 54" in tab[1][3]
    train=[[41,30],[76,37]]; val=[[29,25],[37,14]]
    nt=37+14
    male,=[r for r in tab if r and r[0]=="Male"]
    assert "37 (73.5%)"==male[5] and nt==51, male
    _,s=tabs[:2]
    d=next(x for x in s if x[0]=="dCCA")
    assert "27 (23.5%)" in d
    return {"main_table1_validation_CCA_male":{"printed":"37 (73.5%)","recomputed_percent":str(rounded(dp(37,51,100),1))},
            "supplement_table_s2_train_dCCA":{"printed":d[1],"recomputed_percent":str(rounded(dp(27,83,100),1))},
            "main_table1_sex_comparison_positive_control_pearson_Yates_p":[round(chi2_contingency(q,correction=True).pvalue,9) for q in (train,val)],
            "main_table1_sex_comparison_published":[.251,.073]}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    q=p.parse_args()
    with ThreadPoolExecutor(max_workers=3) as ex:
        fs=dict(zip(SOURCES,ex.map(lambda k:get(k,q.source_dir),SOURCES)))
    root=ET.fromstring(fs[XML])
    xlink="{http://www.w3.org/1999/xlink}href"
    for k,n in FIG.items():
        g=root.find(f".//fig[@id='Fig{k}']/graphic")
        assert g.get(xlink)==n
        Image.open(io.BytesIO(fs[n])).verify()
    assert root.find(".//supplementary-material/media").get(xlink)==DOC
    z=zipfile.ZipFile(io.BytesIO(fs[DOC]))
    a,b,w=get_w_tables(z)
    embeds={k:verify_hash(z.read(n),h) for k,(n,h) in EMBEDDED.items()}
    full=validate(F5_VALID); matched=validate(S11_VALID)
    assert len(full)==9 and sum(v["same_cells_accuracy_matches"] for v in full.values())==5
    assert [v["same_cells_accuracy_matches"] for v in matched.values()]==[True,True,False]
    c9=psm_curve(embeds["S9"],{"axis_pixel_0_100_then_0_100":[117.5,402.5,344,109],
             "horizontal_probes":[[130,143,148],[180,133,139],[270,124,130],[334,115,121],[380,106,112]],
             "vertical_probes":[[142,140,155],[132,229,246],[122,319,335],[113,338,348]],
             "maximum_available_positive":38,"maximum_available_negative":37,"published_auc":".921"})
    c11_config={"axis_pixel_0_100_then_0_100":[101.5,398.5,366.5,123],
                "horizontal_probes":[[130,175,182],[230,138,145],[355,120,126]],
                "vertical_probes":[[162,176,197],[131,284,300]],
                "maximum_available_positive":13,"maximum_available_negative":14,"published_auc":".907"}
    c11=psm_curve(embeds["S11"],c11_config)
    tr=train(F5_TRAIN); pr=train(S9_TRAIN)
    assert c9["integer_grid_positive_negative"]==[26,19] and c11["integer_grid_positive_negative"]==[13,14]
    assert pr["Bile_DS"]["true_positive_positive_total_true_negative_negative_total"]==[15,23,22,25]
    assert c9["earliest_platform_tp_over_n"]["value"]>.8
    t0=xt(root.find(".//abstract")); txt=xt(root.find(".//body"))
    assert all(x in t0 for x in ["RR = 6.05","RR = 4.04","RR = 2.08"])
    assert re.search(r"RR\s*=\s*8\.40",txt) and re.search(r"RR\s*=\s*2\.33",txt)
    pars=["".join(n.text or "" for n in o.iter(w+"t")).strip() for o in a.findall(".//"+w+"p")]
    end=next(z for z in pars if z.startswith("The primary endpoint of this study was recurrence-free survival"))
    assert "either death or CCA recurrence" in end
    recurrence={
     "Figure1_training_validation_cohort_sizes":[184,105],
     "Figure6a_training_validation_cohort_heading_sizes":[184,107],
     "Figure6a_training_validation_surgery_sizes":[83,42],
     "Figure6a_training_validation_surgical_bile_acquired":[51,25],
     "Figure6a_training_validation_lost_to_follow_up":[5,0],
     "Figure6c_and_6f_training_bile_recurrence_curves_n":49,
     "FigureS13a_and_S14a_explicit_validation_and_pooled_bile_n":[25,74],
     "FigureS14b_bile_heading":"Validation of early recurrence model with disease-free survival",
     "FigureS14b_bile_OS_axes_printed":["Overall survival","OS time (days)"],
     "FigureS14b_bile_high_low_labels_and_zero_day_risk_counts":[37,37],
     "FigureS14b_bile_OS_risk_table_low":[37,33,23,19,7,0],
     "FigureS14b_bile_OS_risk_table_high":[37,29,17,10,2,0],
     "FigureS14b_bile_log_rank_printed_p":".002",
     "FigureS14b_bile_risk_time_grid_days":[0,180,360,540,720,900],
     "FigureS13a_validation_only_bile_OS_720_day_total_all_three_markers":[0,0,0],
     "FigureS13a_marked_all_cohorts_bile_OS_total_risk_tables":[[74,69,61,44,16,0],[74,68,57,44,16,0],[74,68,57,44,16,0]],
     "FigureS14a_marked_all_cohorts_bile_RFS_total_risk_tables":[[74,61,40,29,9,0],[74,61,40,29,9,0],[74,62,40,29,9,0]],
     "FigureS19_bile_model_n_and_events":[74,46],
     "FigureS19_serum_model_n_and_events":[78,46],
     "training_bile_followed_plus_validation_bile":49+25,
     "min_extra_rows_if_74_were_training_bile_and_only_51_acquired":74-51,
     "Figure6g_and_S14b_serum_RFS_shared_risk_table_low":[21,21,13,9,0],
     "Figure6g_and_S14b_serum_RFS_shared_risk_table_high":[21,15,10,7,0],
     "Figure6g_and_S14b_serum_log_rank_p":".046"}
    oslabel_total=list(map(sum,zip(recurrence["FigureS14b_bile_OS_risk_table_low"],recurrence["FigureS14b_bile_OS_risk_table_high"])))
    recurrence["FigureS14b_bile_total_risk_table_despite_OS_labels"]=oslabel_total
    for compar in ["FigureS13a_marked_all_cohorts_bile_OS_total_risk_tables","FigureS14a_marked_all_cohorts_bile_RFS_total_risk_tables"]:
        recurrence[compar+"_times_matching_s14b"]=[sum(a==b for a,b in zip(oslabel_total,k)) for k in recurrence[compar]]
    out={"DOI":"10.1038/s41392-024-01814-3","source_sha256":SOURCES,"supplement_exact_image_paths_and_sha256":EMBEDDED,
         "recurrence_aggregation":recurrence,"Figure5f_main_validation":full,"Figure5f_unmatched_training":tr,
         "FigureS9c_matched_training_article_vs_fixed_threshold":pr,"FigureS11c_matched_validation":matched,
         "FigureS9a_matched_training_Bile_ROC":c9,"FigureS11a_matched_validation_Bile_ROC_positive_control":c11,
         "baseline_positive_controls":demographics(root,b)}
    print(json.dumps(out,ensure_ascii=False,indent=2))
if __name__=="__main__": main()
