#!/usr/bin/env python3
"""R73: published score ranges, figure readback, ROC-pair bounds (no individual data)."""
import argparse
import concurrent.futures
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import itertools
import json
import math
from pathlib import Path
import re
from statistics import mean, median, variance
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from PIL import Image

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8185867.1/"
RAW = [
  [
    "PMC8185867.1.xml",
    117455,
    "c88cf750501fd66ce0ff4ab5ecd4a1546245f826ad050dbc5c59b51c8e07c5da"
  ],
  [
    "cbm-18-517-g005.jpg",
    120197,
    "8b46ec7fcdb9162b3fab7450f6fbd045411c71769f3256b20c8958d8cdb2689c"
  ],
  [
    "cbm-18-517-g006.jpg",
    94380,
    "16d7ef563e2bc377090fcb9e9ec7e8066df1d8676a816c56bf9a90077608dd22"
  ],
  [
    "cbm-18-517-g007.jpg",
    69583,
    "bb134b99a639399d94a48b033ba752d40fbf0250536c30bdf405bc67095bde65"
  ]
]


def source(entry, folder):
    name, size, digest = entry
    if folder:
        body = (folder / name).read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(Request(BASE + name, headers={"User-Agent": "Med-repro/1.0"}), timeout=35) as fh:
                    body = fh.read()
                break
            except OSError:
                if attempt == 2:
                    raise
    if len(body) != size or sha256(body).hexdigest() != digest:
        raise ValueError("Wrong source version: " + name)
    return body


def txt(el):
    return " ".join("".join(el.itertext()).split())


def source_table(xml):
    doc = ET.fromstring(xml)
    assert "10.20892/j.issn.2095-3941.2020.0648" in tuple(a.text for a in doc.findall(".//article-id"))
    t = doc.find(".//table-wrap[@id='tb002']")
    columns = [txt(x) for x in t.findall(".//thead/tr/*")]
    assert all(s in columns for s in ("5-year OS", "Surviving (%)", "Dead (%)"))
    rows = [[txt(x) for x in r.findall("td")] for r in t.findall(".//tbody/tr")]

    def section(label, n):
        start = next(i for i, r in enumerate(rows) if r[0] == label)
        ans = {}
        for cat, total, alive, dead, *_ in rows[start+1:start+1+n]:
            k, a, d = (int(re.match(r"\d+", s)[0]) for s in (total, alive, dead))
            assert k == a+d
            ans[cat] = [d, a]
        return ans

    stage = section("TNM stage", 4)
    distant = section("Distant metastasis", 2)
    nse = section("NSE (μg/L)", 2)
    assert list(stage) == ["I","II","III","IV"]
    assert [sum(a) for a in zip(*stage.values())] == [69,102]
    assert [sum(a) for a in zip(*distant.values())] == [69,102]
    s = next(a for a in doc.findall(".//sec") if a.findtext("title") == "Performance of the immune-serum scoring system in stratifying patient risk")
    s = txt(s)
    w = [int(k) for k in re.findall(r"\d+", re.search(r"stages I, II, III, and IV corresponded to ([^.]+?) points",s)[1])]
    a, b = [int(x) for x in re.findall(r"corresponded to (\d+) points", s)[0:2]]
    rest = [int(x) for x in re.findall(r"\d+",re.search(r"corresponded to (5, 20, 8, and 26) points",s)[1])]
    assert "After 50 was used as the cutoff" in s and "60 and 120 were selected" in s
    assert tuple(w) == (0,33,65,100)
    calibration = txt(next(x for x in doc.findall(".//sec") if x.findtext("title") == "Construction and calibration of the prognostic nomogram"))
    assert "multivariate logistic regression model" in calibration and "in the validation cohort" in calibration
    jj = txt(doc.find(".//fig[@id='fg007']"))
    assert "120" in jj and "all patients" in jj and "receiver operating characteristic" in jj.lower()
    m = txt(next(x for x in doc.findall(".//sec") if x.findtext("title") == "Patients and tissue specimens"))
    assert "1–72 months" in m and "68 months" in m and "(8th edition)" in m
    return stage,distant,nse,w,[a,b]+rest


def color(px,name):
    r,g,b = px
    if name == "blue": return b>r+28 and b>g+19
    if name == "green": return g>r+21 and g>b+16
    if name == "red": return r>g+37 and r>b+29
    raise ValueError(name)


def fig6_colors(im):
    # Open plot interiors; bounds deliberately exclude legends, labels and the axes.
    boxes = {"I":[550,23,725,142],"II":[50,278,238,416],"III":[301,278,469,413],"IV":[550,279,715,412]}
    ans={}
    for k, box in boxes.items():
        c=im.crop(box)
        ans[k]={"box_xyxy_half_open":box}
        for nm in ["blue","red"]:
            ans[k][nm+"_pixels"]=sum(color(c.getpixel((x,y)),nm) for y in range(c.height) for x in range(c.width))
    assert all(min(a["blue_pixels"],a["red_pixels"]) > 100 for a in ans.values())
    return ans


def auc(FP_TP, P, N):
    assert FP_TP[0] == (0,0) and FP_TP[-1] == (N,P)
    assert all(a[0]<=b[0] and a[1]<=b[1] for a,b in zip(FP_TP,FP_TP[1:]))
    return Fraction(sum((b[0]-a[0])*(a[1]+b[1]) for a,b in zip(FP_TP,FP_TP[1:])), 2*N*P)


def cf(v):
    return sum(x[0] for x in v),sum(x[1] for x in v)


def corners_from_groups(groups):
    P,N=cf(groups)
    ans=[(0,0)]
    for d,a in reversed(groups):
        ans.append((ans[-1][0]+a,ans[-1][1]+d))
    assert ans[-1] == (N,P)
    return ans


def groups_from_corners(a):
    return [(y1-y0,x1-x0) for (x0,y0),(x1,y1) in reversed(list(zip(a,a[1:])))]


def curve_centers(im,name):
    cols={}
    for x in range(457,725):
        ys = [y for y in range(3, 215 if x<550 else 125) if color(im.getpixel((x,y)),name)]
        if ys:
            cols[x]=median(ys)
    assert len(cols)>255
    return cols


def rmse(xys, corners, axis, P, N):
    x0,y0,x1,y1=axis
    pts=[(x0+(x1-x0)*i/N,y0+(y1-y0)*j/P) for i,j in corners]
    s=[]; j=0
    for x,y in xys.items():
        while j+1 < len(pts) and x > pts[j+1][0]:
            j+=1
        if j+1==len(pts): break
        lx,ly=pts[j]; rx,ry=pts[j+1]
        if lx<=x<=rx and rx>lx:
            s.append((y-(ly+(ry-ly)*(x-lx)/(rx-lx)))**2)
    return math.sqrt(mean(s))


def integer_roc(im, stage_groups):
    P,N=cf(stage_groups)
    axis=(449.0,332.0,771.0,6.0) # fixed centers of zero and full-unit axes in original JPEG
    blue=curve_centers(im,"blue")
    green=curve_centers(im,"green")
    sg=corners_from_groups(stage_groups)
    assert rmse(green,sg,axis,P,N) < 1.5
    # Search a broad grid around both blue turning points (as visible in the source).
    candidatos=[]
    for x,y,u,v in itertools.product(range(0,5),range(32,39),range(14,21),range(52,61)):
        a=[(0,0),(x,y),(u,v),(N,P)]
        candidatos.append(a)
    fit=sorted((rmse(blue,a,axis,P,N),a,auc(a,P,N)) for a in candidatos)
    best=fit[0][1]
    # Adjacent 1px calibration perturbations; matching published AUC to three decimals.
    match=lambda A: Fraction(8605,10000)<=A<Fraction(8615,10000)
    runs={}
    for offsets in itertools.product((-1,0,1),repeat=4):
        ar=tuple(a+b for a,b in zip(axis,offsets))
        r,a=min((rmse(blue,a,ar,P,N),a) for _,a,A in fit if match(A))
        key=str(a[1:3])
        groups=groups_from_corners(a)
        if key not in runs:
            runs[key]={"n":0,"best_rmse":1e9,"max_best_rmse":0.0,
                       "three_group_death_survival":groups, "auc":float(auc(a,P,N)),
                       "minimum_paired_DeLong_P":delong_bounds(stage_groups,groups)["minimum_P_same_order"]["P_two_sided"]}
        val=runs[key]
        val["n"]+=1
        val["best_rmse"]=min(val["best_rmse"],r)
        val["max_best_rmse"]=max(val["max_best_rmse"],r)
    assert best == [(0,0),(1,35),(17,56),(102,69)]
    assert match(fit[0][2])
    tail={}
    # Final visible horizontal segment of the three Figure 7A curves.
    for name, l, r, lo, hi in (("blue",315,331,61,74),("green",315,331,186,197),("red",290,298,301,314)):
        ys=[y for x in range(l,r) for y in range(lo,hi) if color(im.getpixel((x,y)),name)]
        tail[name]={"y_median":median(ys),"pixel_count":len(ys),"survival_estimate":(316-median(ys))/286}
    return best,{
      "origin_full_unit_xy":axis,"blue_green_useful_columns":[len(blue),len(green)],
      "stage_control_corners_FP_TP":sg,"stage_control_rmse_px":rmse(green,sg,axis,P,N),
      "stage_auc":float(auc(sg,P,N)),
      "grid_candidates":len(candidatos),
      "combined_best_corners_FP_TP":best,"combined_auc":float(auc(best,P,N)),
      "combined_best_five_coordinate_fits":[{"rmse_px":r,"corners_FP_TP":a,"auc":float(A)} for r,a,A in fit[:5]],
      "rounding_constrained_best_by_axis_perturbations":runs,"figure_7A_tail_plateaus":tail
    }


def delong_bounds(a,b):
    # Paired DeLong variance contributions. Within endpoint strata, rearrangement
    # gives sharp extremes over all unspecified same-subject pairings.
    def infl(v):
        P,N=cf(v)
        d,s=zip(*v)
        ac=sorted([(sum(s[:i])+a/2)/N for i,a in enumerate(s) for _ in range(d[i])])
        bc=sorted([(sum(d[i+1:])+a/2)/P for i,a in enumerate(d) for _ in range(s[i])])
        return ac,bc
    xx=infl(a); yy=infl(b)
    difference=mean(yy[0])-mean(xx[0])
    assert abs(difference-(mean(yy[1])-mean(xx[1]))) < 1e-12
    v=[]
    for reverse in (False, True):
        parts=[variance(c-d for c,d in zip(y,x[::-1] if reverse else x))/len(x) for x,y in zip(xx,yy)]
        se=math.sqrt(sum(parts))
        v.append({"case_variance_over_P":parts[0],"control_variance_over_N":parts[1],
                  "standard_error":se,"z":difference/se,"P_two_sided":math.erfc(difference/(se*math.sqrt(2)))})
    return {"auc_difference":difference,"minimum_P_same_order":v[0],"maximum_P_opposite_order":v[1]}


def ruler(im):
    # The small p tick stems extend down from the two probability rules.
    # Use 7 columns around each readily identifiable tick, and the three stem rows.
    guides={
       "2_year":[400,[.95,.90,.80,.70,.60,.50,.40,.30,.20],[341,414,489,537,573,603,632,660,689]],
       "5_year":[436,[.90,.80,.70,.60,.50,.40,.30,.20,.10,.05],[252,327,375,411,441,469,497,527,563,590]],
    }

    def fit(x,z):
        m=mean(x); q=mean(z)
        a=sum((u-m)*(v-q) for u,v in zip(x,z))/sum((u-m)**2 for u in x)
        b=q-a*m
        err=[abs(y-(a*p+b)) for p,y in zip(x,z)]
        return {"slope_px":a,"intercept_px":b,"rmse_px":math.sqrt(mean(e*e for e in err)),"max_abs_error_px":max(err)}

    out={}
    for k,(y,ps,guidance) in guides.items():
        xx=[]
        for x in guidance:
            darkness={u:sum(255-min(im.getpixel((u,z))) for z in range(y+1,y+5)) for u in range(x-3,x+4)}
            xx.append(round(mean(u for u,v in darkness.items() if v==max(darkness.values())),5))
        z1=[math.log(-math.log(p)) for p in ps]
        z2=[math.log((1-p)/p) for p in ps]
        out[k]={"center_row":y,"probabilities":ps,"tick_x_px":xx,"log_negative_log":fit(z1,xx),"logit_death":fit(z2,xx)}
    assert all(x["log_negative_log"]["rmse_px"] < 2.0 < x["logit_death"]["rmse_px"] for x in out.values())
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir",type=Path,help="directory with original JATS and three original JPEGs")
    args=parser.parse_args()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        raw=list(pool.map(lambda r: source(r,args.source_dir),RAW))
    image=lambda k:Image.open(BytesIO(raw[k])).convert("RGB")
    stage,distant,nse,w,other=source_table(raw[0])
    rs=list(stage.values())
    sums=sorted(sum(x*y for x,y in zip(bits,other)) for bits in itertools.product((0,1),repeat=6))
    low=lambda arr,t:sum(x<=t for x in arr)
    score={k:{"stage_points":i,"stage_n":sum(stage[k]),"full_range":[min(sums)+i,max(sums)+i],
              "full_combinations_le50":low([i+j for j in sums],50),"six_only_combinations_le50":low(sums,50),
              "cutoff_on_full_scale_if_six_only_le50":i+50} for k,i in zip(stage,w)}
    assert score["III"]["full_combinations_le50"] == score["IV"]["full_combinations_le50"] == 0
    blue,roc=integer_roc(image(3),rs)
    combined=groups_from_corners(blue)
    high=[sum(pair) for pair in zip(*rs[2:])]
    assert high[0]>combined[2][0] and high[1]>combined[2][1]
    stageS4=rs[-1]
    res={
     "table_2":{"ordered_stage_death_survival":stage,"distant_metastasis_death_survival":distant,"NSE_death_survival":nse,
                "below_IV_if_distant_positive_lower_bounds_death_survival":[a-b for a,b in zip(distant["Present"],stageS4)]},
     "figure_6":{"six_point_increments":other,"six_binary_patterns":len(sums),"stage_score_arithmetic":score,
                 "plot_series_pixel_counts":fig6_colors(image(2))},
     "figure_7":roc|{"inferred_three_group_death_survival_low_mid_high":combined,
                       "minimum_high_group_if_readd_same_TNM_death_survival":high,
                       "lower_group_if_readd_same_TNM_subset_stage_I_death_survival_maxima":rs[0],
                       "DeLong_paired_bounds_conditional":delong_bounds(rs,combined)},
     "figure_5A_rulers":ruler(image(1))
    }
    print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
