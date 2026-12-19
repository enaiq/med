#!/usr/bin/env python3
"""Match the two printed P values and recompute log-rank from displayed event steps.

Usage: python3 verify.py --cache .audit-source
Requires PyMuPDF and Pillow for the check on the original PDF's native image stream.
No patient-level source files are downloaded or produced.
"""
import argparse
import hashlib
import itertools
import json
import math
import pathlib
import re
import statistics
import urllib.request
import xml.etree.ElementTree as ET
from io import BytesIO

import fitz
from PIL import Image

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC7921665.1/"
SOURCES={
 "PDF":("PMC7921665.1.pdf","a894025ad59059d74b4ccea66bdcaefe84621d6685b14df26fcd827c95ab351a"),
 "JATS":("PMC7921665.1.xml","dfc2a607af02a490fc693b81ea05b9fca0085385e1352477a22ebb0a19ffdbeb"),
 "Fig 1 archive JPG":("41368_2021_111_Fig1_HTML.jpg","2a25951c7b496a1a1a99ef1e058a5887e9dc8c00a8f462c1da71a71f074f4046"),
}
XREF=59
XREF_DIGEST="4bcf11c5f89fe6b17b6c119b1ddd8644e550685bd220c43f01c23001e5ac5188"
# Measured positions are horizontal plot pixels of the native PDF image (not
# times or identities from a clinical record). A repeated x means a tied pair.
HIGH_EVENTS=[19,21,24,24,26,29,29,34,36,41,67,72,74,82,108,118,138]
LOW_EVENTS=[21,39,65,67]
HIGH_CENSORS=[78,201]
LOW_CENSORS=[219,232,242,247,265]
# Rectangular windows on flat portions of each published line. Red censor ticks
# are excluded when retrieving the curve's Y coordinate.
REGIONS={
 "blue":[(11,16,32,41),(43,64,168,179),(68,70,181,192),
         (77,80,211,219),(87,105,227,237),(111,115,244,252),
         (121,135,260,270),(141,193,276,286)],
 "red":[(28,35,62,71),(42,61,90,100),(78,210,149,157)],
}

def content(path, name, sha):
    dest=path/name
    if dest.is_file():
        b=dest.read_bytes()
    else:
        req=urllib.request.Request(BASE+name,headers={"User-Agent":"ResearchIntegrityCheck/1.0"})
        with urllib.request.urlopen(req,timeout=45) as r:
            b=r.read()
        if hashlib.sha256(b).hexdigest()!=sha:
            raise ValueError("Original version changed: "+BASE+name)
        path.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(b)
    if hashlib.sha256(b).hexdigest()!=sha:
        raise ValueError("Unexpected local version: "+str(dest))
    return b

def occupied(im,kind,x,y):
    r,g,b=im.getpixel((x,y))
    if kind=="red":
        return r-g>32 and r-b>22 and r>=60 and g<115
    if kind=="blue":
        return b-r>23 and b-g>30 and r<110 and g<110
    return max(r,g,b)<70

def steps(im):
    out={}
    for k,rs in REGIONS.items():
        out[k]=[]
        for l,r,t,b in rs:
            coords=[y for x in range(l,r+1) for y in range(t,b+1) if occupied(im,k,x,y)]
            assert len(coords)>4
            out[k].append({"xy_box_inclusive":[l,t,r,b],"median_y":statistics.median(coords),"pixels":len(coords)})
    marks=[]
    for x in LOW_CENSORS:
        pts=[[ix,iy] for ix in range(x-2,x+3) for iy in range(147,153) if occupied(im,"black",ix,iy)]
        assert len(pts)>2
        marks.append({"x":x,"dark_pixels_in_narrow_tick_window":len(pts)})
    return out,marks

def transforms(red,blue,high_n=19,low_n=9):
    # Vertical contraction is obtained from plateaus, not fitted to either P.
    # Readout-dependent skin of the plotted curve accounts for ~pixel rounding.
    surv=[(1.0,blue[0]["median_y"])]
    for d,p in zip([10,11,13],blue[1:4]):
        surv.append((1-d/high_n,p["median_y"]))
    for d,p in zip([1,2,3,4],blue[4:]):
        surv.append((((high_n-13)/high_n)*(1-d/(high_n-14)),p["median_y"]))
    for d,p in zip([1,2,4],red):
        surv.append((1-d/low_n,p["median_y"]))
    mb=statistics.mean(s for s,y in surv);ma=statistics.mean(y for s,y in surv)
    sc=sum((s-mb)*(y-ma) for s,y in surv)/sum((s-mb)**2 for s,y in surv)
    y0=ma-sc*mb
    err=[abs(y-(y0+sc*s)) for s,y in surv]
    return {"derived_affine_y_at_survival_zero":y0,"slope_pixels_per_fraction":sc,
            "plateau_abs_residuals_px":err,"max_abs_residual_pixels":max(err)}

def logrank(eh,el,ch,cl, cut=None):
    e=[]
    for field,number in ((eh,1),(el,2),(ch,3),(cl,4)):
        for x in field:
            if cut is not None and x>cut:
                continue
            e.append((x,number))
    h,l=19,9
    score=var=0.0
    for q in sorted({v for v,_ in e}):
        tod=[code for x,code in e if q==x]
        dh,dl,zh,zl=(tod.count(j) for j in range(1,5))
        d=dh+dl;n=h+l
        if d:
            score+=dh-d*h/n
            if n>1:var+=d*h*l*(n-d)/(n*n*(n-1))
        h-=dh+zh;l-=dl+zl
        assert min(h,l)>=0
    return {"observed_minus_expected_high_event_score":score,"variance":var,
            "P_two_sided":math.erfc(abs(score)/math.sqrt(2*var))}

def run(path):
    a={k:content(path,*v) for k,v in SOURCES.items()}
    doc=fitz.open(stream=a["PDF"],filetype="pdf")
    page=doc[1]
    b={"figure":None,"prose":None}
    for s in page.get_text("blocks"):
        raw=s[4]
        if re.search(r"^\s*P\s*=\s*0\.028\s*2\s*$",raw):
            b["figure"]={"page":2,"P":.0282,"bbox_pts":list(s[:4])}
        if "log-rank" in raw and re.search(r"0\.002\s*82",raw):
            b["prose"]={"page":2,"P":.00282,"text_block_bbox_pts":list(s[:4])}
    assert all(b.values())
    j=ET.fromstring(a["JATS"])
    ss=[" ".join(" ".join(p.itertext()).split()) for p in j.findall(".//body//p")]
    assert any("log-rank test, P = 0.002 82" in p and "1e" in p for p in ss)
    x=doc.extract_image(XREF)
    assert XREF in [t[0] for t in page.get_images(full=True)]
    assert hashlib.sha256(x["image"]).hexdigest()==XREF_DIGEST
    im=Image.open(BytesIO(x["image"])).convert("RGB")
    assert im.size==(390,316)
    windows,marks=steps(im)
    fit=transforms(windows["red"],windows["blue"])
    alt=[dict(high=h,low=l,max_abs_residual_pixels=transforms(windows["red"],windows["blue"],h,l)["max_abs_residual_pixels"])
         for h,l in itertools.product(range(19,22),range(9,12)) if h+l<=30]
    assert min(q["max_abs_residual_pixels"] for q in alt if (q["high"],q["low"])!=(19,9))>4.7
    assert fit["max_abs_residual_pixels"]<.33,fit
    main=logrank(HIGH_EVENTS,LOW_EVENTS,HIGH_CENSORS,LOW_CENSORS)
    assert round(main["P_two_sided"],4)==.0282
    variants=[]
    for dz,dw,ds,dt in itertools.product((-.5,0,.5),(-.5,0,.5),(0,1),(0,1)):
        events=[19,21+dz,24-ds,24+ds,26,29-dt,29+dt,34,36,41,67+dw,72,74,82,108,118,138]
        variants.append(logrank(events,LOW_EVENTS,HIGH_CENSORS,LOW_CENSORS)["P_two_sided"])
    cut=7+(67.5-7)*60/24
    full_to_5y=logrank(HIGH_EVENTS,LOW_EVENTS,HIGH_CENSORS,LOW_CENSORS,cut=cut)
    assert main==full_to_5y
    return {"sources":{k:{"url":BASE+v[0],"sha256":v[1]} for k,v in SOURCES.items()},
            "printed_P":b,
            "native_figure_1e":{"page":2,"xref":XREF,"encoded_sha256":XREF_DIGEST,"width":im.width,"height":im.height,
                                "plot_bbox_in_pdf_points":list(page.get_image_rects(XREF)[0])},
            "native_curve_windows":windows,"native_red_censor_marker_check":marks,
            "parsimonious_step_coding_high_low":{"initial_risk":[19,9],"deaths":[len(HIGH_EVENTS),len(LOW_EVENTS)],
                                                 "censor_marks":[len(HIGH_CENSORS),len(LOW_CENSORS)]},
            "per_group_event_xs":{"high":HIGH_EVENTS,"low":LOW_EVENTS},"per_group_censor_xs":{"high":HIGH_CENSORS,"low":LOW_CENSORS},
            "vertical_plateau_affine_fit":fit,"alternative_initial_risk_sizes_common_affine_fit":alt,"two_sided_logrank_main":main,
            "near_tie_sensitivity":{"scenarios":len(variants),"P_min":min(variants),"P_max":max(variants)},
            "five_year_comparison":{"zero_months_x":7,"month24_x":67.5,"month60_x":cut,
                                    "last_visible_event_month":(max(HIGH_EVENTS+LOW_EVENTS)-7)*24/(67.5-7),
                                    "logrank":full_to_5y}}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=pathlib.Path,default=pathlib.Path(".audit-source"))
    print(json.dumps(run(p.parse_args().cache),ensure_ascii=False,indent=2))
