#!/usr/bin/env python3
"""Compare both histograms in Figure 1B and the official OASIS-1 age distribution."""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

from verify import source, workbook
from verify_mr import PDF_URL, PDF_SHA, paper

AGES=np.arange(5,95)
ANCHOR_X=np.interp(AGES,[5,94],[135,1763])
CENTER_OFFSET=(-2,0,2)
COLOR_RADIUS=(28,33,38)

def digitize(pixels,legend_rows, y_start, y_end, scale):
    colors=np.array([np.median(pixels[y-8:y+8,1490:1525].reshape(-1,3),axis=0) for y in legend_rows])
    trials=[]
    for dx in CENTER_OFFSET:
        for cap in COLOR_RADIUS:
            bins=[]
            for x0 in ANCHOR_X:
                x=round(x0)+dx
                is_legend_x=int(x>=1470)
                col=pixels[y_start[is_legend_x]:y_end[is_legend_x],x-3:x+4].mean(axis=1)
                dist=np.linalg.norm(col[:,None,:]-colors[None,:,:],axis=2)
                labels=dist.argmin(axis=1)[dist.min(axis=1)<cap]
                bins.append(np.rint(np.bincount(labels,minlength=len(colors))/scale).astype(int))
            trials.append(np.asarray(bins))
    return np.asarray(trials),colors

def info(v):
    avg=np.average(AGES,weights=v)
    return {"count":int(sum(v)), "age_range":[int(AGES[v>0].min()),int(AGES[v>0].max())],
            "age_mean_from_integer_axis":float(avg),
            "age_sd_population_from_integer_axis":float(np.sqrt(np.average((AGES-avg)**2,weights=v))),
            "below_axis_60_count":int(sum(v[AGES<60]))}

def compare(oasis,b):
    R=list(workbook(oasis).values)
    head=R[0]; selected=[]
    for r in R[1:]:
        sid=r[head.index("ID")]
        if sid and sid.endswith("_MR1"):
            selected.append((sid,r[head.index("Age")],r[head.index("CDR")]))
    assert len(selected)==len({r[0] for r in selected})==416
    out={}
    for label,rs in {"full_first_visit":selected,
                  "zero_or_blank_cdr_first_visit":[r for r in selected if r[2] in (0,None)]}.items():
        C=Counter(r[1] for r in rs)
        v=np.array([C[a] for a in AGES])
        out[label]={"n_in_5_94_window":int(sum(v)), "count_by_axis_age":v.tolist(),
                    "comparison_to_five_legend_colors":
                        [{"pearson_r":float(np.corrcoef(v,x)[1,0]),"l1_age_count_difference":int(np.abs(v-x).sum()),
                          "identical_age_bins":int(np.sum(v==x)),
                          "excess_in_bars":int(np.maximum(x-v,0).sum()),"deficit_in_bars":int(np.maximum(v-x,0).sum())}
                         for x in b.T]}
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    doc=fitz.open(stream=paper(args.source_dir),filetype="pdf")
    page=doc[3]
    assert "Workflow for brain age prediction" in page.get_text()
    assert len(page.get_images(full=True))==1
    raw=doc.extract_image(page.get_images(full=True)[0][0])["image"]
    img=Image.open(BytesIO(raw)).convert("RGB")
    assert img.size==(4120,3504)
    crop_down=(197,2741,2075,3474); crop_up=(197,1995,2075,2741)
    down=np.asarray(img.crop(crop_down),dtype=int); up=np.asarray(img.crop(crop_up),dtype=int)
    bd,palette= digitize(down,[420,482,541,602,665],(46,46),(707,387),9.55)
    tp,palette2= digitize(up,[70,122],(27,145),(713,713),9.84)
    B,T=bd[4],tp[4]
    assert (B.sum(axis=0)==[228,310,489,315,563]).all()
    assert (T.sum(axis=0)==[1097,808]).all()
    assert (B.sum(axis=1)==T.sum(axis=1)).all()
    counts=[]
    for i,(d,t) in enumerate(zip(bd,tp)):
        counts.append({"center_shift":CENTER_OFFSET[i//3],"color_distance_threshold":COLOR_RADIUS[i%3],
                       "bottom_column_total":d.sum(axis=0).tolist(),"top_column_total":t.sum(axis=0).tolist(),
                       "identical_total_bars":int(np.sum(t.sum(axis=1)==d.sum(axis=1)))})
    res={"published_pdf_url":PDF_URL,"published_pdf_sha256":PDF_SHA,"embedded_image_sha256":sha256(raw).hexdigest(),
         "image_shape_wh":[4120,3504],"age_axis_integer_values":AGES.tolist(),"bottom_crop_xyxy":crop_down,
         "top_crop_xyxy":crop_up,"bottom_legend":["CBIC","IXI","SALD","OASIS","AIBL"],"top_legend":["Female","Male"],
         "bottom_legend_rgb":palette.tolist(),"top_legend_rgb":palette2.tolist(),
         "bottom_colors_summary":[info(j) for j in B.T],"top_colors_summary":[info(j) for j in T.T],
         "bottom_color_counts_by_age":B.tolist(),"top_color_counts_by_age":T.tolist(),"geometry_controls":counts,
         "oasis_first_visit_aggregate_comparison_to_bottom_legend":compare(source("oasis.xlsx",args.source_dir),B)}
    print(json.dumps(res,indent=2,ensure_ascii=False,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
