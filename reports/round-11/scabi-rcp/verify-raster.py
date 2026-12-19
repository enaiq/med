"""Conservative separately visible green circles in original SCABI RCP plots.

Usage: python3 verify-raster.py original.pdf ALZ-21-e14536-s001.docx
Needs Poppler's pdfimages and Pillow; no OCR, color enhancement or coordinate warping.
"""
from pathlib import Path
from PIL import Image
import io
import json
import subprocess
import sys
import tempfile
import zipfile

def components(img,box,threshold):
    x0,y0,x1,y1=box
    d_rg,d_bg=threshold
    px=img.load()
    remaining={
        (x,y) for y in range(y0,y1) for x in range(x0,x1)
        if (g:=px[x,y][1])>=130 and g-px[x,y][0]>d_rg and g-px[x,y][2]>d_bg
    }
    sol=[]
    while remaining:
        team=[remaining.pop()]
        for x,y in team:
            for i in (-1,0,1):
                for j in (-1,0,1):
                    u=x+i,y+j
                    if u in remaining:
                        remaining.remove(u)
                        team.append(u)
        xs,ys=zip(*team)
        w,h=max(xs)-min(xs)+1,max(ys)-min(ys)+1
        if len(team)>=10 and 3<=w<=12 and 3<=h<=12:
            sol.append((sum(xs)/len(xs),sum(ys)/len(ys),len(team)))
    return sorted(sol,key=lambda r:(r[1],r[0]))

def scan(img,rect,axis_y,axis_x=None):
    # Coordinate axes were read from co-located printed plot labels and lines.
    a,b=axis_y[:2]
    slope=(b[1]-a[1])/(b[0]-a[0])
    set_margin=2.2*abs(slope)
    rows=[]
    for x,y,no in components(img,rect,(28,14)):
        val=a[1]+(y-a[0])*slope
        if not (0.059+set_margin<=val<=0.072-set_margin): continue
        row={"center_x_y_px":[round(x,3),round(y,3)],
             "green_pixels":no,
             "CSF_ratio_approx":round(val,6),
             "ratio_min_max_within_2_2px":[round(val-set_margin,6),round(val+set_margin,6)]}
        if axis_x:
            c,d=axis_x[:2]
            xslope=(d[1]-c[1])/(d[0]-c[0])
            xv=c[1]+(x-c[0])*xslope
            m=2.5*abs(xslope)+0.0005 # includes uncertainty in printed plasma cutoff
            row.update(plasma_pTau217_approx_pg_ml=round(xv,6),
                       pTau217_side_of_locked_0_242=("above" if xv-m>0.242 else
                                                     "below" if xv+m<0.242 else "boundary"))
        rows.append(row)
    return {"shape":list(img.size),"inspected_rectangle_px":rect,"y_grid_anchors_px_and_ratio":axis_y,
            "x_grid_anchors_px_and_concentration":axis_x, "dots":rows}

pdf,docx=[Path(a).resolve() for a in sys.argv[1:]]
with tempfile.TemporaryDirectory() as w:
    prefix=Path(w)/"panel"
    subprocess.run(["pdfimages","-f","10","-l","10","-png",pdf,prefix],check=True)
    f=Image.open(str(prefix)+"-000.png").convert("RGB")
with zipfile.ZipFile(docx) as z:
    L=Image.open(io.BytesIO(z.read("word/media/image1.png"))).convert("RGB")
assert f.size==(2100,1380) and L.size==(1595,1270)
A=scan(f,[1458,677,1910,736],[[575,0.10],[652,0.08],[729,0.06],[806,0.04]])
B=scan(L,[1245,768,1555,807],[[747.5,0.08],[800.5,0.06],[853.5,0.04]],
       [[1243.5,0.0],[1341.5,0.5],[1439.5,1.0],[1537.5,1.5]])
out={"source_fig3F":A,"supplemental_fig_L":B,
     "lower_bound_no_cross_panel_addition":{
        "number_of_published_negative_green_symbols_F_with_FDA_likely_positive_CSF_ratio":len(A["dots"]),
        "separately_visible_negative_green_groups_L_above_locked_plasma_cut":sum(r["pTau217_side_of_locked_0_242"]=="above" for r in B["dots"]),
        "separately_visible_negative_green_groups_L_below_locked_plasma_cut":sum(r["pTau217_side_of_locked_0_242"]=="below" for r in B["dots"])}}
print(json.dumps(out,ensure_ascii=False,indent=2))
