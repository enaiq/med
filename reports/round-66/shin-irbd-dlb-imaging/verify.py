#!/usr/bin/env python3
"""Audit public aggregate tables and plots for DOI 10.1186/s40035-023-00356-y."""
import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from itertools import combinations
import io
from pathlib import Path
import re
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy import stats, ndimage, optimize
from PIL import Image
import fitz

ROOT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10201719.1/"
XML = "PMC10201719.1.xml"
PDF = "PMC10201719.1.pdf"
SUPP = "40035_2023_356_MOESM1_ESM.docx"
HERE = Path(__file__).resolve().parent


def source(name, path):
    meta = json.loads((HERE / "sources.json").read_text())["inputs"][name]
    b = path.joinpath(name).read_bytes() if path else urlopen(meta["url"], timeout=35).read()
    if hashlib.sha256(b).hexdigest() != meta["sha256"]:
        raise ValueError(f"source bytes changed: {name}")
    return b


def tidy(x):
    return re.sub(r"\s+", " ", x).strip()


def cell(t):
    return tidy("".join(t.itertext()))

def rows(root, id):
    return [[cell(j) for j in i] for i in root.find(f".//table-wrap[@id='{id}']").findall(".//tbody/tr")]


def decimal(s):
    s = s.replace("–", "-").replace("−", "-").replace(" ", "").replace("×10", "e")
    return Decimal(s)


def interval(s):
    d = decimal(s)
    h = Decimal(5).scaleb(d.as_tuple().exponent - 1)
    return d-h, d+h


def fits_float(x, s, scale=1):
    a,b = interval(s)
    return float(a/scale)-1e-12 <= x <= float(b/scale)+1e-12


def fits_frac(x, s, scale=1):
    a,b = interval(s)
    return Fraction(a/scale) <= x < Fraction(b/scale)


def t_p(r,n,k):
    df=n-k-2
    return float(2*stats.t.sf(abs(r)*np.sqrt(df/(1.-r*r)),df))


def interval_p(r,n,k):
    e1,e2 = map(float,interval(r))
    low,high = sorted((abs(e1),abs(e2)))
    if e1*e2<=0:
        low=0.
    return t_p(high,n,k),t_p(low,n,k)


def n_compatible(r,p,k,nmax):
    if r == "N.A" or p == "N.A":
        return None
    plo,phi = map(float,interval(p))
    lo,hi=map(float,interval(r)); z=sorted((abs(lo),abs(hi)))
    if lo*hi<=0: z[0]=0.
    n=np.arange(k+3,nmax+1)
    d=n-k-2
    pl=2*stats.t.sf(z[1]*np.sqrt(d/(1-z[1]*z[1])),d)
    ph=2*stats.t.sf(z[0]*np.sqrt(d/(1-z[0]*z[0])),d)
    return n[(pl<=np.nextafter(phi,np.inf))&(ph>=np.nextafter(plo,-np.inf))].tolist()

def correlation_audit(root):
    r2 = rows(root,"Tab2")
    r3 = rows(root,"Tab3")
    cov2 = lambda label: 2 if label in ("MDS-UPDRS part I","MDS-UPDRS part II","MDS-UPDRS part III") else 3
    cov3 = lambda label: 2 if label in ("B-SIT","MDS-UPDRS part I","MDS-UPDRS part II","MDS-UPDRS part III") else 3
    n2=[(label, j, r, p, cov2(label), n_compatible(r,p,cov2(label),5000)) for label,*nums in r2 for j,(r,p) in enumerate(zip(nums[::2],nums[1::2]))]
    n3=[(label, j, r, p, cov3(label), n_compatible(r,p,cov3(label),5000)) for label,*nums in r3 for j,(r,p) in enumerate(zip(nums[::2],nums[1::2])) if r!="N.A"]
    n3first=[z for z in n3 if z[1]%2==0]; n3second=[z for z in n3 if z[1]%2]
    group2=["DLB pattern","AD pattern","mean cortical thickness"]
    group3=["DLB pattern baseline","DLB pattern 4 years","AD pattern baseline","AD pattern 4 years","mean cortical thickness baseline","mean cortical thickness 4 years"]

    def consistency(group, bound, labelnames):
        return {"printed_pairs":len(group),
                "compatible_with_any_n_at_or_under_bound":sum(bool([n for n in z[-1] if n<=bound]) for z in group),
                "printed_pairs_incompatible_even_at_variable_n": [
                    {"measure":label,"feature":labelnames[j],"r":r,"p":p,"covariates":k,
                     "first_compatible_n_up_to_5000":ns[0] if ns else None}
                    for label,j,r,p,k,ns in group if not any(n<=bound for n in ns)]}
    rr,pp=r3[9][3:5]
    assert r3[9][0]=="RCFT" and rr.replace(" ","")=="−0.22" and pp=="0.035"
    rcft=[n for n in n_compatible(rr,pp,3,250)]
    return {
        "table2_derivation_max39":consistency(n2,39,group2),
        "table2_full_DLB_HC_max66":consistency(n2,66,group2),
        "table3_baseline_max50":consistency(n3first,50,group3),
        "table3_4_year_max31":consistency(n3second,31,group3),
        "RCFT_DLB_pattern_4_year":{"printed_r":rr,"printed_p":pp,"n_compatible_if_k3":rcft,
                                  "p_at_n31_exact_printed_r":t_p(float(decimal(rr)),31,3),
                                  "p_rounding_range_at_n31_k3":interval_p(rr,31,3),
                                  "p_rounding_range_at_n31_no_covariates":interval_p(rr,31,0),
                                  "p_rounding_range_at_n50_k3":interval_p(rr,50,3)},
        "controls":{"DLB_pattern_basal_digit_span_r_P_n50search":n_compatible(*r3[5][1:3],3,50),
                    "AD_pattern_4_year_SVLTi_n31search":n_compatible(*r3[10][7:9],3,31),
                    "DLB_pattern_4_year_SVLTi_n31search":n_compatible(*r3[10][3:5],3,31)}}


def matrix_audit(root):
    rows4=rows(root,"Tab4")[5:]
    header=root.find(".//table-wrap[@id='Tab4']")
    alltext=tidy(" ".join(header.itertext()))
    assert "(a + c)/(a + b + c + d)" in alltext
    out=[]
    for label,se,sp,ac in rows4:
        possible=[]
        for b in range(1,8):
            for d in range(1,11):
                for a in range(b+1):
                    if not fits_frac(Fraction(a,b),se,100): continue
                    for c in range(d+1):
                        if fits_frac(Fraction(c,d),sp,100):
                            possible.append([a,b,c,d])
        def rates(x):
            a,b,c,d=x
            return float(Fraction(a+c,b+d))
        fixed = [x for x in possible if x[1::2]==[7,10]]
        standard=[x for x in possible if fits_frac(Fraction(x[0]+x[2],x[1]+x[3]),ac,100)]
        printed=[x for x in possible if fits_frac(Fraction(x[0]+x[2],sum(x)),ac,100)]
        s_lo=float(interval(se)[0]/100); p_lo=float(interval(sp)[0]/100)
        out.append({"row":label,"printed_percent":[se,sp,ac],
                    "fixed_class_totals":[{"TP_npos_TN_nneg":x,"ordinary_accuracy":rates(x),"footnote_accuracy":(x[0]+x[2])/sum(x)} for x in fixed],
                    "compatible_with_all_three_rates_any_subset_standard_formula":standard,
                    "compatible_with_all_three_rates_any_subset_printed_formula":printed,
                    "allowed_accuracy_range_under_rates_on_same_subset":[min(map(rates,possible)),max(map(rates,possible))] if possible else None,
                    "same_sample_weighted_accuracy_lower_bound":max(0.,min(s_lo,p_lo))})
    # The empirical AUC ranks count positive-negative pairs, giving half a pair to ties.
    auc="0.938"
    grid = lambda p,n: [k for k in range(2*p*n+1) if fits_frac(Fraction(k,2*p*n),auc)]
    us=np.bincount([sum(z)-28 for z in combinations(range(1,18),7)],minlength=71)
    uvals=[(u,2*int(us[u:].sum())/int(us.sum())) for u in range(35,71)]
    expected_auc={"published":auc,"no_ties_grid_step":1/70,"ties_grid_step":1/140,
                  "closest_full_n17_below":float(Fraction(131,140)),"closest_full_n17_above":float(Fraction(132,140)),
                  "full_n17_compatible":grid(7,10),
                  "other_subset_sizes_compatible":[[p,n,grid(p,n)] for p in range(1,8) for n in range(1,11) if grid(p,n)],
                   "hard_labels_auc_from_standard_6of7_9of10":float((Fraction(6,7)+Fraction(9,10))/2),
                  "rank_sum_exact_no_ties_compatible_with_p_0.0068":[
                    {"U_toward_higher_DLB":u,"p":p,"auc_same_ranking":u/70}
                    for u,p in uvals if fits_float(p,"0.0068")]}
    return {"rows":out,"reported_auc_grid":expected_auc,
            "DLB_threshold_6TP_9TN_fisher_two_sided":float(stats.fisher_exact([[6,1],[1,9]]).pvalue)}


def plot_image(doc, page, xref):
    assert xref in [row[0] for row in doc[page-1].get_images(full=True)]
    return np.asarray(Image.open(io.BytesIO(doc.extract_image(xref)["image"])).convert("RGB")).astype(np.int16)


def ring_score(im, x0,y0, x1,y1, radii, cutoff=105, min_distance=11):
    img=im[y0:y1,x0:x1].mean(axis=2)<cutoff
    scr=np.zeros(img.shape,float)
    angles=np.linspace(0,2*np.pi,48,endpoint=False)
    for r in radii:
        disk=sorted({(int(round(np.cos(o)*r)),int(round(np.sin(o)*r))) for o in angles})
        ct=np.zeros(img.shape,np.int16)
        for dy,dx in disk:
            ct+=np.roll(np.roll(img,dy,axis=0),dx,axis=1)
        scr=np.maximum(scr,ct/len(disk))
    idx=np.argwhere((scr==ndimage.maximum_filter(scr,size=min_distance))&(scr>.5))
    vals=sorted([(float(scr[y,x]),int(x+x0),int(y+y0)) for y,x in idx],reverse=True)
    out=[]
    for j,x,y in vals:
        if all((x-a)**2+(y-b)**2>min_distance**2 for _,a,b in out): out.append((j,x,y))
    return out


def pearson_pixels(points):
    x,y=np.array(points).T
    res=stats.pearsonr(x,-y)
    return {"n":len(points),"r":float(res.statistic),"p_naive":float(res.pvalue)}


def fig2_audit(fig):
    tallies=[]
    for contrast in (100,105,110):
        z=ring_score(fig,1740,220,1895,438,range(6,9),cutoff=contrast)
        blue=[(x,y) for v,x,y in z if 1768<=x<=1786 and 322<=y<=337 and v>=.73]
        assert len(blue)==1
        _,by=blue[0]
        up_red=[(x,y) for v,x,y in z if v>=.775 and x>=1852 and y < by-4 and
                fig[y,x,0]-fig[y,x,1]>55 and fig[y,x,0]-fig[y,x,2]>55]
        down_red=[(x,y) for v,x,y in z if v>=.775 and x>=1852 and y > by+4 and
                fig[y,x,0]-fig[y,x,1]>55 and fig[y,x,0]-fig[y,x,2]>55]
        # Nonoverlapping isolated lower red score provides a correct-direction control.
        assert len(down_red)>=2
        tallies.append({"dark_cutoff":contrast,"clearly_higher_PD_points":len(up_red),
                        "clearly_lower_PD_points":len(down_red),
                        "closest_higher_PD_pixel_gap":min(by-y for _,y in up_red)})
    n=min(a["clearly_higher_PD_points"] for a in tallies)
    assert n>=5
    return {"image_xref":143,"controls_and_thresholds":tallies,
            "AUC_upper_bound_same_70_pairs":(70-n)/70,
            "note":"±2 pixels per center margin; count only strongly detected distinct circles; remaining pairs assigned their best outcome."}


def fig3_audit(fig):
    ax0,ay0=1212,362
    cx0,cy0=654,1523
    # 3a ring centers, with the legend region excluded by its printed bounding box.
    apoints=[(x,y) for v,x,y in ring_score(fig,153,126,1460,395,range(9,16))
             if v>=.72 and not (x<562 and y<225)]
    # 3c has two partial rings with crossing ink near its blue line. The fixed
    # regional check resolves the black contours above / below the overplot.
    rawc=[(x,y) for v,x,y in ring_score(fig,169,1320,829,1715,range(8,13)) if v>=.83]
    v=[(x,y) for x,y in rawc if 428<=x<=439 and 1457<=y<=1469]
    assert len(v)==1 and len(rawc)==16
    ox,oy=v[0]
    add=(ox+7,oy-7)
    # Lower part of the recognized ring and upper part of the second ring
    # respectively carry independent black arcs on opposite sides of blue ink.
    def arc_black(x,y,r,indices):
        a=np.pi*np.asarray(indices)/12
        xx=x+np.rint(r*np.cos(a)).astype(int); yy=y+np.rint(r*np.sin(a)).astype(int)
        return int(np.sum(fig[yy,xx].mean(axis=1)<100))
    assert max(arc_black(ox,oy,r,[2,3,4,5,6,7,8,9,10]) for r in range(7,12))>=4
    addarc=max(arc_black(*add,r,[14,15,16,17,18,19,20,21,22]) for r in range(7,12))
    assert addarc>=4
    cpoints=rawc+[add]
    dpoints=[(x,y) for v,x,y in ring_score(fig,930,1320,1590,1715,range(8,13)) if v>=.85]
    assert (len(apoints),len(cpoints),len(dpoints))==(15,17,17)
    # Compare two different plot geometries from stated shared time/alignment.
    A=np.asarray(apoints,float); C=np.asarray(cpoints,float)
    expect=np.column_stack((cx0+(A[:,0]-ax0)*486/1061,cy0+(A[:,1]-ay0)*423/568))
    de=np.linalg.norm(expect[:,None,:]-C[None,:,:],axis=2)
    ii,jj=optimize.linear_sum_assignment(de)
    ranges={str(n):int(np.sum(de[ii,jj]<=n)) for n in (4,6,8,10,12)}
    return {"image_xref":180,
            "figure3a":pearson_pixels(apoints),
            "figure3a_points_after_conversion":int(np.sum(A[:,0]>ax0+5)),
            "figure3c":pearson_pixels(cpoints),
            "figure3c_without_overlapping_second_circle":pearson_pixels(rawc),
            "figure3c_second_circle_upper_arc_samples_ink":addarc,
            "figure3c_points_after_conversion":int(np.sum(C[:,0]>cx0+5)),
            "figure3c_before_conversion_only":pearson_pixels([(x,y) for x,y in cpoints if x<cx0-5]),
            "figure3d_positive_control":pearson_pixels(dpoints),
            "figure3a_to_3c_unique_matching_counts_within_pixel_radius":ranges,
            "nominal_two_sided_P_given_printed_r_0.74":{str(n):t_p(.74,n,0) for n in [5,7,15,16,17,18]},
            "n_by_printed_r_and_P_interval":n_compatible("0.74","6.8e-4",0,50)}


def fig4_audit(fig):
    def s(col,f):
        rgb=fig[80:465,col]
        r,g,b=rgb.T
        rr=(g-r>60)&(g-b>25) if f=="green" else (b-r>65)&(b-g>25)
        ix=np.flatnonzero(rr)+80
        assert len(ix)>=1
        return (465-float(np.median(ix)))/(465-96)
    labs={"a":["High (z-score >1)","Low (z-score <1)"],
          "b":["Low (z-score <0)","High (z-score <0)"],
          "c":["High (>0.65)","Low (<0.65)"]}
    o={}
    for panel,x in [("a",319),("b",996),("c",1606)]:
        o[panel]={"printed_legend_order_green_blue":labs[panel],
                  "P_survival_at_4_years_ranges_over_plus_minus_5px":{
                      k:[min(z),max(z)] for k in ["green","blue"] if (z:=[s(i,k) for i in range(x-5,x+6)])}}
    o["b"]["number_at_risk_year_zero_by_label"]={">0":12,"<0":38}
    o["c"]["number_at_risk_year_zero_by_label"]={">0.65":20,"<0.65":26}
    o["c"]["number_at_risk_year_eight_by_label"]={">0.65":0,"<0.65":2}
    return {"image_xref":194,"figure4":o}


def supplementary_audit(root,supp):
    doctext=" ".join("".join(p.itertext()) for p in root.findall(".//body//p"))
    assert re.search(r"R\s*=\s*0\.49,\s*P\s*=\s*2\.5\s*×\s*10\s*[−–-]\s*14",doctext)
    with ZipFile(io.BytesIO(supp)) as z:
        doc=ET.fromstring(z.read("word/document.xml"))
        alltext=tidy(" ".join(doc.itertext()))
        assert "scores in every participant in this study" in alltext
        assert "calculated with Pearson" in alltext
        file=z.read("word/media/image4.tiff")
        im=Image.open(io.BytesIO(file))
        return {"published_r":"0.49","published_p":"2.5e-14",
                "figure_S4_archive_image_sha256":hashlib.sha256(file).hexdigest(),
                "figure_S4_archive_image_shape":list(im.size),
                "total_published_participant_counts":[44,22,50,25],
                "p_at_n141_exact_printed_r":t_p(.49,141,0),
                "p_display_range_at_n141":interval_p("0.49",141,0),
                "p_display_range_at_n203_if_all_31_had_2_extra_rows":interval_p("0.49",203,0),
                "compatible_n_if_independent_ordinary_Pearson":n_compatible("0.49","2.5e-14",0,400),
                "ratio_min_n141_p_to_max_published_display_interval":interval_p("0.49",141,0)[0]/float(interval("2.5e-14")[1])}


def image_audit(pdf):
    with fitz.open(stream=pdf,filetype="pdf") as doc:
        return {"fig2_panel_d":fig2_audit(plot_image(doc,7,143)),
                "fig3_longitudinal":fig3_audit(plot_image(doc,10,180)),
                "fig4_risk":fig4_audit(plot_image(doc,11,194))}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    root=ET.fromstring(source(XML,args.source_dir))
    out={"correlation":correlation_audit(root),"classification":matrix_audit(root),
         "supplement_S4":supplementary_audit(root,source(SUPP,args.source_dir)),
         "pixels":image_audit(source(PDF,args.source_dir))}
    raw=json.dumps(out,ensure_ascii=False,indent=2)+"\n"
    if args.out: args.out.write_text(raw,encoding="utf-8")
    else: print(raw,end="")

if __name__ == "__main__":
    main()
