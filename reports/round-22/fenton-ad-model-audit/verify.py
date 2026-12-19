#!/usr/bin/env python3
"""Reconstruct qzaf087 published tables and image summaries; outputs aggregates only."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import combinations, product
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import binary_fill_holes, center_of_mass, gaussian_filter1d, label, maximum_filter
from scipy.signal import fftconvolve

PMC="https://pmc-oa-opendata.s3.amazonaws.com"
SOURCES={
 "article.xml":(PMC+"/PMC13365266.1/PMC13365266.1.xml","1a7c3a13b6479cc6e4ad443f271cc59897ac906c891d929229b827ac846792be"),
 "article.pdf":(PMC+"/PMC13365266.1/PMC13365266.1.pdf","540290b40185ebbc2ce4a43daa07189278b93d4bc7deddaa19d0c1a2594fb242"),
 "supp.zip":(PMC+"/PMC13365266.1/qzaf087_supplementary_data.zip","f05abdb01728d5fc4f45cbe15c7faac57d48f819d46faa5e1ea6cbba5d2d22cd"),
 "upstream.xml":(PMC+"/PMC11674848.1/PMC11674848.1.xml","e678761ce485fba4ad9bdb40881ec307b7994d8cf12dfdf7517d342a73446139"),
 "upstream.pdf":(PMC+"/PMC11674848.1/PMC11674848.1.pdf","98fcb1e4f2e82d3daf14c0734f7ccef1f08e5f8d7fa71a448f6e0c5097a6e719"),
}
XML_W={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}

def read(k,root):
    url,h=SOURCES[k]
    if root:
        b=(root/k).read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"research-reproducibility/1.0"}),timeout=90) as f:
            b=f.read()
    if sha256(b).hexdigest()!=h:
        raise ValueError(f"Source hash mismatch: {k}")
    return b

def text(el):
    return " ".join(" ".join(el.itertext()).split())

def docx(z,name):
    with ZipFile(BytesIO(z.read(name))) as d:
        return ET.fromstring(d.read("word/document.xml"))

def cells(z,j):
    d=docx(z,f"Table S{j}.docx")
    return [[" ".join("".join(a.text or "" for a in c.findall(".//w:t",XML_W)).split())
             for c in r.findall("w:tc",XML_W)] for r in d.findall(".//w:tr",XML_W)]

def material(b):
    with ZipFile(BytesIO(b["supp.zip"])) as z:
        a=[(k,[g.strip() for g in v.split(",")]) for k,v in cells(z,2)[1:]]
        names=[k for k,_ in a]
        [iron,os,per,prote]=[v for _,v in a]
        assert len(per)==9 and prote[-9:]==per
        overlaps={f"{names[i]} | {names[j]}":len(set(a[i][1])&set(a[j][1])) for i,j in combinations(range(4),2)}
        assert sorted(overlaps.values())==[0,0,0,0,0,9] and [len(v) for _,v in a]==[89,22,9,440]
        t1=cells(z,1)
        assert t1[1][-2:]==t1[2][-2:]==["0.9","< 0.001"]
        extras=" ".join("".join(p.text or "" for p in docx(z,"File S1.docx").findall(".//w:t",XML_W)).split())
        m=re.search(r"(\d+) samples of RNA-seq raw data of dorsolateral.*?Of these, (\d+) are Mild Cognitive Impairment.*?(\d+) are Alzheimer Disease.*?and (\d+) are matching control tissues",extras)
        total,*reported=map(int,m.groups())
        assert (total,reported)==(528,[146,193,146])
        s4=cells(z,4)
        assert [int(r[0]) for r in s4[1:]]==list(range(30))
        zf=z.read("Figure S12.pdf")
        cc=" ".join("".join(p.text or "" for p in docx(z,"Supplementary material captions.docx").findall(".//w:t",XML_W)).split())
        assert "B. Statistics of the number" in cc and "C. False positives" in cc
    ori=ET.fromstring(b["upstream.xml"])
    q=ET.fromstring(b["article.xml"])
    ot=" ".join(text(p) for p in ori.findall(".//body//p"))
    n=re.search(r"(\d+) mild cognitive impairment \(MCI\) cases, (\d+) Alzheimer.s disease \(AD\) cases, and (\d+) region-matched controls",ot)
    upstream=list(map(int,n.groups()))
    assert upstream==[146,193,189]
    t3=next(s for s in q.findall(".//sec") if s.find("title") is not None and
            text(s.find("title"))=="Levels of alkalization and acidifying responses with the progression of the disease")
    assert "sliding window of 40 samples" in text(t3)
    cap=text(q.find(".//fig[@id='qzaf087-F3']/caption"))
    assert "window size = 30, step size = 10" in cap
    d=fitz.open(stream=zf,filetype="pdf"); st=d[0].get_text().splitlines()
    u=fitz.open(stream=b["upstream.pdf"],filetype="pdf")
    assert "False positive and false negative rates of isoforms" in u[8].get_text() and len(u[8].get_images())==1
    # Prior paper Fig. 3 is a raster figure. The pairs listed here are visually
    # transcribed from both authoritative PDFs; target S12B/E has vector text.
    pairs={"Brain_Sci_Fig3A__GPB_FigS12E":[2537,14557,7119,12269],
           "Brain_Sci_Fig3C__GPB_FigS12B":[81156,19410,139792],
           "Brain_Sci_Fig3D__GPB_FigS12D":[34806,185630]}
    assert all(str(v) in st for k,vv in pairs.items() if "S12D" not in k for v in vv)
    assert not any("10.3390/brainsci14121180" in ET.tostring(el,encoding="unicode")
                   for el in q.findall(".//ref"))
    win={}
    for w in [30,40]:
        mat=np.array([[max(0,w-10*abs(i-j)) for j in range(30)] for i in range(30)])
        win[str(w)]={"shared_adjacent":w-10,"adjacent_correlation_iid_window_means":round((w-10)/w,6),
                     "covered_positions_for_30_full_windows":w+29*10,
                     "effective_n_iid_window_means":round(30**2/(mat.sum()/w),6)}
    return {
      "table_S1_print":t1,
      "table_S2_set_sizes":{k:len(v) for k,v in a},
      "table_S2_pairwise_intersections":overlaps,
      "identical_peroxide_and_last_nine_response_markers_in_printed_order":per,
      "supplement_FigS12_sha256":sha256(zf).hexdigest(),
      "published_labeled_summary_figures_counts":pairs,
      "target_reference_DOI_matches_to_upstream":0,
      "target_S12_panel_key":{"published_caption_B":"brain area/stage bars","printed_panel_B":"false positives Venn",
                              "published_caption_C":"false positives Venn","printed_panel_C":"brain area/stage bars"},
      "sample_denominator":{"declared_ROSMAP":total,"listed_in_target_MCI_AD_control":reported,
                            "target_strata_sum":sum(reported),"upstream_MCI_AD_control":upstream,
                            "upstream_strata_sum":sum(upstream)},
      "pseudotime":{"windows_count":30,"step":10,"caption_window":30,"text_window":40,"i.i.d._model_control":win},
      "adjustment_display_equation_text":[text(q.find(f".//disp-formula[@id='E{i}']")) for i in (14,15,16)]
    }

def image(page):
    d=page.parent
    img=page.get_images()
    assert len(img)==1
    return np.asarray(Image.open(BytesIO(d.extract_image(img[0][0])["image"]))).astype(np.int16)

def colors(a):
    return a.transpose(2,0,1)

def gold_red(a):
    r,g,b=colors(a)
    return {"AD_red":(r-g>70)&(r-b>60)&(r>130),
            "MCI_gold":(r-b>70)&(g-b>35)&(r-g>-15)&(r-g<75)&(r>115)}

def ring_extract(a):
    out={}
    yy,xx=np.mgrid[-17:18,-17:18]; dist=np.hypot(yy,xx); k=np.zeros_like(dist)
    shell=(dist>=9)&(dist<=14); inside=dist<7.7; outside=(dist>14.8)&(dist<16.8)
    k[shell]=1/shell.sum(); k[inside]=-.22/inside.sum(); k[outside]=-.12/outside.sum()
    for panel,pars in {
      # (crop x, calibrated x=0 and pixels/unit, calibrated y=.4 and pixels/unit, book group n)
      "Fig2C_MCI":(203,1381,198.7,1156.8,2084.,1962.,146),
      "Fig2D_AD":(1640,2796,1626.4,1231.7,2076.,1941.7,193)
    }.items():
        lo,hi,xt,xk,yt,yk,N=pars
        low_y,high_y=1512,2215
        r,g,b=colors(a[low_y:high_y,lo:hi])
        def result(yc,xc,upper_bound=False):
            x=(xc+lo-xt)/xk; y=.4-(yc+low_y-yt)/yk
            rho2=np.corrcoef(x,y)[0,1]**2
            sse=np.sum((x-y)**2); tss=np.sum((x-x.mean())**2)
            sst0=x@x
            z={"n_detected":len(x),"pearson_squared":round(rho2,6),
               "same_pair_centered_R2":round(1-sse/tss,6),"same_pair_uncentered_R2":round(1-sse/sst0,6),
               "mean_only_uncentered_R2":round(1-tss/sst0,6)}
            if upper_bound:
                ms=N-len(x)
                assert ms>=0 and np.all((0<=x)&(x<=1))
                # The best affine calibration on all points has >= the best
                # affine SSE on the known points. Centering the completed
                # total at the known mean gives an upper bound on its TSS.
                ssemin=tss*(1-rho2)
                tssmax=tss+ms*max(x.mean()**2,(1-x.mean())**2)
                z.update({"conditional_missing_count":ms,"conditional_observed_x_mean":round(x.mean(),6),
                          "conditional_observed_centered_TSS":round(tss,6),
                          "conditional_min_SSE_best_affine_on_known":round(ssemin,6),
                          "conditional_max_completed_centered_TSS":round(tssmax,6),
                          "conditional_upper_bound_any_affine_centered_R2":round(1-ssemin/tssmax,6)})
            return z
        r55=(r-g>55)&(r-b>55)&(r>145)
        inside_red=binary_fill_holes(r55)&~r55
        L,n=label(inside_red,np.ones((3,3)))
        size=np.bincount(L.ravel(),minlength=n+1)
        i=np.flatnonzero((size>=175)&(size<=300))
        yc,xc=np.array(center_of_mass(L>0,L,i)).T
        assert len(xc)==(106 if panel.endswith("MCI") else 125)
        strict=result(yc,xc,True)
        assert strict["conditional_upper_bound_any_affine_centered_R2"] < .85
        tests={}
        for cut in [40,55,70]:
            red=(r-g>cut)&(r-b>cut)&(r>145)
            conv=fftconvolve(red,k,mode="same")
            pk=conv==maximum_filter(conv,size=9)
            for th in [.55,.65,.75,.85]:
                yc,xc=np.nonzero(pk&(conv>=th))
                z=result(yc,xc)
                assert z["pearson_squared"]<.21
                tests[f"{cut}:{th}"]=z
        out[panel]={"published_R2":.90,"strict_closed_holes":strict,
                    "sensitivity_ring_candidates":tests,
                    "calibration":{"crop_xyxy":[lo,low_y,hi,high_y],"x_zero_px":xt,"x_pixels_per_unit":xk,
                                   "y_point4_px":yt,"y_pixels_per_unit":yk}}
    return out

def color_line(a,x0,xspan,y0,yref,yspan):
    x1,x2=np.rint(x0+xspan*np.array([.24,.86])).astype(int)
    y1,y2=sorted(np.rint(y0-yspan*(np.array([.02,.97])-yref)).astype(int))
    result={}
    for name,m in gold_red(a[y1:y2,x1:x2]).items():
        yy,xx=np.nonzero(m)
        x=(xx+x1-x0)/xspan; y=yref-(yy+y1-y0)/yspan
        best=(-1,0,0)
        # Scan the whole fixed coefficient box for the most color support.
        # The narrow line is supported by pixels over the x range; a spot is not.
        for slope_unit in range(-700,1300):
            slope=slope_unit/1000
            co=np.rint(((y-x*slope)+1.5)*1500).astype(int)
            den=gaussian_filter1d(np.bincount(co,minlength=5100).astype(float),2.5)
            idx=int(den.argmax())
            candidate=(den[idx],slope,idx/1500-1.5)
            if candidate>best: best=candidate
        result[name]={"intercept":round(best[2],6),"slope":round(best[1],6)}
    return result

def figures(b):
    d=fitz.open(stream=b["article.pdf"],filetype="pdf")
    a,f=image(d[4]),image(d[7])
    assert a.shape==(5069,4000,3) and f.shape==(4888,4010,3)
    c=color_line(a,287.5,1097.,3336.,.25,932.)
    test={"AD_red":(.227,.483),"MCI_gold":(.259,.486)}
    assert all(abs(c[g]["intercept"]-v[0])<.005 and abs(c[g]["slope"]-v[1])<.005 for g,v in test.items())
    p=color_line(f,165.,891.,3408.,0.,716.)
    printed={"MCI_gold":(-.803,.107),"AD_red":(-.815,.144)}
    assert all(p[g]["intercept"]>.1 and max(v[0],v[0]+v[1])<0 for g,v in printed.items())
    return {"Fig2C_D_scatter":ring_extract(a),
            "Fig2E_positive_control":{"published_intercept_slope":test,"traced_lines":c},
            "Fig3E":{"published_intercept_slope":printed,"traced_lines":p},
            "Fig3F_MCI_p_from_figure":.086,"methods_text_applicable_MCI_p_inequality":"<0.05"}

def control():
    z,ex,ey,w,p1,p2=np.array(list(product((-1.,1.),repeat=6))).T
    x=z+ex
    # Data-generating outcome only responds to Z; X has a true direct effect of zero.
    y=.64*z+ey
    def lm(x,y,*extra):
        return float(np.linalg.lstsq(np.column_stack([np.ones_like(x),x,*extra]),y,rcond=None)[0][1])
    return dict(zip(["marginal_slope","adjust_for_irrelevant_pseudoconfounder","adjust_for_true_confounder",
                     "independent_placebo_same_marginal","true_effect"],
                    [round(v,6) for v in [lm(x,y),lm(x,y,w),lm(x,y,z),lm(p1+p2,y),0.] ]))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="local directory with the five frozen official files")
    arg=p.parse_args()
    with ThreadPoolExecutor(max_workers=5) as ex:
        blobs=dict(zip(SOURCES,ex.map(lambda k:read(k,arg.source_dir),SOURCES)))
    out={"sources":{k:{"url":v[0],"sha256":v[1]} for k,v in SOURCES.items()},
         "tables_and_article":material(blobs),"figures":figures(blobs),
         "static_Simpson_effect_counterexample":control()}
    print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))

if __name__=="__main__":main()
