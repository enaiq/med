#!/usr/bin/env python3
"""Audit the publisher's aggregate counts and native figures. No individual output."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import re
import unicodedata
from urllib.request import Request, urlopen

import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.stats import chi2_contingency
from statistics import mean,median

def cached(folder,name,source,offline):
    p=folder/name
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        with urlopen(Request(source["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=40) as h:
            p.write_bytes(h.read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==source["sha256"],name
    return p

def plain(x):
    return "".join(x.itertext()).strip()

def squeeze(s):
    return re.sub(r"\s+","",unicodedata.normalize("NFKC",s)).replace("−","-").replace("～","~").replace("–","-")

def must(t,terms):
    z=squeeze(t)
    for q in terms:
        assert squeeze(q) in z,q
    return z

def capture(t,pat):
    m=re.search(pat.replace("，",","),squeeze(t))
    assert m is not None,pat
    return m.groups()

def paragraphs(root):
    return [plain(a) for a in root.xpath("//body//p[not(ancestor::fig or ancestor::table-wrap)]")]

def by_contains(seq,text):
    s=[x for x in seq if squeeze(text) in squeeze(x)]
    assert len(s)==1,(text,len(s))
    return s[0]

def masks(p):
    i=Image.open(p)
    rgb=np.asarray(i.convert("RGB")).astype(np.int16)
    r,g,b=np.moveaxis(rgb,2,0)
    return i.size,{"red":(r-g>55)&(r-b>30)&(r>70),"blue":(b-r>35)&(b-g>27)&(g<110)}

def groups(v,max_gap=1):
    if len(v)==0:
        return []
    return [r for r in np.split(v,np.where(np.diff(v)>max_gap)[0]+1) if len(r)]

def color_point(mask,ax,t):
    x0,x1,yl,yh,st=ax
    x=round(x0+(x1-x0)*t/st)
    cut=mask[yl-4:yh+4,x-1:x+2]
    yy=np.where(cut)[0]+yl-4
    candidates=groups(np.unique(yy),2)
    assert len(candidates)>0,(x,t)
    ys=max(candidates,key=len)
    y=float(np.median(ys))
    return {"x_px":x,"y_px":y,"percent":round(100*(yh-y)/(yh-yl),6)}

def drop_columns(mask,ax):
    x0,x1,yl,yh,st=ax
    raw=[]
    # Keep the graph, suppress the upper-right legend. A conservative subset:
    # vertical runs span at least 8 pixels, longer than marker/antialiasing.
    for x in range(x0,613):
        top=16 if x<425 else 210
        rr=groups(np.where(mask[top:445,x])[0]+top,2)
        if not rr:
            continue
        m=max(rr,key=len)
        if len(m)>=6 and m[-1]-m[0]>=8:
            raw.append((x,int(m[0]),int(m[-1]),len(m)))
    xx=np.array([r[0] for r in raw])
    drops=[]
    for g in groups(xx):
        x,y1,y2,n=max([row for row in raw if g[0]<=row[0]<=g[-1]],key=lambda row:row[-1])
        drops.append({"x_px":x,"y_first_px":y1,"y_last_px":y2,
            "approx_months":round((x-x0)*st/(x1-x0),6)})
    return drops

def censor_markers(p):
    rgb=np.asarray(Image.open(p).convert("RGB"),dtype=np.int16)
    r,g,b=np.moveaxis(rgb[:450,115:620],2,0)
    masks={"AciCC_green":(g-r>15)&(g-b>3),"SC_cyan":(g-r>30)&(b-r>30)&(b-g>5)}
    out={}
    for name,mask in masks.items():
        mask[:175,510-115:]=False
        labels,n=ndimage.label(mask,structure=np.ones((3,3)))
        found=[]
        for k,sl in enumerate(ndimage.find_objects(labels),1):
            y,x=sl
            if min(y.stop-y.start,x.stop-x.start)<10:
                continue
            npix=int(np.count_nonzero(labels[sl]==k))
            if npix<35:
                continue
            xcenter=(x.start+x.stop-1)/2+115
            ycenter=(y.start+y.stop-1)/2
            found.append({"bounding_center_px":[xcenter,ycenter],
                 "bounding_box_xyxy_inclusive":[x.start+115,y.start,x.stop-1+115,y.stop-1],
                 "estimated_months":round((xcenter-123.5)*500/575,6),"colored_pixel_count":npix})
        out[name]=sorted(found,key=lambda v:v["bounding_center_px"][0])
    return out

def pdf_match(pdf,raw):
    doc=fitz.open(pdf)
    page=doc[4]
    refs={x[0] for x in page.get_images()}
    out={}
    for fig,ref in ((3,16),(4,17)):
        assert ref in refs
        data=doc.extract_image(ref)["image"]
        a=np.asarray(Image.open(BytesIO(data)).convert("RGB"),dtype=np.int16)
        b=np.asarray(Image.open(raw[fig]).convert("RGB"),dtype=np.int16)
        assert a.shape==b.shape
        mad=float(np.mean(np.abs(a-b)))
        assert mad < 1.0
        out[fig]={"pdf_page":5,"object_xref":ref,"same_dimensions":True,
            "embedded_sha256":hashlib.sha256(data).hexdigest(),
            "mean_absolute_RGB_pixel_difference":round(mad,6)}
    return out

def pub_gou(p,f3,f4,pdf):
    root=etree.parse(p)
    assert root.xpath("string(//article-id[@pub-id-type='doi'])").strip()=="10.12435/j.issn.2095-5227.25092601"
    abstract=plain(root.xpath("(//abstract)[1]")[0])
    must(abstract,["SOX10","AciCC组均不表达上述标志物","72.5","78.7","107.8"])
    body=paragraphs(root)
    immun=by_contains(body,"AciCC阳性表达的免疫组化标记")
    must(immun,["及SOX10(浆液性腺泡的腔缘和闰管细胞)"])
    f=by_contains(body,"因组织问题检测不成功")
    pos,neg,fail=map(int,capture(f,r"(\d+)例判读结果为阳性[^，]+，(\d+)例为阴性，(\d+)例因组织问题检测不成功"))
    hv=by_contains(body,"截至2024年11月")
    ns=list(map(int,capture(hv,r"共随访到(\d+)例患者\(包括AciCC患者(\d+)例，SC患者(\d+)例\)")))
    assert ns[0]==sum(ns[1:])
    med_os=(float(capture(hv,r"AciCC中位生存时间(\d+\.\d+)")[0]),float(capture(hv,r"SC中位生存时间(\d+\.\d+)")[0]))
    ci_os=[(78.7,107.8),(32.7,79.2)]
    must(hv,["95% CI：78.7 ~ 107.8","95% CI：32.7 ~ 79.2","P=0.008"])
    hic=by_contains(body,"AciCC患者复发中位时间")
    hsc=by_contains(body,"SC患者复发中位时间")
    deac,nac=map(int,capture(hic,r"病死率[\d.]+%\((\d+)/(\d+)\)"))
    desc,nsc=map(int,capture(hsc,r"病死率[\d.]+%\((\d+)/(\d+)\)"))
    first,last=map(int,capture(hic,r"死亡中位时间[\d.]+\(范围:(\d+)~(\d+)\)个月"))
    median_death_ac=float(capture(hic,r"死亡中位时间([\d.]+)")[0])
    time_death_sc=int(capture(hsc,r"首次手术后(\d+)个月死亡")[0])
    drec,nrec=map(int,capture(hsc,r"复发率[\d.]+%\((\d+)/(\d+)\)"))
    medr,crlo,crhi=map(float,capture(hsc,r"复发中位时间([\d.]+)\(95%CI:([\d.]+)~([\d.]+)\)个月"))
    h=by_contains(body,"SC患者平均随访时间")
    avg,maximum=map(float,capture(h,r"SC患者平均随访时间为([\d.]+)个月，最长随访时间达([\d.]+)个月"))
    assert [nac,nsc]==ns[1:] and nrec==nsc and pos+neg+fail==nsc
    ma=by_contains(body,"原诊断为滤泡型AciCC")
    must(ma,["有1例原诊断为滤泡型AciCC(图 2B)","后证实为SC"])
    table=root.xpath("//table-wrap[@id='Table1']")[0]
    rows=[[plain(c) for c in r.xpath("./td")] for r in table.xpath(".//tbody/tr")]
    sexes={s:[int(re.search(r"\d+",z)[0]) for z in next(r for r in rows if r[0].strip()==s)[1:3]] for s in ("男","女")}
    ch,pv,_,_=chi2_contingency([sexes["男"],sexes["女"]],correction=False)
    assert round(pv,3)==.006
    size,m=masks(f3)
    assert size==(730,546)
    ax=(124,699,23,443,500)
    thresholds=[15,20,30,36,42,55]
    reds={t:color_point(m["red"],ax,t) for t in thresholds}
    blues={t:color_point(m["blue"],ax,t) for t in thresholds}
    sub={k:drop_columns(v,ax) for k,v in m.items()}
    cen=censor_markers(f3)
    ac_cen=cen["AciCC_green"]
    sc_cen=cen["SC_cyan"]
    assert len(ac_cen)==deac and len(sc_cen)==desc
    expected_ac=[first,median_death_ac,last]
    observed_ac=[ac_cen[i]["estimated_months"] for i in (0,len(ac_cen)//2,-1)]
    assert all(abs(a-b)<1 for a,b in zip(observed_ac,expected_ac))
    assert abs(sc_cen[0]["estimated_months"]-time_death_sc)<1
    assert reds[30]["percent"]<65 and blues[30]["percent"]<92
    assert len(sub["red"])>desc and len(sub["blue"])>deac
    size4,q=masks(f4)
    assert size4==(621,546)
    ax4=(122,594,29,442,200)
    t=20
    sc_bins={v:color_point(q["red"],ax4,v) for v in (10,20,30,45)}
    assert sc_bins[t]["percent"]<34
    low_avg=avg-.05
    j=next(k for k in range(nsc+1) if (k*maximum+(nsc-k)*t)/nsc>=low_avg)
    low=(j-drec)/j
    assert j==6 and low==.5
    labs={i:root.xpath(f"//fig[@id='Figure{i}']")[0].findtext("label").strip() for i in (1,2,3,4)}
    out={
      "sample":{"followed_total":ns[0],"followed_AciCC":nac,"followed_SC":nsc},
      "mortality":{"AciCC":{"n":deac,"first_month":first,"last_month":last,"median_death_month":median_death_ac,
                            "reported_median_months":med_os[0],"reported_interval_months":ci_os[0]},
                   "SC":{"n":desc,"reported_death_month":time_death_sc,
                          "reported_median_months":med_os[1],"reported_interval_months":ci_os[1]}},
      "Fig3_native":{"size_px":list(size),"axis_x0_x500_y100_y0":[124,699,23,443],"SC_red":reds,
                       "AciCC_blue":blues,"color_drop_groups_conservative":sub,"censor_marker_positions":cen,
                       "censor_check_axis_x0_x500_centers":[123.5,698.5],
                       "censor_markers_reported_death_fraction":{"SC_within_one_month":1,
                          "AciCC_first_median_last_within_one_month":3}},
      "Fig4_native":{"size_px":list(size4),"axis_x0_x200_y100_y0":[122,594,29,442],"SC_red":sc_bins},
      "SC_recurrence_bound":{"n":nsc,"time_months":t,"total_recurrences":drec,"followup_mean_months":avg,
                            "max_followup_months":maximum,"minimum_mean_for_rounding_months":round(low_avg,2),
                            "upper_mean_if_only_5_beyond_landmark":round((5*maximum+14*t)/nsc,6),
                            "min_last_followups_beyond_landmark":j,"min_KM_under_common_clock_percent":100*low,
                            "reported_median_months":medr,"reported_interval_months":[crlo,crhi]},
      "SC_FISH":{"attempts":nsc,"positive":pos,"negative":neg,"failure":fail,
                 "positive_per_attempt_percent":round(100*pos/nsc,6),
                 "positive_per_readable_percent":round(100*pos/(nsc-fail),6)},
      "positive_controls":{"sex_counts":sexes,"chi_square":round(ch,6),"P":round(pv,9),
                             "one_documented_final_SC_classification_previously_AciCC":1},
      "immuno_marker":{"AciCC_abstract_three_marker_statement_includes":"SOX10",
                         "AciCC_detailed_local_label":"浆液性腺泡的腔缘和闰管细胞"},
      "source_figure_labels":labs,
      "formal_PDF_image_crosscheck":pdf_match(pdf,{3:f3,4:f4})
    }
    return out

def fig_scope(path,w=False):
    root=etree.parse(path)
    pars=paragraphs(root)
    if w:
        z=by_contains(pars,"A total of 18 SC patient samples were analyzed for ETV6 gene breaks")
        must(z,["all of them were positive for a rearrangement of ETV6 with NTRK3"])
        fig=plain(root.xpath("//fig[@id='fig4']/caption")[0])
        must(fig,["split","indicative of ETV6 translocation"])
        n=int(capture(z,r"Atotalof(\d+)SCpatientsamples")[0])
        assert n==18
        return {"cohort_n":n,"paper_reports_NTRK3_partner_positive":18,
                "illustrated_endpoint":"ETV6 locus split","abstract_controls": {"documented_S100_positive":17,"total":18}}
    z=by_contains(pars,"seven cases were tested for the ETV6 gene")
    tab=plain(root.xpath("//table-wrap[@id='Tab1']")[0])
    fig=plain(root.xpath("//fig[@id='Fig3']/caption")[0])
    must(tab,["ETV6-NTRK3 Fusion","7 (7/7)"])
    must(fig,["H: ETV6 gene breakage"])
    assert "all" in z or "positive" in z
    return {"cohort_n":13,"table_specific_partner_label_positive":7,"table_specific_partner_label_tested":7,
            "illustrated_endpoint":"ETV6 locus split"}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,default=Path("cache"))
    p.add_argument("--offline",action="store_true")
    p.add_argument("--out",type=Path,default=Path("results.json"))
    opt=p.parse_args()
    opt.cache.mkdir(parents=True,exist_ok=True)
    src=json.loads(Path(__file__).with_name("sources.json").read_text())
    files={k:cached(opt.cache,k,v,opt.offline) for k,v in src["original_files"].items()}
    r={"Gou_2026_PLA":pub_gou(files["gouprint.xml"],files["gouf3.jpg"],files["gouf4.jpg"],files["gouprint.pdf"]),
        "Wang_2024_West_China_assay_scope":fig_scope(files["wang18.xml"],True),
        "Han_2024_Shanxi_assay_scope":fig_scope(files["shanxi.xml"])}
    opt.out.write_text(json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
if __name__=="__main__":
    main()
