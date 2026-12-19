#!/usr/bin/env python3
"""Replay the published aggregate/raster checks. Study-level outputs only."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
from statistics import mean, median
import subprocess
import unicodedata
from urllib.request import Request, urlopen

import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.stats import chi2

def fetch(directory, name, entry, offline):
    p = directory/name
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        with urlopen(Request(entry["url"], headers={"User-Agent": "Mozilla/5.0"}), timeout=45) as u:
            p.write_bytes(u.read())
    raw = p.read_bytes()
    assert sha256(raw).hexdigest() == entry["sha256"], name
    return p

def squash(s):
    return re.sub(r"\s+", "", unicodedata.normalize("NFKC", s).translate(
        str.maketrans({"⁃":"-", "−":"-", "–":"-", "—":"-", "􀆰":"."})))

def text(e):
    return "".join(e.itertext())

def pdfpart(p,n):
    return subprocess.check_output(["pdftotext","-layout","-f",str(n),"-l",str(n),p,"-"]).decode("utf-8")

def need(things,raw):
    packed=squash(raw).casefold()
    for x in things:
        assert squash(x).casefold() in packed, x

def km(times,events):
    surv = Fraction(1)
    points = []
    for t in sorted(set(times)):
        at_risk=sum(u>=t for u in times)
        death=sum(u==t and evt for u,evt in zip(times,events))
        surv *= Fraction(at_risk-death, at_risk)
        points.append((t,surv))
    return points

def pct_at(curve,t):
    return 100*float(next((s for u,s in reversed(curve) if u<=t),Fraction(1)))

def km_summary(times,events):
    curve=km(times,events)
    med=next((float(t) for t,s in curve if s<=Fraction(1,2)),None)
    return {"n":len(times), "events":sum(events), "median_months":med,
            "milestone_percent":{str(t):round(pct_at(curve,t),6) for t in (12,24,60)}}

def logrank(times,events,group):
    oe=vari=0.
    for t in sorted(set(times)):
        n=sum(u>=t for u in times)
        k=sum(g and u>=t for g,u in zip(group,times))
        d=sum(e and u==t for e,u in zip(events,times))
        h=sum(g and e and u==t for g,e,u in zip(group,events,times))
        oe += h-d*k/n
        if n>1:
            vari += k*(n-k)*d*(n-d)/(n*n*(n-1))
    return float(chi2.sf(oe**2/vari,1))

def embedded(p,page,xref):
    assert xref in [i[0] for i in p[page-1].get_images()]
    e=p.extract_image(xref)
    raw=e["image"]
    im=Image.open(BytesIO(raw)).convert("RGB")
    return im,{"page":page,"xref":xref,"size_px":list(im.size),"extracted_sha256":sha256(raw).hexdigest()}

def read_curve(im,anchors,time,color,y_band=None):
    x0,x80,y100,y0,xscale=anchors
    x=int(round(x0+(x80-x0)*time/xscale))
    band = y_band or (y100-4,y0+5)
    a=np.asarray(im)[band[0]:band[1],x-1:x+2,:].astype(np.int16)
    r,g,b=np.moveaxis(a,-1,0)
    mask = ((r>140)&(r-g>80)&(r-b>75)) if color=="red" else ((r>100)&(b>100)&(r-g>55)&(b-g>45))
    yy,_=np.where(mask)
    assert len(yy)>0, (time,x,color)
    clusters=np.split(np.unique(yy),np.where(np.diff(np.unique(yy))>1)[0]+1)
    yc=sorted(clusters,key=len)[-1]
    y=float(np.median(yc)+band[0])
    return {"x_px":x,"y_px":y,"percent":round(100*(y0-y)/(y0-y100),6)}

def wang(xml,pdf):
    tree=etree.parse(xml)
    tab={w.findtext("label"): w for w in tree.xpath("//table-wrap")}
    body=tree.getroot().find("body")
    assert body is not None
    body_text=text(body)
    need(["actuarial survival at 1, 2, and 5 years","73.7, 26.3, and 5","73.6 % vs. 26.7 %"],body_text)
    for d in (4,5,6):
        assert "%" in pdfpart(pdf,d)
    rows=[[text(c).strip() for c in r.xpath("./td")] for r in tab["Table 1"].xpath(".//tbody/tr")]
    assert len(rows)==19 and set(r[9] for r in rows)=={"Alive","Dead"}
    t=[Fraction(21,30) if "days" in r[6] else Fraction(r[6]) for r in rows]
    dead=[r[9]=="Dead" for r in rows]
    y=[int(r[1]) for r in rows]
    stage=[re.match(r"^([IV]+)",r[3])[1] for r in rows]
    stage_counts={s:{"n":stage.count(s),"deaths":sum(a==s and b for a,b in zip(stage,dead))}
                  for s in ("I","II","III","IV")}
    assert stage_counts=={"I":{"n":4,"deaths":0},"II":{"n":10,"deaths":3},
                          "III":{"n":2,"deaths":2},"IV":{"n":3,"deaths":3}}
    assert sum(dead)==8
    later=[t0 for t0,d in zip(t,dead) if d]
    horizon=60
    assert max(later)==17 and [d for u,d in zip(t,dead) if u==max(t)]==[False]
    d=fitz.open(pdf)
    im,f3=embedded(d,6,95)
    f3['pixel_axis_x0_xt80_y100_y0']=[110,878,62,642]
    flat=(110,878,62,642,80)
    scan_times=(2,6,10,12,14,16.5,17.5,18.5,20,22,24,28,33.5,35,45,60,75)
    red={str(v):read_curve(im,flat,v,"red",(55,644)) for v in scan_times}
    assert im.size==(897,739)
    f3["red_ACC"]=red
    a=np.asarray(im).astype(np.int16)
    mask=(a[:,:,0]>140)&(a[:,:,0]-a[:,:,1]>80)&(a[:,:,0]-a[:,:,2]>75)
    ny,nx=np.where(mask[617:643,812:856])
    assert len(nx)
    f3["last_vertical"]={"x_px":int(np.median(nx)+812),"time_months":round((np.median(nx)+812-110)*80/(878-110),6),
        "bottom_y_px":int(max(ny)+617)}
    assert f3["last_vertical"]["bottom_y_px"]>=640
    pocr=subprocess.check_output(["tesseract","stdin","stdout","--psm","7","-l","eng","-c","tessedit_char_whitelist=P=0123456789.",],
        input=image_blob(im.crop((641,599,806,638)).resize((660,156))),stderr=subprocess.DEVNULL).decode().strip()
    assert "0.0015" in pocr, pocr
    f3["P_printed_in_image_ocr"]=pocr
    f3["P_caption_as_printed"]="<0001"
    need(["median, 4 months","P < 0001"],pdfpart(pdf,6))
    c=Counter({Fraction(19):1,Fraction(21):1,Fraction(27):1})
    et=[]
    for v in t:
        et.append(c[v]==0)
        if c[v]:
            c[v]-=1
    im2,f2=embedded(d,5,87)
    xy=(96,539,78,462,80)
    assert im2.size==(1183,1095)
    f2["stage1_red"]={str(v):read_curve(im2,xy,v,"red") for v in (20,40,60,75)}
    a2=np.asarray(im2).astype(np.int16)
    m2=(a2[:,:,0]>140)&(a2[:,:,0]-a2[:,:,1]>80)&(a2[:,:,0]-a2[:,:,2]>75)
    y2,x2=np.where(m2[438:463,504:532])
    assert len(y2) and max(y2)+438>=457
    f2["stage1_last_drop"]={"x_px":int(np.median(x2)+504),"y_bottom_px":int(max(y2)+438)}
    f2["stage4_magenta"]={str(v):read_curve(im2,xy,v,"magenta") for v in (7,10)}
    f2["positive_stage4_km"]={str(v):round(pct_at(km([x for x,s in zip(t,stage) if s=='IV'],[True]*3),v),6) for v in (7,10)}
    g=[r[5]!="None" for r in rows]
    g2=[r[5] not in ("None","Gastrojejunostomy") for r in rows]
    fc=km(t,et)
    f3["compatible_illustrative_three_censor_model"]={"censors":len(t)-sum(et),"events":sum(et),
        "median_months":km_summary(t,et)["median_months"],
        "milestone_percent":km_summary(t,et)["milestone_percent"],
        "mean_absolute_resid_pp":round(mean(abs(read["percent"]-pct_at(fc,float(v))) for v,read in red.items()),6),
        "max_absolute_resid_pp":round(max(abs(read["percent"]-pct_at(fc,float(v))) for v,read in red.items()),6)}
    t2=[[text(c).strip() for c in r.xpath("./td")] for r in tab["Table 2"].xpath(".//tbody/tr")]
    assert t2[0][0]=="Number of patients"
    n_dca=int(t2[0][3])
    first_stages=[r for r in t2 if len(r)>3 and r[1] in {"S I","S II"}]
    assert len(first_stages)==2
    dca_early=sum(int(r[3]) for r in first_stages)
    assert t2[4][0]=="Median survival (month)" and t2[4][4]=="<0.0001"
    return {"table_status_counts":dict(Counter(r[9] for r in rows)),
            "table_ordinary_death_km":km_summary(t,dead),
            "all_ends_as_event_diagnostic":km_summary(t,[True]*len(t)),
            "furthest_listed_death_time":int(max(later)),"stage_counts":stage_counts,
            "positive_age_checks":{"mean":round(mean(y),6),"median":median(y)},
            "Fig2A_native":f2,"Fig3_native":f3,"published_milestone_percent":[73.7,26.3,5],
            "DCA_early_stage_n":dca_early,"DCA_early_stage_divisor":n_dca,"DCA_early_stage_correct_percent":round(100*dca_early/n_dca,6),
            "DCA_early_stage_printed_percent":26.7,
            "resection_logrank_sensitivity":{"radical_or_salvage_actual_operation_group_n":sum(g2),
                   "radical_or_salvage_operation_unadjusted_p":round(logrank(t,dead,g2),9),
                   "all_exploration_group_n":sum(g),"all_exploration_unadjusted_p":round(logrank(t,dead,g),9),
                   "operation_stratum_KM":{key:km_summary([u for u,yes in zip(t,g2) if yes==f],
                        [e for e,yes in zip(dead,g2) if yes==f]) for key,f in
                        (("actual_resection",True),("without_resection",False))}}}

def image_blob(im):
    b=BytesIO()
    im.save(b,format="PNG")
    return b.getvalue()

def hu(pdf):
    d=fitz.open(pdf)
    raw=d[1].get_text(clip=fitz.Rect(321,50,567,800))
    need(["22例手术患者中", "21例得到随访", "随访时间4~55个月","中位随访时间",
          "40个月", "术后中位生存期为26个月", "90.5%、44.4%", "6例患者", "2例不详"],raw)
    t=pdfpart(pdf,4)
    need(["Survival rate(n=21)","3-year survival rate","09(44.4)", "19(90.5)",
          "No adjuvant chemotherapy(n=22)","06(27.3)"],t)
    p=d[3]
    scale=4
    a=(105.0,600.0,207.0,671.0)
    pix=p.get_pixmap(matrix=fitz.Matrix(scale,scale),clip=fitz.Rect(*a),alpha=False)
    assert pix.width==408
    arr=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,3)
    n=21
    matches={}
    for v in (12,32,36,40):
        x=round((107.65160+(205.94190-107.65160)*v/60-a[0])*scale)
        r,g,b=np.moveaxis(arr[:,x-1:x+2,:].astype(np.int16),-1,0)
        y=np.where((r>140)&(r-g>75)&(r-b>75))[0]
        assert len(y)>0,v
        yy=a[1]+float(np.median(y))/scale
        matches[str(v)]={"x_points":round(a[0]+x/scale,4),"y_points":round(yy,4),
                           "percent":round(100*(669.46722-yy)/(669.46722-604.39287),6)}
    return {"followed_operations":n,"published_median_follow_up_months":40,
       "published_3year_percent":44.4,"table_3year_count":9,"table_3year_count_over_21_percent":round(900/n,6),
       "usual_observed_median_follow_up_3year_lower_bound_percent":round(1100/n,6),
       "printed_adjuvant_all_following_counts":[15,6,2],"printed_surgical_n":22,
       "Fig2A_calibrated_PDF_page":4,"Fig2A_graph_readings":matches}

def zhang(p):
    tree=etree.parse(p)
    section=" ".join(text(x) for x in tree.xpath(".//body//p"))
    need(["Wang et al.", "received resection had a median survival of 19", "median of only nine months"],section)
    ref=tree.xpath(".//ref[@id='CR3']")[0]
    need(["10.1186/s12957-016-0919-0"],text(ref))
    return {"source_reference":3,"printed_resection_median_months":19,"printed_unresected_median_months":9}

def wanda(pdf):
    pp1=pdfpart(pdf,1)
    need(["21例ACCP患者", "肿瘤类型为腺泡细胞癌14例","腺泡不典型增生1例"],pp1)
    d=fitz.open(pdf)
    pg=d[4]
    left=pg.get_text(clip=fitz.Rect(24,45,pg.rect.width/2-2,pg.rect.height-24),sort=True)
    need(["瘤类型为腺泡细胞癌14例","腺泡不典型增生1例",
          "混合性导管-腺泡细胞癌5例", "腺泡-内分泌癌1例"],left)
    need(["报道19例ACCP患者","时间为18个月","PDAC中位生存时间为4个月"],pdfpart(pdf,7))
    return {"umbrella_count":21,"classification_counts":{"pure_acinar_carcinoma":14,
        "mixed_ductal_acinar_carcinoma":5,"mixed_acinar_neuroendocrine_carcinoma":1,"atypical_acinar_hyperplasia":1},
        "source_reference_6_PACC_median":18,"source_reference_6_DCA_median":4}

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--cache",type=Path,default=Path("cache"))
    parser.add_argument("--offline",action="store_true")
    parser.add_argument("--out",type=Path,default=Path("results.json"))
    opt=parser.parse_args()
    sources=json.loads(Path(__file__).with_name("sources.json").read_text())
    opt.cache.mkdir(parents=True,exist_ok=True)
    p={name:fetch(opt.cache,name,v,opt.offline) for name,v in sources["original_files"].items()}
    result={"Zhang_2018_domestic_citation":zhang(p["zhang.xml"]),
            "Wang_2016_Tianjin":wang(p["wang.xml"],p["wang.pdf"]),
            "Hu_2025_Nanjing":hu(p["hu.pdf"]),
            "Wang_2020_domestic_citation_and_pathology":wanda(p["zhao.pdf"])}
    opt.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+"\n")
if __name__=="__main__":
    main()
