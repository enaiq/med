#!/usr/bin/env python3
"""Audit printed aggregates and raster distributions; never emits point-level data."""
import argparse, csv, hashlib, io, itertools, json, re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import fitz
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.stats import chi2_contingency, hypergeom, norm, pearsonr, t

HERE=Path(__file__).resolve().parent
NS=np.arange(3,1501)


def f(x):
    return float(f"{float(x):.11g}")


def get_sources(directory):
    result={}
    inputs=json.loads((HERE/"sources.json").read_text())["inputs"]
    for name,item in inputs.items():
        if directory:
            data=(directory/name).read_bytes()
        else:
            req=Request(item["url"],headers={"User-Agent":"Publication aggregate audit/1.0"})
            with urlopen(req,timeout=60) as h:
                data=h.read()
        assert hashlib.sha256(data).hexdigest()==item["sha256"],name
        result[name]=data
    return result


def interval(token, sig=0):
    d=abs(Decimal(token))
    if sig==0:
        half=(Decimal(10)**d.as_tuple().exponent)/2
        l,h=d-half,d+half
    else:
        top=d.adjusted()
        quantum=Decimal(10)**(top-sig+1)
        # Half-step from the immediately previous significant-digit value.
        lower=quantum/10 if d==Decimal(10)**top else quantum
        l,h=d-lower/2,d+quantum/2
    return max(0.,float(l)),min(1.,float(h))


def p_val(r,n):
    r=np.abs(r)
    return 2*t.sf(r*np.sqrt((n-2)/(1-r*r)),n-2)


def compatible(r,p,ns=NS,display="significant"):
    assert display in ("significant","literal")
    rl,rh=interval(r, 2 if display=="significant" else 0)
    pl,ph=interval(p, 1 if display=="significant" else 0)
    return (p_val(rh,ns)<=ph+1e-13)&(p_val(rl,ns)>=pl-1e-13)


def support(v):
    n=NS[v]
    return {"n_count":len(n),"min":int(n.min()) if len(n) else None,"max":int(n.max()) if len(n) else None}


def p_margin(p):
    return interval(p,1)


def clean(el):
    return " ".join("".join(el.itertext()).split())


def table_and_text(xml):
    root=ET.fromstring(xml)
    tr=[[clean(c) for c in row] for row in root.findall('.//table-wrap[@id="Tab1"]//tr')]
    assert len(tr)==27
    ids=("proteomic","lipidomic","ART")
    table={}
    for j,i in enumerate([1,12,23]):
        h=[int(re.search(r"n\s*=\s*(\d+)",x).group(1)) for x in tr[i][1:4]]
        sex=[[int(v) for v in c.split('/')] for c in tr[i+2][1:4]]
        apo=[[int(v) for v in c.split('/')] for c in tr[i+3][1:4]]
        assert h==[sum(y) for y in sex]
        out={"all":sum(h), "AD_MCI_controls":h,"sex_table_chi2_p":f(chi2_contingency(sex,correction=False).pvalue),
             "APOE_e4_complete_n":sum(map(sum,apo)),"APOE_e4_table_chi2_p":f(chi2_contingency(apo,correction=False).pvalue)}
        if j<2:
            out["ROD"]=int(re.search(r"n\s*=\s*(\d+)",tr[i+4][1]).group(1))
            out["MRI_by_AD_MCI_controls"]=[int(re.search(r"n\s*=\s*(\d+)",x).group(1)) for x in tr[i+5][1:4]]
            out["MRI_sum"]=sum(out["MRI_by_AD_MCI_controls"])
        table[ids[j]]=out
    methods=clean(root.find('.//p[@id="Par33"]')).split("Table 1Sample demographics")[0]
    m=re.search(r"across (\d+) AD patients, (\d+) individuals with MCI and (\d+) controls",methods)
    a1=list(map(int,m.groups()))
    m=re.search(r"across (\d+) AD, (\d+) MCI and (\d+) control individuals",methods)
    a2=list(map(int,m.groups()))
    m=re.search(r"overlapped on (\d+) individuals, comprising (\d+) AD, (\d+) MCI and (\d+) controls",methods)
    shared,AD_overlap,MCI_overlap,N_overlap=map(int,m.groups())
    assert AD_overlap+MCI_overlap+N_overlap==shared
    m=re.search(r"included with (\d+) AD, (\d+) MCI and (\d+) control individuals",methods)
    a3=list(map(int,m.groups()))
    assert table["ART"]["AD_MCI_controls"]==a3
    total=int(re.search(r"total of (\d+) participants",clean(root.find('.//p[@id="Par62"]'))).group(1))
    U=table["proteomic"]["all"]+table["lipidomic"]["all"]-shared
    assert U==total
    return table, {
        "Methods_AD_MCI_controls":{"proteomic":a1,"lipidomic":a2,"ART":a3},
        "Methods_sums":{"proteomic":sum(a1),"lipidomic":sum(a2),"ART":sum(a3)},
        "Methods_shared_n":shared,"Methods_shared_AD_MCI_controls":[AD_overlap,MCI_overlap,N_overlap],
        "Table1_union_of_two_discovery_omics":U,"Discussion_reported_total":total,
        "if_ART_disjoint_all_three":U+sum(a3),"if_Discussion_total_includes_three_ART_overlap_required":U+sum(a3)-total,
        "union_using_Methods_count_of_two_discovery_omics":sum(a1)+sum(a2)-shared,
        "uses_phrase_MRI_subsets":any("sMRI data were available from a subset of study participants" in clean(k)
                                     for k in root.findall('.//table-wrap[@id="Tab1"]/table-wrap-foot//p'))
    }


def panel_audit(rows, table, cohort_counts):
    panels={}
    for panel, name in [("Fig2a","lipidomic"),("Fig3a","proteomic")]:
        tb=table[name]
        g=defaultdict(list)
        for w in rows:
            if w["panel"]==panel:
                g[w["row"]].append(w)
        assert len(g)==6
        total=tb["all"]; visible_diagnosis=tb["AD_MCI_controls"][0]+tb["AD_MCI_controls"][2]
        den={"Case-Control":visible_diagnosis,"ROD":tb["ROD"]}
        den.update({r:tb["MRI_sum"] for r in g if r not in den})
        alpha=.05/(6*len(g["ROD"]))
        pan={"N_Table1_all":total,"N_Methods_all":cohort_counts["Methods_sums"][name],
             "alpha_05_divided_by_all_fig_cells":f(alpha),"rows":{}}
        for key,a in g.items():
            public_n=den[key]; nn=len(a)
            X,Y=np.stack([compatible(x["r_printed"],x["p_printed"]) for x in a]),np.stack([
                         compatible(x["r_printed"],x["p_printed"],display="literal") for x in a])
            strict=[p_margin(x["p_printed"])[1]<alpha for x in a]
            atleast=[p_margin(x["p_printed"])[0]<alpha for x in a]
            tight=[p_val(interval(x["r_printed"],2)[1],public_n) for x in a]
            loose=[p_val(interval(x["r_printed"],0)[1],public_n) for x in a]
            centers=[p_val(float(x["r_printed"]),public_n) for x in a]
            ordered=list(np.argsort(centers))
            window={"module_cells":nn,"all_compatible_n_2sig_1sig":support(X.all(axis=0)),
                    "all_compatible_n_at_literal_printed_last_place":support(Y.all(axis=0)),
                    "n_with_max_cells_compatible":support(np.sum(X,axis=0)==int(np.max(np.sum(X,axis=0)))),
                    "max_cells_compatible":int(np.max(np.sum(X,axis=0))),
                    "cells_matching_full_Table1_N":int(X[:,total-3].sum()),
                    "cells_matching_full_Methods_N":int(X[:,cohort_counts["Methods_sums"][name]-3].sum()),
                    "cells_possible_with_n_at_most_public_phenotype_n":int(X[:,0:public_n-2].any(axis=1).sum()),
                    "cells_possible_with_n_at_most_public_phenotype_n_literal":int(Y[:,0:public_n-2].any(axis=1).sum()),
                    "N_public_phenotype_max":public_n,
                    "cells_p_definitely_below_bonferroni_as_printed":int(sum(strict)),
                    "cells_p_possibly_below_bonferroni_as_printed":int(sum(atleast)),
                    "min_p_at_max_real_n_allow_rounding_2sig":f(min(tight)),
                    "min_p_at_max_real_n_literal_rounding":f(min(loose)),
                    "cells_could_pass_at_public_n_literal_rounding":int(np.count_nonzero(np.array(loose)<alpha)),
                    "center_p_at_public_n_three_smallest":[
                        {"module":a[j]["column"],"r_printed":a[j]["r_printed"],"p_printed":a[j]["p_printed"],
                         "p_Pearson_at_public_n":f(centers[j]),
                         "print_compatible_n_2sig_1sig":support(X[j]),
                         "optimistic_p_at_public_n_literal_rounding":f(loose[j])}
                        for j in ordered[:3]]}
            pan["rows"][key]=window
        subsets=[a for key,a in g.items() if key!="Case-Control"]
        R=[i for a in subsets for i in a]
        both=pan["rows"]
        pan["incomplete_phenotype_cells_total"]=len(R)
        pan["incomplete_phenotype_cells_matching_full_N"]=sum(v["cells_matching_full_Table1_N"] for k,v in both.items() if k!="Case-Control")
        pan["incomplete_phenotype_cells_definite_p_pass_as_printed"]=sum(v["cells_p_definitely_below_bonferroni_as_printed"] for k,v in both.items() if k!="Case-Control")
        pan["incomplete_phenotype_cells_possible_p_pass_as_printed"]=sum(v["cells_p_possibly_below_bonferroni_as_printed"] for k,v in both.items() if k!="Case-Control")
        pan["incomplete_phenotype_cells_possible_p_pass_with_documented_N"]=sum(v["cells_could_pass_at_public_n_literal_rounding"] for k,v in both.items() if k!="Case-Control")
        XA=np.stack([compatible(x["r_printed"],x["p_printed"])for x in R])
        YA=np.stack([compatible(x["r_printed"],x["p_printed"],display="literal")for x in R])
        pan["common_n_all_incomplete_cells_2sig_1sig"]=support(XA.all(axis=0))
        pan["common_n_all_incomplete_cells_literal"]=support(YA.all(axis=0))
        panels[panel]=pan
    return panels


def bh(p):
    p=np.asarray(p,dtype=float)
    k=np.argsort(p); m=len(p)
    ag=np.minimum.accumulate((p[k]*m/np.arange(1,m+1))[::-1])[::-1]
    out=np.empty(m); out[k]=np.minimum(1,ag)
    return out


def s12_audit(rows):
    d={}
    for k,n in (("Fig4a",240),("FigS12A",147),("FigS12B",83)):
        a=[q for q in rows if q["panel"]==k]
        assert len(a)==25
        z=np.stack([compatible(x["r_printed"],x["p_printed"]) for x in a])
        d[k]={"cells":len(a),"expected_n":n,"cells_compatible":int(z[:,n-3].sum()),"common_n_2sig_1sig":support(z.all(axis=0))}
    a,b=([x for x in rows if x["panel"]==z] for z in ("FigS12A","FigS12B"))
    se=np.sqrt(1/(147-3)+1/(83-3))
    pvals=[]
    for A,B in zip(a,b,strict=True):
        assert (A["row"],A["column"])==(B["row"],B["column"])
        rc,rt=float(A["r_printed"]),float(B["r_printed"])
        ra,rb=interval(A["r_printed"],2),interval(B["r_printed"],2)
        ra=([v if rc>0 else -v for v in ra]);rb=([v if rt>0 else -v for v in rb])
        p_all=[2*norm.sf(abs(np.arctanh(v)-np.arctanh(w))/se) for v,w in itertools.product(ra,rb)]
        pvals.append({"lipid":A["row"],"protein":A["column"],"AD_r":rc,"CTL_r":rt,
                      "two_independent_Fisher_z_p":f(2*norm.sf(abs(np.arctanh(rc)-np.arctanh(rt))/se)),
                      "most_favorable_p_allow_rounding":f(min(p_all))})
    for x,v in zip(pvals,bh([x["two_independent_Fisher_z_p"] for x in pvals]),strict=True):
        x["BH_q"]=f(v)
    d["AD_vs_CTL_contrasts"]=sorted(pvals,key=lambda x:x["two_independent_Fisher_z_p"])
    return d


# Pixel rules derive only a count and two-dimensional sample correlation from each
# already-public raster. Fixed crop coordinates are in native source pixels.
CROPS={
"S6":("image6.tiff",[(116,65,451,344),(623,65,957,344),(116,465,451,743),(623,465,957,743),
                    (116,871,451,1149),(623,871,957,1149),(116,1278,451,1556),(623,1278,957,1556)]),
"S7":("image7.tiff",[(92,82,347,339),(506,82,761,339),(910,82,1163,339),(92,479,347,736),
                    (506,479,761,736),(908,479,1163,736),(90,884,346,1141),(495,884,747,1141),(908,884,1163,1141)]),
"S10":("image10.tiff",[(208,99,572,467),(856,99,1220,467),(208,615,572,983),(856,615,1220,983),
                      (208,1147,572,1517),(856,1147,1220,1517),(205,1679,568,2050)])}


def inspect_pixels(raw):
    res={}
    with ZipFile(io.BytesIO(raw)) as z:
        for name,(file,boxes) in CROPS.items():
            a=np.asarray(Image.open(io.BytesIO(z.read("word/media/"+file))).convert('RGB')).astype(np.int32)
            res[name]={}
            for j,(x0,y0,x1,y1) in enumerate(boxes):
                patch=a[y0:y1,x0:x1,:3]
                groups={}
                for thr in ([45,70,95] if name=="S6" else [18,32,46]):
                    if name=="S6":
                        masks=[(patch.max(axis=2)<thr)&(patch.max(axis=2)-patch.min(axis=2)<12)]
                    else:
                        colors=np.array([[248,118,109],[0,186,56],[97,156,255]],dtype=np.int32)
                        masks=[np.sum((patch-k)**2,axis=2)<thr**2 for k in colors]
                    centers,sizes=[],[]
                    for m in masks:
                        lab,_=ndi.label(m,np.ones((3,3),int))
                        area=np.bincount(lab.ravel())
                        keep=[i for i in range(1,len(area)) if 3<=area[i]<=140]
                        c=np.array(ndi.center_of_mass(m,lab,keep)).reshape((-1,2))
                        centers.extend(c)
                        sizes.append(len(c))
                    c=np.asarray(centers)
                    r,p=pearsonr(c[:,1],-c[:,0])
                    groups[str(thr)]={"components_in_color_order":sizes,"Pearson_aggregate_r":f(r),"Pearson_p_from_components":f(p)}
                res[name][chr(65+j)]=groups
    return res


def s3_control():
    margins_x=[64,124,75,29,62,38,99,159,21,20,57,22,45,60,30,36,75]
    margins_y=[51,102,96,23,66,126,107,20,45,18,42,22,61,17,24,118,78]
    n=sum(margins_x); assert n==sum(margins_y)==1016
    labels=[
        ("black","black",64,51,33,"2.5e-31"), ("blue","greenyellow",124,126,91,"1.2e-71"),
        ("grey60","turquoise",159,118,118,"1.6e-119"), ("red","blue",60,102,30,"1.9e-16"),
        ("lightyellow","lightgreen",57,45,27,"1.4e-25"), ("midnightblue","grey",22,107,12,"2.7e-7")]
    return {"feature_margins_both":n,"selected_cells":[{"ANM":i,"ART":j,"ANM_proteins":K,"ART_proteins":N,
               "overlapping_proteins":x,"printed_p":p,"recomputed_one_tailed_hypergeom":f(hypergeom.sf(x-1,n,K,N))}
               for i,j,K,N,x,p in labels]}


def run(directory):
    source=get_sources(directory)
    sha=json.loads((HERE/"sources.json").read_text())["native_objects_sha256"]
    with fitz.open(stream=source["article.pdf"],filetype="pdf") as p:
        for x in ["518","566","148"]:
            assert hashlib.sha256(p.extract_image(int(x))["image"]).hexdigest()==sha["main_pdf_xref_"+x]
    with ZipFile(io.BytesIO(source["supp.docx"])) as z:
        for n in ["image3.png","image6.tiff","image7.tiff","image10.tiff","image12.png"]:
            assert hashlib.sha256(z.read("word/media/"+n)).hexdigest()==sha["supplement_"+n]
    source_config=json.loads((HERE/"sources.json").read_text())
    assert hashlib.sha256((HERE/"published-correlations.tsv").read_bytes()).hexdigest()==source_config["correlation_transcription"]["sha256"]
    with (HERE/"published-correlations.tsv").open() as h:
        rows=list(csv.DictReader(h,delimiter="\t"))
    assert len(rows)==297
    source_table, counts=table_and_text(source["article.xml"])
    panel=panel_audit(rows,source_table,counts)
    return {"Table1":source_table,"cohort_scope":counts,"main_correlation_matrices":panel,
            "supplement_S12_reported_overlap_profiles":s12_audit(rows),
            "supplement_S3_feature_overlap_positive_control":s3_control(),
            "supplement_raster_aggregate_controls":inspect_pixels(source["supp.docx"])}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path)
    args=parser.parse_args()
    print(json.dumps(run(args.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
