#!/usr/bin/env python3
"""Recalculate aggregate model-trait printed coefficients; emits no patient-level data."""
import argparse, csv, hashlib, io, json, re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
import fitz
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact, hypergeom, t

HERE=Path(__file__).resolve().parent
NS=np.arange(3,3001)


def F(x):
    return float(f"{float(x):.11g}")


def load_sources(directory):
    names=json.loads((HERE/"sources.json").read_text())["inputs"]
    out={}
    for name,i in names.items():
        if directory:
            b=(directory/name).read_bytes()
        else:
            req=Request(i["url"],headers={"User-Agent":"Publication aggregate audit/1.0"})
            with urlopen(req,timeout=60) as sq:
                b=sq.read()
        assert hashlib.sha256(b).hexdigest()==i["sha256"],name
        out[name]=b
    return out


def interval(token,sig=0):
    v=abs(Decimal(token))
    if sig==0:
        q=Decimal(10)**v.as_tuple().exponent
        lo,hi=v-q/2,v+q/2
    else:
        top=v.adjusted()
        q=Decimal(10)**(top-sig+1)
        below=q/10 if v==Decimal(10)**top else q
        lo,hi=v-below/2,v+q/2
    return max(0,float(lo)),min(1,float(hi))


def limits(a,sig):
    # R labels ordinarily use 2 significant digits for r and 1 for p.
    return interval(a["r_printed"],2 if sig else 0),interval(a["p_printed"],1 if sig else 0)


def pearson_p(r,n):
    return 2*t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2)


def feasible(a,sig=True):
    (rl,rh),(pl,ph)=limits(a,sig)
    return (pearson_p(rh,NS)<=ph*(1+1e-13))&(pearson_p(rl,NS)>=pl*(1-1e-13))


def box(mask):
    N=NS[mask]
    return {"min":int(N.min()) if len(N) else None,"max":int(N.max()) if len(N) else None,
            "count":len(N)}


def analyze(x):
    bymod=defaultdict(list)
    byvar=defaultdict(list)
    exceptions={}
    max_n={"Subtype":81,"Age":81,"Tumor_size":81,"Lymph_nodes":81,"Grade":74,"Ki67":74,"RFS_status":81}
    Y=np.stack([feasible(a) for a in x])
    L=np.stack([feasible(a,False) for a in x])
    for j,a in enumerate(x):
        r,p=a["r_printed"], a["p_printed"]
        var,mod=a["trait"],a["module"]
        n=max_n[var]
        q={"printed_r":r,"printed_p":p,
           "sample_n_permissible_under_common_significant_digits":box(Y[j]),
           "sample_n_permissible_allow_last_display_digit":box(L[j]),
           "p_at_N_LAR_upper_bound_using_print_r":F(pearson_p(float(r),n)),
           "p_at_N_360_using_print_r":F(pearson_p(float(r),360)),
           "matching_360_2sig_1sig":bool(Y[j,360-3]),"matching_360_literal":bool(L[j,360-3]),
           "matching_81_literal":bool(L[j,81-3]),
           "any_n_at_or_below_public_LAR_upper_bound_literal":bool(L[j,:n-2].any()),
           "any_n_at_or_below_public_whole_RNA_360_literal":bool(L[j,:360-2].any()),
           "any_n_at_or_below_465_larger_clinical_collection_literal":bool(L[j,:465-2].any())}
        bymod[mod].append((var,q))
        byvar[var].append((mod,q,j))
        if not q["matching_360_literal"]:
            exceptions[f"{mod}__{var}"]=q
    per_trait={}
    for k,lst in byvar.items():
        jj=[z[2] for z in lst]
        A=Y[jj,:]
        G=L[jj,:]
        per_trait[k]={
            "rows":len(lst),"upper_bound_LAR_numeric_trait":max_n[k],
            "compatible_360_in_declared_trait":int(A[:,360-3].sum()),
            "compatible_360_literal":int(G[:,360-3].sum()),
            "compatible_at_most_LAR_n_literal":sum(f["any_n_at_or_below_public_LAR_upper_bound_literal"] for m,f,i in lst),
            "n_common_all_cells_literal":box(G.all(axis=0)),
            "n_of_max_agreement_literal":box(G.sum(axis=0)==G.sum(axis=0).max()),
            "max_matching_count_literal":int(G.sum(axis=0).max()),
        }
    trimmed=L[:,360-3].copy()
    return {
        "all_cells":len(x),"total_printed_N_360_2sig":int(Y[:,360-3].sum()),
        "total_printed_N_360_literal":int(L[:,360-3].sum()),
        "total_printed_N_81_literal":int(L[:,81-3].sum()),
        "all_cells_common_n_literal":box(L.all(axis=0)),
        "n_common_for_360_compatible_cells_literal":box(L[trimmed,:].all(axis=0)),
        "range_with_most_compatible_cells_literal":box(L.sum(axis=0)==L.sum(axis=0).max()),
        "max_count_matching_any_n_literal":int(L.sum(axis=0).max()),
        "by_trait":per_trait,"n360_exceptions":exceptions,
        "cells":{m:dict(a)for m,a in bymod.items()},
    }


def clean(s):
    return " ".join("".join(s.itertext()).split())


def source_controls(files):
    with fitz.open(stream=files["supp.pdf"],filetype="pdf") as d:
        s=d[0].get_text(sort=True)
    assert re.search(r"LAR \(N\s*=\s*81\)",s) and re.search(r"non-LAR \(N\s*=\s*279\)",s),s[:500]
    z=re.sub(r"\s+"," ",s)
    for n,pct in [(44,"54.321"),(99,"35.484"),(37,"45.679"),(179,"64.158"),
                  (48,"59.259"),(7,"8.642"),(60,"74.074")]:
        assert f"{n} ({pct}%)" in z
    x=ET.fromstring(files["article.xml"])
    doc=" ".join(clean(x).split()).lower()
    assert "performed exclusively on lar tumor transcriptomes" in doc
    assert "cohort-specific median" in doc
    assert "optimal cut-off derived from the fuscc-tnbc training set" in doc
    assert "n = 360" in doc
    assert "highest cross-validated c-index in the training set" in doc
    with fitz.open(stream=files["article.pdf"],filetype="pdf") as d:
        im=d.extract_image(224)
        assert im["width"]==im["height"]==462
        assert d[10].get_image_rects(224)
        digest=hashlib.sha256(im["image"]).hexdigest()
    assert digest==json.loads((HERE/"sources.json").read_text())["fig4h_embedded_image_sha256"]
    return {"signed_clinic_public_table_n":{"LAR":81,"non_LAR":279,"RNA_total":360,"larger_collection_all":465},
            "LAR_grade_complete":74,"LAR_Ki67_complete":74,"LAR_Age_complete":81,
            "pearson_subtype_for_a_single_constant_LAR_label_defined":False,
            "synthetic_constant_control_sd":F(np.std(np.full(81,1))),
            "stratified_conditional_max_all_n":360}


def baseline():
    labels={
        "Age_under60_vs_atleast60": ([[39,42],[224,55]],"<.001"),
        "Menopause_yes_no": ([[65,16],[159,116]],"<.001"),
        "Size_le2_vs_gt2": ([[29,52],[102,176]],"1.000"),
        "Grade_le2_vs_gt2": ([[26,48],[38,213]],"<.001"),
        "Ki67_le14_vs_gt14": ([[14,60],[14,262]],"<.001"),
        "Lymph_node_positive_negative": ([[44,37],[99,179]],"<.001")}
    ret={}
    for lab,(a,p) in labels.items():
        ret[lab]={"sum_complete":sum(map(sum,a)),"counts_LAR_then_non_LAR":a,"printed_p":p,
                  "two_sided_Fisher":F(fisher_exact(a).pvalue),
                  "Pearson_chi_square_no_continuity_correction":F(chi2_contingency(a,correction=False).pvalue),
                  "Pearson_chi_square_with_continuity_correction":F(chi2_contingency(a,correction=True).pvalue)}
    ret["Lymph_node_positive_negative"]["one_sided_Fisher_LAR_higher"]=F(fisher_exact(labels["Lymph_node_positive_negative"][0],alternative="greater").pvalue)
    return ret


def run(dir):
    data=load_sources(dir)
    tsv=HERE/"published-fig4h.tsv"
    assert hashlib.sha256(tsv.read_bytes()).hexdigest()==json.loads((HERE/"sources.json").read_text())["transcription_sha256"]
    with tsv.open() as g:
        rows=list(csv.DictReader(g,delimiter="\t"))
    assert len(rows)==70
    s=source_controls(data)
    return {"source_scope":s,"Figure_4H_numeric_audit":analyze(rows),"Table_S1_baseline_controls":baseline()}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    print(json.dumps(run(p.parse_args().source_dir),ensure_ascii=False,indent=2,sort_keys=True))
