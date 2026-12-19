#!/usr/bin/env python3
"""Reproduce aggregate human clinical checks for DOI 10.1186/s40035-026-00583-z.

The supplemental file contains individual records; the script does not fetch it.
The optional --supplement PATH validates our aggregate snapshot against a copy
obtained by the operator and emits only aggregate counts and statistics.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from math import acos,pi,sqrt
from pathlib import Path
import re
from urllib.request import Request,urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from PIL import Image
from scipy.stats import t

NS={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
DOI="10.1186/s40035-026-00583-z"
AXES={
    "9d":{"axis":[887.5,1155.5,742.5,474.5],"p":25,"n":28,"AUC":["0.791","0.853"]},
    "9f":{"axis":[891.5,1167.5,1250.5,974.5],"p":11,"n":13,"AUC":["0.867","0.944"]},
    "9h":{"axis":[891.5,1153.5,1745.5,1483.5],"p":14,"n":15,"AUC":["0.719","0.771"]},
}
LABELS=["plasma_TMEM9","plasma_ATP6AP1","plasma_p_tau217","CSF_TMEM9","CSF_ATP6AP1","CSF_p_tau181"]


def acquire(item,local):
    nm=item["name"]
    if local:
        b=(local/nm).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(item["url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=18) as r:
                    b=r.read()
                break
            except OSError:
                if i==2:
                    raise
    assert len(b)==item["bytes"] and sha256(b).hexdigest()==item["sha256"],nm
    return nm,b


def local_clinical_aggregate(pth,descriptor):
    b=pth.read_bytes()
    assert len(b)==descriptor["bytes"] and sha256(b).hexdigest()==descriptor["sha256"]
    doc=ET.fromstring(ZipFile(BytesIO(b)).read("word/document.xml"))
    txt=lambda e:"".join(x.text or "" for x in e.findall(".//w:t",NS))
    active=None; tabs={}
    for part in doc.find("w:body",NS):
        if part.tag.endswith("}p"):
            m=re.match(r"Table S([234])\.",txt(part).strip())
            if m:active="S"+m.group(1)
        elif part.tag.endswith("}tbl") and active:
            tabs[active]=[[txt(c) for c in q.findall("w:tc",NS)] for q in part.findall("w:tr",NS)]
            active=None
    agg={}
    for k in ("S3","S4"):
        a=tabs[k]
        ms=[int(re.search(r"n\s*=\s*(\d+)",i).group(1)) for i in a[0][1:]]
        out=[]
        for rr in a[1:]:
            fields=[list(re.fullmatch(r"R\s*=\s*(-?\d+\.\d+),\s*P\s*=\s*(\d+\.\d+)",s.strip()).groups())
                    for s in rr[1:]]
            out.append([rr[0],fields])
        agg[k]={"n":ms,"rows":out}
    sub={}
    for g in ("Control","AD"):
        a=[r for r in tabs["S2"][1:] if r[0].startswith(g)]
        pl,csf,av,fdg=({i for i,r in enumerate(a) if r[j]=="Yes"} for j in range(3,7))
        sub[g]={
            "n":len(a),"less_than_60":sum(int(r[2])<60 for r in a),
            "by_modality":list(map(len,(pl,csf,av,fdg))),
            "plasma_sex_FemaleMale":[sum(a[i][1]==s for i in pl) for s in ("Female","Male")],
            "csf_intersection_av45_fdg":list(map(len,(csf&av,csf&fdg,csf&av&fdg))),
            "plasma_intersection_av45_fdg":list(map(len,(pl&av,pl&fdg,pl&av&fdg))),
            "both_pet":len(av&fdg),
        }
    agg["S2"]=sub
    return agg


def main_text(b):
    x=ET.fromstring(b)
    st=lambda e:" ".join("".join(e.itertext()).split())
    pars=[st(q) for q in x.findall(".//sec//p")]
    fig=next(q for q in x.findall(".//fig") if st(q.find("label"))=="Fig. 9")
    c=st(fig.find("caption"))
    Q={
        "methods_report_whole_cohort_39_AD_and_42_controls":any("39 AD participants" in p and "42 age-matched controls" in p for p in pars),
        "methods_report_plasma_25_AD_ptau217_and_26_collection":any("28 controls and 26 AD patients" in p and "p-tau217) levels of 25 AD patients" in p for p in pars),
        "methods_report_CSF_15_AD_ptau181_and_16_collection":any("6 controls and 16 AD patients" in p and "p-tau181 levels of 15 AD patients" in p for p in pars),
        "body_explicit_female_9h":any("in female subjects (AUC = 0.719" in p and "0.771" in p for p in pars),
        "caption_explicit_male_AD_vs_female_controls_9h":"distinguishing male AD patients from female controls" in c,
        "caption_9g_female_control_15_AD_14":"female control subjects (n = 15) and AD patients (n = 14)" in c,
        "caption_9e_male_control_13_AD_11":"male control subjects (n = 13) and male AD patients (n = 11)" in c,
        "method_linear_regression_or_Spearman":any("associations between biomarkers were analyzed with linear regressions or spearman rank" in p.lower() for p in pars),
        "body_names_the_three_S3_regions":any("right intraparietal cortex, left intraparietal cortex, and right temporal cortex" in p for p in pars),
        "article_lists_official_registry_code":any("ChiCTR2400085313" in p for p in pars),
    }
    assert all(Q.values()),Q
    return Q


def P(r,n):
    a=abs(r)
    if a>=1:return 0.
    if n==3:return 2*acos(a)/pi
    if n==4:return 1-a
    return float(2*t.sf(a*sqrt((n-2)/(1-a*a)),n-2))


def half(s):
    return .5*10**(-len(s.partition(".")[2]))


def compatible(r,p,n):
    z=abs(float(r))
    rlo,rhi=max(0,z-half(r)),min(1,z+half(r))
    plo,phi=float(p)-half(p),float(p)+half(p)
    low,high=P(rhi,n),P(rlo,n)
    return low < phi + 1e-12 and high > plo - 1e-12


def ci_source_matrix(s):
    norm={}
    for key,frame in [(k,s[k]) for k in ("S3","S4")]:
        out={}
        for j,marker in enumerate(LABELS):
            rp=[values[j] for _,values in frame["rows"]]
            m=frame["n"][j]
            compat={n:sum(compatible(r,p,n) for r,p in rp) for n in range(3,82)}
            full=[n for n in compat if compat[n]==len(rp)]
            expected=([4] if key=="S3" else [3]) if j==5 else [m]
            assert full==expected,(key,marker,full)
            out[marker]={"printed_n":m,"cells":len(rp),"number_fitting_own_printed_n":compat[m],
                         "compatible_n_for_every_cell":full}
        norm[key]=out
    changed=[]
    for lbl,seq in s["S3"]["rows"]:
        r,p=seq[-1]
        if float(p)<.05:
            z,pr=abs(float(r)),float(p)
            n3=P(z,3)
            n3_span=[P(min(1,z+half(r)),3),P(max(0,z-half(r)),3)]
            changed.append({"region":lbl,"printed_r":r,"printed_p":p,
                  "central_P_if_n_equals_3":round(n3,9),
                  "range_if_n_equals_3_allowing_r_rounding":[round(j,9) for j in n3_span],
                  "n3_entire_range_greater_than_0p05":n3_span[0]>.05})
    assert sum(i["n3_entire_range_greater_than_0p05"] for i in changed)==2
    return {"fits_by_table_and_marker":norm,"S3_body_nominal_positives_under_printed_n":changed,
            "all_other_cells_fitting_printed_n":sum(a["number_fitting_own_printed_n"] for v in norm.values() for k,a in v.items() if k!="CSF_p_tau181"),
            "source_main_simple_correlation_control_P_CSF_r0p246_n15":round(P(.246,15),9),
            "source_main_simple_correlation_control_P_plasma_r0p629_n25":round(P(.629,25),9),
            "source_main_dual_pet_control_P_rminus0p127_n5":round(P(-.127,5),9)}


def read_aggregate_ROC_curves(data):
    im=np.asarray(Image.open(BytesIO(data)).convert("RGB"),dtype=np.int32)
    assert im.shape==(1828,1593,3)
    r,g,b=np.moveaxis(im,-1,0)
    masks={"TMEM9":(b>135)&(b-r>85)&(b-g>85),"ratio":(r>150)&(r-g>100)&(r-b>100)}
    out={}
    for key,s in AXES.items():
        x0,x1,y0,y1=s["axis"]; n=s["n"]; p=s["p"]
        cand={}
        for k,(nm,mask) in enumerate(masks.items()):
            vals=[]
            for j in range(n):
                x=round(x0+(x1-x0)*(j+.5)/n)
                yhi=round(y1+.25*(y0-y1)) if x>x0+.81*(x1-x0) else round(y0+4)
                ylo=round(y1-4)
                pp=np.flatnonzero(mask[ylo:yhi,x])+ylo
                vals.append(float((y0-np.median(pp))/(y0-y1)) if len(pp) else None)
            peak={m:sum(v is not None and abs(v-round(v*m)/m)<.01 for v in vals)
                  for m in ([p,11,12] if key=="9h" else [p])}
            step=[None if v is None else round(v*p) for v in vals]
            assert peak[p]==sum(x is not None for x in step)
            lo=[max([0]+[x for x in step[:j+1] if x is not None]) for j in range(n)]
            hi=[min([p]+[x for x in step[j:] if x is not None]) for j in range(n)]
            assert all(x<=y for x,y in zip(lo,hi))
            printed=s["AUC"][k]
            target=lambda K,M: Fraction(printed)-Fraction(1,2000)<=Fraction(K,M)<Fraction(printed)+Fraction(1,2000)
            inference={m:[a for a in range(2*m*n+1) if target(a,2*m*n)]
                       for m in ([p,11,12] if key=="9h" else [p])}
            full=[j for j in range(sum(lo),sum(hi)+1) if target(j,p*n)]
            assert full
            if key=="9h" and nm=="TMEM9":
                assert (peak[14],peak[11],sum(lo),sum(hi))==(15,1,151,151)
            cand[nm]={"visible_positive_grid_matches":peak,"visible_grid_count":sum(z is not None for z in step),
                      "step_AUC_lower_upper_before_using_published_AUC":[round(sum(lo)/(p*n),9),round(sum(hi)/(p*n),9)],
                      "pairwise_numerators_compatible_with_printed_AUC_and_image_under_no_cross_class_ties":full,
                      "published_AUC":printed,"positive_negative_counts_under_candidate":[p,n],
                      "printed_AUC_compatible_twice_pairwise_numerators_allowing_half_ties":inference}
        out[key]=cand
    return out


def main():
    p=ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--supplement",type=Path)
    p.add_argument("--manifest",type=Path,default=Path(__file__).with_name("sources.json"))
    args=p.parse_args()
    s=json.loads(args.manifest.read_text(encoding="utf-8"))
    a=s["clinical_only_aggregate_snapshot"]
    if args.supplement:
        assert local_clinical_aggregate(args.supplement,s["supplemental_local_only"])==a
    with ThreadPoolExecutor(max_workers=2) as q:
        b=dict(q.map(lambda t:acquire(t,args.source_dir),s["formal_required_objects"]))
    x,y=(b[t["name"]] for t in s["formal_required_objects"])
    age=s["registry"]["official_who_entry_known_fields"]["minimum_age_at_enrollment"]
    assert age==60
    counts={g:a["S2"][g]["less_than_60"] for g in ["AD","Control"]}
    assert counts=={"AD":6,"Control":7}
    ca=a["S2"]["AD"]["csf_intersection_av45_fdg"]; assert ca==[4,4,3]
    out={"DOI":s["doi"],"published_text_matches":main_text(x),
         "clinical_AUC_fig9":read_aggregate_ROC_curves(y),
         "S3_S4_correlation_inference":ci_source_matrix(a),
         "S2_below_WHO_minimum_age_60_aggregates":{"by_group":counts,"all":sum(counts.values()),"group_total":sum(a["S2"][g]["n"] for g in counts)},
         "S2_AD_CSF_AV45_FDG_and_both_marginal_counts":ca,
         "S2_AD_CSF_only_AV45_only_FDG_for_missing_measurement_scenario":[ca[0]-ca[2],ca[1]-ca[2]]}
    print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
