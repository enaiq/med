#!/usr/bin/env python3
"""Reconstruct published aggregate confusion matrices; no participant data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import lru_cache
import http.client
import hashlib
import io
import json
from pathlib import Path
import re
from itertools import product
from urllib.request import Request, urlopen

import fitz
import numpy as np
from PIL import Image
from scipy import ndimage,stats

SOURCE=Path(__file__).resolve().with_name("sources.json")
DECIMAL=9


def rnd(a):
    return round(float(a),DECIMAL)


def read(row,local):
    if local:
        raw=(local/row["name"]).read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(Request(row["url"],headers={"User-Agent":"public-aggregate-audit/1.0"}),timeout=17) as f:
                    raw=f.read()
                break
            except (OSError,http.client.HTTPException):
                if attempt==2:
                    raise
    assert (len(raw),hashlib.sha256(raw).hexdigest())==(row["bytes"],row["sha256"]),row["name"]
    return raw


def verify_sources(spec,local):
    with ThreadPoolExecutor(max_workers=4) as pool:
        files={row["name"]:b for row,b in zip(spec["files"],pool.map(lambda x:read(x,local),spec["files"]))}
    for key in ("003","004"):
        with fitz.open(stream=files[f"{key}-pdf.pdf"],filetype="pdf") as doc:
            pg=doc[4].get_text(sort=True,flags=fitz.TEXTFLAGS_TEXT)
            text="\n".join(p.get_text(sort=True,flags=fitz.TEXTFLAGS_TEXT) for p in doc)
        collapsed=re.sub(r"\s+","",text).replace("−","-").replace("～","~")
        for x in spec["papers"][key]["ethics"]:
            assert x in collapsed
        if key=="003":
            for needle in ["P>0.05","2.213","0.031","102(82.3)","19(44.2)","61(84.7)","9(34.6)","24(55.8)","17(65.4)"]:
                assert needle in collapsed,needle
        else:
            assert "P<0.05" in collapsed
            assert collapsed.count("差异无统计学意义（P=0.015~0.047）")>=2
        for group in spec["tables"][key].values():
            for row in group:
                auc=row[1]
                # Table 3 is published as vector text in the final PDF as well as a separate PNG.
                pattern=re.escape(auc)+r"\s*\([^)]+\)\s*"+r"\s+".join(map(re.escape,row[2:]))+r"(?:\s|$)"
                assert re.search(pattern,pg), (key,row)
        for table in ("T002","T003"):
            assert files[f"{key}-{table}.png"].startswith(b"\x89PNG\r\n\x1a\n")
    return files["003-F004.png"]


@lru_cache(None)
def printed_fraction(s,as_fraction):
    step=Fraction(1,10**len(s.partition(".")[2]))
    k=1 if as_fraction else 100
    return ((Fraction(s)-step/2)/k,(Fraction(s)+step/2)/k)


def match(v,s,is_frac=False):
    if v is None:
        return False
    lo,hi=printed_fraction(s,is_frac)
    return lo<=v<=hi


def metrics(tp,tn,pos,neg):
    fp,fn=neg-tn,pos-tp
    q=lambda a,b:Fraction(a,b) if b else None
    return {"SEN":q(tp,pos),"SPE":q(tn,neg),"PPV":q(tp,tp+fp),"NPV":q(tn,tn+fn),
            "ACC":q(tp+tn,pos+neg),"J":q(tp,pos)+q(tn,neg)-1}


def meets(di,expected,keys):
    return all(match(di[k],expected[k],k=="J") for k in keys)


def presented(m,flip_rates,flip_predictive):
    q=dict(m)
    if flip_rates:
        q["SEN"],q["SPE"]=m["SPE"],m["SEN"]
    if flip_predictive:
        q["PPV"],q["NPV"]=m["NPV"],m["PPV"]
    return q


def confusion(tp,tn,pos,neg):
    return {"TP":tp,"TN":tn,"FP":neg-tn,"FN":pos-tp}


def metrics_as_print(m):
    return {k:rnd(v if k=="J" else v*100) if v is not None else None for k,v in m.items()}


@lru_cache(None)
def all_matrices(pos,neg):
    return [(tp,tn,metrics(tp,tn,pos,neg)) for tp,tn in product(range(pos+1),range(neg+1))]


def find_matrices(pos,neg,expected,keys,flips_rates=(False,),flips_pred=(False,)):
    result=[]
    for tp,tn,m in all_matrices(pos,neg):
        for fr,fp in product(flips_rates,flips_pred):
            if meets(presented(m,fr,fp),expected,keys):
                result.append({"swap_SEN_SPE":fr,"swap_PPV_NPV":fp,
                               "clinical_positive_confusion":confusion(tp,tn,pos,neg),
                               "clinical_positive_exact_metrics":metrics_as_print(m)})
    return result


def orient_table(pos,neg,columns,rows):
    result={}
    for name,auc,*vals in rows:
        p=dict(zip(columns,vals))
        # Point sets reconstructed independently for the threshold metrics and predictive values.
        rates=find_matrices(pos,neg,p,("SEN","SPE"),(False,True))
        baseline=find_matrices(pos,neg,p,("SEN","SPE","ACC"),(False,True))
        noacc=find_matrices(pos,neg,p,("SEN","SPE","PPV","NPV","J"),(False,True),(False,True))
        full=find_matrices(pos,neg,p,tuple(columns),(False,True),(False,True))
        joint_without_j=find_matrices(pos,neg,p,("SEN","SPE","ACC","PPV","NPV"),(False,True),(False,True))
        valuegroup=find_matrices(pos,neg,p,("PPV","NPV","J"),(False,),(False,True))
        result[name]={"AUC":auc,"printed":p,"by_rates":rates,"by_rates_and_accuracy":baseline,"by_all_fields":full,
                      "by_all_except_accuracy":noacc,
                      "by_all_except_Youden":joint_without_j,
                      "by_predictive_values_and_Youden":valuegroup}
    return result


def positive_case_from_counts(row,which):
    npos=row["positive"];nneg=row["negative"];m=row["binary_lnr"];tp=m["tp"];tn=m["tn"]
    assert tp+m["fn"]==npos and tn+m["fp"]==nneg
    clin=metrics(tp,tn,npos,nneg)
    # A single binary score has exactly one nontrivial ROC corner under either choice.
    fzero=(1-clin["SPE"],clin["SEN"])
    fone=(1-clin["SEN"],clin["SPE"])
    return {"case_counts":confusion(tp,tn,npos,nneg),"AUC_both_orientations":rnd((clin["SEN"]+clin["SPE"])/2),
            "clinical_positive_metrics":metrics_as_print(clin),
            "pathology_positive_corner_FPR_TPR":list(map(rnd,fzero)),
            "pathology_negative_corner_FPR_TPR":list(map(rnd,fone))}


def get_age(row):
    a,b=row["age"]
    def t(welch):
        av=a["sd"]**2/a["n"]
        bv=b["sd"]**2/b["n"]
        if welch:
            se=(av+bv)**.5
            df=(av+bv)**2/(av*av/(a["n"]-1)+bv*bv/(b["n"]-1))
        else:
            df=a["n"]+b["n"]-2
            mse=((a["n"]-1)*a["sd"]**2+(b["n"]-1)*b["sd"]**2)/df
            se=(mse*(1/a["n"]+1/b["n"]))**.5
        ts=(a["mean"]-b["mean"])/se
        return {"t":rnd(ts),"df":rnd(df),"p_two_sided":rnd(2*stats.t.sf(abs(ts),df))}
    return {"printed_p":row["age_printed_p"],"Welch":t(True),"pooled":t(False)}


def model_geometry(raw,lrs,spec):
    if raw is None:
        return spec["figure4_geometry"]["frozen_residuals"]
    rgb=np.array(Image.open(io.BytesIO(raw)).convert("RGB")).astype(np.int16)
    assert list(rgb.shape[:2][::-1])==spec["figure4_geometry"]["native_dims"]
    red,green,blue=np.moveaxis(rgb,-1,0)
    # Isolate the journal's orange binary LNr polyline; omit the lower text legend.
    orange=(red>165)&(green>70)&(green<190)&(red-green>22)&(green-blue>30)&(red-blue>65)
    result={}
    for key,box in spec["figure4_geometry"]["frames"].items():
        l,r,t,b=box
        area=orange[t:b+1,l:r+1].copy()
        area[274-t:,:]=False
        edt=ndimage.distance_transform_edt(~area)
        result[key]={}
        for label in ("positive","negative"):
            xp,yp=lrs[key][f"pathology_{label}_corner_FPR_TPR"]
            q=np.linspace(.08,.95,300)
            yy=np.interp(q,[0,xp,1],[0,yp,1])
            xxx=np.round(q*(r-l)).astype(int)
            yyy=np.round((1-yy)*(b-t)).astype(int)
            use=(yyy<268-t)
            d=edt[yyy[use],xxx[use]]
            result[key][label]={"median_px":rnd(np.median(d)),"mean_px":rnd(np.mean(d)),
                                "n_within_3_px":int((d<=3).sum()),"n_sampled":len(d)}
    assert result==spec["figure4_geometry"]["frozen_residuals"],result
    return result


def analyze(spec,raw):
    o={}
    for title,info in spec["papers"].items():
        o[title]={}
        for stage,cohort in info["cohorts"].items():
            rows=spec["tables"][title][stage]
            result=orient_table(cohort["positive"],cohort["negative"],info["metric_columns"],rows)
            m=list(result.values())
            o[title][stage]={"normative_group_sizes":{"positive":cohort["positive"],"negative":cohort["negative"]},
                 "table":result,"number_of_rows":len(rows),
                 "rates_only_orientation_count":{
                      k:sum(len(v["by_rates"])==1 and v["by_rates"][0]["swap_SEN_SPE"]==swap
                            for v in m) for k,swap in [("clinical",False),("flipped",True)]},
                 "rates_and_accuracy_orientation_count":{
                      k:sum(len(v["by_rates_and_accuracy"])==1 and v["by_rates_and_accuracy"][0]["swap_SEN_SPE"]==swap
                            for v in m) for k,swap in [("clinical",False),("flipped",True)]},
                 "fully_recovered_orientation_count":{
                      k:sum(len(v["by_all_fields"])==1 and (v["by_all_fields"][0]["swap_SEN_SPE"],
                            v["by_all_fields"][0]["swap_PPV_NPV"])==ssss for v in m) for k,ssss in
                           [("neither",(False,False)),("rates_only",(True,False)),("predictive_only",(False,True)),
                            ("both",(True,True))]}}
    combo=o["003"]["external"]["table"]["Combined"]
    assert len(combo["by_rates_and_accuracy"])==len(combo["by_predictive_values_and_Youden"])==1
    ds=[combo[k][0]["clinical_positive_confusion"] for k in ["by_rates_and_accuracy","by_predictive_values_and_Youden"]]
    dominance=ds[0]["TP"]<ds[1]["TP"] and ds[0]["TN"]<ds[1]["TN"]
    assert dominance and not combo["by_all_fields"]
    lrs={k:positive_case_from_counts(v,k) for k,v in spec["papers"]["003"]["cohorts"].items()}
    source_overlap={}
    for k in ("train","external"):
        a=spec["papers"]["003"]["cohorts"][k]; b=spec["papers"]["004"]["cohorts"][k]
        source_overlap[k]={"003_all_squamous_total":a["positive"]+a["negative"],
             "004_squamous_count":sum(b["squamous"]),"004_other_count":sum(b["other"]),
             "NACT_cycle_counts_delta_004_minus_003":[x-y for x,y in zip(b["cycles"],a["cycles"])]}
    return {"papers":o,
       "003_external_combined_two_operating_points":{"clinical_positive_counts_from_SEN_SPE_ACC":ds[0],
          "clinical_positive_counts_from_swapped_PPV_NPV_Youden":ds[1],"second_strictly_dominates_first":dominance},
       "003_LNr_independent_from_table2":lrs,"003_Figure4_orange_axis_replay":model_geometry(raw,lrs,spec),
       "003_age_comparison":{k:get_age(v) for k,v in spec["papers"]["003"]["cohorts"].items()},
       "004_unadjusted_alpha_and_alternate_family":{"reported_P_range":spec["significance_004"]["printed_range"],
          "paper_alpha":.05,"all_three_named_comparisons_below_paper_alpha":True,
          "illustrative_6_comparison_Bonferroni_raw_threshold":rnd(.05/6)},
       "cross_paper_squamous_counts_not_individual_linkage":source_overlap,
       "table_004_external_AxDWI_and_SagT2WI_printed_point_metrics_identical":o["004"]["external"]["table"]["Ax_DWI"]["printed"]==o["004"]["external"]["table"]["Sag_T2WI"]["printed"]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--online",action="store_true")
    group.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    spec=json.loads(SOURCE.read_text())
    raw=verify_sources(spec,args.source_dir) if args.online or args.source_dir else None
    print(json.dumps(analyze(spec,raw),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
