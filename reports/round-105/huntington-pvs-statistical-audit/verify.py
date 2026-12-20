#!/usr/bin/env python3
"""Verify published aggregate numbers and reproduce two conditional mechanisms."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
from itertools import combinations, product
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy import ndimage, stats

SOURCE = Path(__file__).resolve().with_name("sources.json")
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
DIGITS = 11


def rd(x):
    return round(float(x), DIGITS)


def bounded(x):
    z = x.partition(".")[2]
    d = 10.**(-len(z))/2 if z else 0.5
    return float(x)-d,float(x)+d


def print_p_bounds(x):
    return (0.,float(x[1:])) if x.startswith("<") else bounded(x)


def split_path(entry, local):
    if local is None:
        request = Request(entry["url"], headers={"User-Agent":"public-aggregate-audit/1.0"})
        with urlopen(request, timeout=21) as f:
            raw=f.read()
    else:
        raw=(local/entry["name"]).read_bytes()
    identity=(len(raw),hashlib.sha256(raw).hexdigest())
    assert identity==(entry["bytes"],entry["sha256"]), (entry["name"],identity)
    return raw


def source_checks(spec,folder):
    entries=[e for e in spec["snapshots"] if "url" in e or
             (folder is not None and (folder/e["name"]).is_file())]
    with ThreadPoolExecutor(max_workers=5) as pool:
        sources={e["name"]:raw for e,raw in zip(entries,
                 pool.map(lambda e:split_path(e,folder),entries))}
    xml = ET.fromstring(sources["article.xml"])
    text = " ".join("".join(xml.find("body").itertext()).split()).replace("− ","-").replace("−","-")
    atlas=spec["aggregate_transcription"]
    assert "49 healthy controls, 32 pre-HD individuals and 25 HD patients" in text
    captions=[" ".join("".join(p.itertext()).split()) for p in xml.iter("caption")]
    assert any("Correlations of global-brain PVS volume proportion" in s and "after age adjustment" in s for s in captions)
    for item in atlas["corrs"]:
        pp=item["p"]
        marker=(r"P\s*<\s*"+re.escape(pp[1:])) if pp.startswith("<") else (r"P\s*=\s*"+re.escape(pp))
        assert re.search(r"r\s*=\s*"+re.escape(item["r"])+r",\s*"+marker+r"\b",text), item
    for item in atlas["age_pairs"]+atlas["BGpPVS_F"]["pairs"]:
        pp=item["p"]
        marker=(r"P\s*<\s*"+re.escape(pp[1:])) if pp.startswith("<") else (r"P\s*=\s*"+re.escape(pp))
        assert re.search(r"F\s*=\s*"+re.escape(item["F"])+r",\s*"+marker+r"\b",text),item
    assert "the average value of DSC was 0.85" in text
    assert "the DSC was 0.76" in text
    with ZipFile(io.BytesIO(sources["supplement.docx"])) as z:
        doc=ET.fromstring(z.read("word/document.xml"))
    flatten=lambda el:"".join(w.text or "" for w in el.findall(".//w:t",NS)).strip()
    tables=[[[flatten(c) for c in row.findall("w:tc",NS)] for row in t.findall("w:tr",NS)]
            for t in doc.findall(".//w:tbl",NS)]
    assert len(tables)==2
    t1={r[0]:r[1:] for r in tables[0]}
    for i,g in enumerate(atlas["groups"]):
        assert t1["Number"][i]==str(g["n"])
        assert t1["Female, n (%)"][i].split()[0]==str(g["female"])
        assert t1["Age, mean (SD), years"][i]==g["mean_age"]+" ("+g["sd_age"]+")"
    assert t1["Age, mean (SD), years"][-1]==atlas["age_joint_p"]
    assert t1["Female, n (%)"][-1]==atlas["sex_p"]
    t2={r[0]:r[1:] for r in tables[1]}
    assert t2["Stroop Word Reading test"][1]=="-0.35*"
    assert t2["Symbol Digit Modality Test"][1]=="-0.39**"
    for label in ("Stroop Word Reading test","Stroop Color Naming test","Stroop Interference test","Symbol Digit Modality Test"):
        assert not t2[label][0].endswith("*")
    assert all(not t2[label][1].endswith("*") for label in ("Stroop Color Naming test","Stroop Interference test"))
    dtext=" ".join(flatten(el) for el in doc.findall("./w:body/w:p",NS))
    for a in ["10 samples from each group", "a subset of 30 sample", "5-fold cross-validation", "80% training (24 samples)", "20% (6 samples) validation", "26-neighbor connectivity", "a cluster of the predicted PVS volume included at least one voxel", "a cluster of the manually annotated PVS volume included no voxels", "BG-PVS volumes over BG volumes", "caudate, putamen and pallidum", "linear regression was used to compare age", "partial correlation analysis"]:
        assert a in dtext, a
    if "figure1.jpg" in sources:
        assert sources["figure1.jpg"].startswith(b"\xff\xd8")
    body = lambda k:" ".join("".join(ET.fromstring(sources[k]).find("body").itertext()).split())
    lian=body("lian.xml")
    assert "number of predicted PVS voxels inside the ground-truth PVS segmentation" in lian
    assert all(re.search(x,lian) for x in [r"0\.77\s*±\s*0\.06",r"0\.74\s*±\s*0\.12",r"0\.83\s*±\s*0\.05"])
    zhang=body("zhang.xml")
    assert "predicted PVS voxels inside the ground-truth PVS segmentation" in zhang
    assert re.search(r"66\s*%",body("zhang.xml")+" ".join(ET.fromstring(sources["zhang.xml"]).find(".//abstract").itertext()))
    bout=body("boutinaud.xml")
    assert "26-neighbor connectivity rule" in bout
    assert "a cluster of the manually annotated PVS volume was assigned to the FN class" in bout
    doc=ET.fromstring(sources["boutinaud.xml"])
    for tabtag,rowvals in ([("TABLE 2",["0.4","0.62","0.70","0.66"]),("TABLE 3",["0.4","0.71","0.76","0.73"])]):
        tab=next(e for e in doc.iter("table-wrap") if "".join(e.find("label").itertext()).strip().upper()==tabtag)
        rows=[["".join(y.itertext()).strip().rstrip("*") for y in x.findall("td")] for x in tab.findall(".//tr")]
        assert any(rowvals==row[1:5] for row in rows), (tabtag,rows)


def pcor(r,n,k,sides=2):
    df=n-k-2
    return sides*stats.t.sf(r*math.sqrt(df/(1-r*r)),df)


def compatible_p_n(rlow,rhigh,plo,phi,k,upper,sides=2):
    return [n for n in range(k+3,upper+1)
            if pcor(rhigh,n,k,sides)<phi and pcor(rlow,n,k,sides)>=plo]


def interval(vals):
    return [min(vals),max(vals)] if vals else None


def get_correlation(row,upper):
    absr_low,absr_up=sorted(map(abs,bounded(row["r"])))
    plo,phi=print_p_bounds(row["p"])
    n,k=row["n"],row["k"]
    nd_two=compatible_p_n(absr_low,absr_up,plo,phi,k,upper)
    nd_one=compatible_p_n(absr_low,absr_up,plo,phi,k,upper,1)
    return {
        "panel":row["panel"],"cap_n":n,"adjustment_count":k,
        "printed_r":row["r"],"printed_p":row["p"],
        "two_sided_at_cap_given_printed_r":rd(pcor(abs(float(row["r"])),n,k)),
        "two_sided_p_range_at_cap":list(map(rd,[pcor(absr_up,n,k),pcor(absr_low,n,k)])),
        "compatible_n_range_through_total_n_two_sided":interval(nd_two),
        "compatible_n_range_through_cap_two_sided":interval([x for x in nd_two if x<=n]),
        "compatible_n_range_through_cap_one_sided_sensitivity":interval([x for x in nd_one if x<=n])
    }


def f_stat(a,s,b,t,n,m,welch=False):
    if welch:
        denominator=s*s/n+t*t/m
    else:
        denominator=(((n-1)*s*s+(m-1)*t*t)/(n+m-2))*(1/n+1/m)
    return (a-b)**2/denominator


def exact_age_pair(group1,group2,printed):
    n,m=group1["n"],group2["n"]
    texts=[group1["mean_age"],group1["sd_age"],group2["mean_age"],group2["sd_age"]]
    values=list(map(float,texts))
    combos=list(product(*map(bounded,texts)))
    p_lo,p_hi=bounded(printed)
    mode_out={}
    for mode in ("pairwise_unweighted_OLS","Welch_squared_t"):
        w=(mode=="Welch_squared_t")
        vals=[f_stat(*x,n,m,w) for x in combos]
        lo,hi=min(vals),max(vals)
        mode_out[mode]={"nominal":rd(f_stat(*values,n,m,w)),
                        "rounded_summary_F_range":list(map(rd,[lo,hi])),
                        "printed_F_compatible":lo<p_hi and hi>=p_lo}
    return mode_out


def pooled_three_group_age_contrast(a,b,groups,printed):
    total=sum(g["n"] for g in groups)
    df=total-len(groups)
    sum_squares=lambda chooser:sum((g["n"]-1)*chooser(g["sd_age"])**2 for g in groups)
    mse=sum_squares(float)/df
    mlo=sum_squares(lambda s:bounded(s)[0])/df
    mhi=sum_squares(lambda s:bounded(s)[1])/df
    delta_sq=(float(a["mean_age"])-float(b["mean_age"]))**2
    deltas=[(x-y)**2 for x,y in product(bounded(a["mean_age"]),bounded(b["mean_age"]))]
    scale=1/a["n"]+1/b["n"]
    lo, hi = min(deltas)/(scale*mhi), max(deltas)/(scale*mlo)
    p_lo,p_hi=bounded(printed)
    return {"nominal":rd(delta_sq/(scale*mse)),"residual_df":df,
            "rounded_summary_F_range":list(map(rd,[lo,hi])),"printed_F_compatible":lo<p_hi and hi>=p_lo}


def joint_age(groups):
    n=sum(g["n"] for g in groups)
    ssb_nom=ssb_lo=ssb_hi=0.
    for g1,g2 in combinations(groups,2):
        m1,m2=float(g1["mean_age"]),float(g2["mean_age"])
        b1,b2=bounded(g1["mean_age"]),bounded(g2["mean_age"])
        ends=[x-y for x,y in product(b1,b2)]
        assert max(ends)<0 or min(ends)>0
        w=g1["n"]*g2["n"]/n
        ssb_nom+=w*(m1-m2)**2
        ssb_lo+=w*min(x*x for x in ends)
        ssb_hi+=w*max(x*x for x in ends)
    sw=sum((g["n"]-1)*float(g["sd_age"])**2 for g in groups)
    swlo=sum((g["n"]-1)*bounded(g["sd_age"])[0]**2 for g in groups)
    swhi=sum((g["n"]-1)*bounded(g["sd_age"])[1]**2 for g in groups)
    f0=(ssb_nom/2)/(sw/(n-3))
    flo,fhi=(ssb_lo/2)/(swhi/(n-3)),(ssb_hi/2)/(swlo/(n-3))
    return {"nominal_F":rd(f0),"nominal_P":rd(stats.f.sf(f0,2,n-3)),
            "F_outer_bounds":list(map(rd,[flo,fhi])),
            "P_outer_bounds":list(map(rd,[stats.f.sf(fhi,2,n-3),stats.f.sf(flo,2,n-3)]))}


def holm(ps):
    indexed=sorted(enumerate(ps),key=lambda z:z[1])
    result=[None]*len(ps)
    top=0
    for i,(j,x) in enumerate(indexed):
        top=max(top,x*(len(ps)-i))
        result[j]=min(top,1)
    return result


def multiplicity(atlas):
    rows=atlas["cognitive"]["raw_p"]
    two=[float(x[1]) for x in rows]
    n=atlas["cognitive"]["n_tests"]
    num=atlas["cognitive"]["n_pvs_metrics"]
    result={}
    for size in (n,n*num):
        adjusted=holm(two+[1.]*(size-2))
        bounds=[list(map(rd,holm(list(t)+[1.]*(size-2))[:2])) for t in product(*[bounded(x[1]) for x in rows])]
        result[f"specified_family_{size}"]={"adjusted_P":list(map(rd,adjusted[:2])),
             "rounded_P_outer_bounds":[[min(v[i] for v in bounds),max(v[i] for v in bounds)] for i in (0,1)]}
    return {"ordered_labels":[x[0] for x in rows],"unstarred_other_cognitive_cells":atlas["cognitive"]["other_cells_unstarred"],
            **result}


def residue_coef(x,y,age):
    design=np.vstack((np.ones(len(age)),age)).T
    resid = lambda z:z-design@np.linalg.lstsq(design,z,rcond=None)[0]
    return rd(np.corrcoef(resid(x),resid(y))[0,1])


def ratio_control():
    levels=(np.array([35.,50.,65.]),[1.6,2.,2.4],[2.,3.,4.],[3.,3.8,4.6],[1.5,2.,2.5])
    age,num,c,u,g=np.array(list(product(*levels))).T
    scale = 1 - .005*(age-50)
    c,u,g=c*scale,u*scale,g*scale
    bg=c+u+g
    metrics=[("unscaled_numerator",num),("denominator_is_constant",num/bg.mean()),("denominator_contains_response",num/bg)]
    return {"artificial_observations":len(age),"seed":"none: complete Cartesian product",
            "age_adjusted_partial_r":[{"metric":name,"caudate_style":residue_coef(y,c,age),"putamen_style":residue_coef(y,u,age)}
                                  for name,y in metrics]}


def clusters():
    template=np.zeros((12,26,12),bool)
    truth=template.copy()
    truth[1,1:22,1]=True
    truth[5,2:4,2]=True
    truth[8,2:4,2]=True
    bad=template.copy()
    bad[1,1:21:2,1]=True
    good=template.copy()
    good[1,1,1]=good[5,2,2]=good[8,2,2]=True
    fused=template.copy()
    fused[1:9,1,1]=True
    fused[5,2,2]=fused[8,2,2]=True
    conn=np.ones((3,3,3),bool)
    ts,nt=ndimage.label(truth,structure=conn)
    def match_size(edges,nt):
        adj={i:{j for i0,j in edges if i0==i} for i in range(1,nt+1)}
        memo={}
        def aug(i,seen):
            for j in sorted(adj[i]-seen):
                seen.add(j)
                if j not in memo or aug(memo[j],seen):
                    memo[j]=i
                    return True
            return False
        return sum(aug(i,set()) for i in range(1,nt+1))
    def scores(tp,fp,fn):
        return {"TP":tp,"FP":fp,"FN":fn,"SEN":rd(tp/(tp+fn)),"PPV":rd(tp/(tp+fp)),"DSC":rd(2*tp/(2*tp+fn+fp))}
    def play(pred):
        lp,npred=ndimage.label(pred,structure=conn)
        edges=set(map(tuple,np.column_stack((ts[truth & pred],lp[truth & pred]))))
        hits_truth=len({x[0] for x in edges})
        hits_pred=len({x[1] for x in edges})
        matched=match_size(edges,nt)
        ov=int((truth & pred).sum())
        return {"voxel_overlap":scores(ov,int(pred.sum())-ov,int(truth.sum())-ov),"manual_clusters":nt,"predicted_clusters":npred,"manual_clusters_hit":hits_truth,
                "manual_coverage":rd(hits_truth/nt),
                "published_counting":scores(hits_pred,npred-hits_pred,nt-hits_truth),
                "one_to_one":scores(matched,npred-matched,nt-matched)}
    return {"fragmentation_scenario":play(bad),"fusion_scenario":play(fused),"one_hit_per_manual_cluster_control":play(good)}


def analyze(spec):
    atlas=spec["aggregate_transcription"]
    grouping={v["name"]:v for v in atlas["groups"]}
    total=sum(x["n"] for x in atlas["groups"])
    corrs={x["code"]:get_correlation(x,total) for x in atlas["corrs"]}
    age={}
    for row in atlas["age_pairs"]:
        a,b=(grouping[x] for x in row["groups"])
        result=exact_age_pair(a,b,row["F"])
        result["three_group_common_MSE_contrast"]=pooled_three_group_age_contrast(a,b,atlas["groups"],row["F"])
        df=a["n"]+b["n"]-2
        age["_versus_".join(row["groups"])]={"printed":row["F"],"groupwise":result,
                                             "p_from_printed_F_pairwise_OLS":rd(stats.f.sf(float(row["F"]),1,df))}
    bg={}
    for row in atlas["BGpPVS_F"]["pairs"]:
        a,b=(grouping[x] for x in row["groups"])
        f=float(row["F"])
        p1=stats.f.sf(f,1,a["n"]+b["n"]-3)
        p2=stats.f.sf(f,1,total-4)
        bg["_versus_".join(row["groups"])]={"printed_F":row["F"],"printed_P":row["p"],
          "p_pairwise_OLS_with_age":rd(p1),"p_joint_OLS_with_age":rd(p2),
          "three_comparison_Bonferroni_pairwise_OLS":rd(3*p1),
          "three_comparison_Bonferroni_joint_OLS":rd(3*p2)}
    sex=stats.chi2_contingency([[g["female"],g["n"]-g["female"]] for g in atlas["groups"]])
    q=atlas["segmentation"]
    selected=q["per_group_labeled"]*len(atlas["groups"])
    assert selected==q["per_fold_training"]+q["per_fold_validation"]==q["folds"]*q["per_fold_validation"]
    # Control: the published Dice values are compatible with single-threshold algebra after rounding.
    harmonic=lambda p,s:2*p*s/(p+s)
    v={}
    for key in ("train","validation"):
        m=q[key]
        ppv,sen=bounded(m["PPV"]),bounded(m["SEN"])
        dlo,dhi=bounded(m["DSC"])
        lo,hi=harmonic(ppv[0],sen[0]),harmonic(ppv[1],sen[1])
        v[key]={"published":m,"point_harmonic_DSC":rd(harmonic(float(m["PPV"]),float(m["SEN"]))),
                "DSC_range_from_rounded_PPV_SEN":list(map(rd,[lo,hi])),
                "rounded_DSC_could_match":lo<dhi and hi>=dlo}
    return {"doi":spec["doi"],"correlation":corrs,"age_pairs":age,
            "conditional_joint_age_OLS":joint_age(atlas["groups"]),
            "BG_group_comparison_on_same_F":bg,"cognitive_family_sensitivity":multiplicity(atlas),
            "segmentation":{"n_total":total,"explicit_manual_label_subset":selected,
                           "per_internal_fold_training":q["per_fold_training"],
                           "per_internal_fold_validation":q["per_fold_validation"],
                           "remaining_named_testing_subset":total-selected,"metric_control":v},
            "negative_anatomic_ratio_control":ratio_control(),
            "benchmark_units_verified_from_primary_sources":spec["cited_aggregate_benchmarks"],
            "cluster_fragmentation_counterexample":clusters(),
            "sex_positive_control":{"Pearson_chi2":rd(sex.statistic),"p":rd(sex.pvalue)}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    x=p.add_mutually_exclusive_group()
    x.add_argument("--online",action="store_true",help="check public text and table objects; the article figure is reviewed from its landing page")
    x.add_argument("--source-dir",type=Path,help="same check with locally saved publisher objects named in sources.json")
    args=p.parse_args()
    spec=json.loads(SOURCE.read_text())
    if args.online or args.source_dir:
        source_checks(spec,args.source_dir)
    print(json.dumps(analyze(spec),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
