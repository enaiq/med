#!/usr/bin/env python3
"""Aggregate-only checks of GPB 10.1016/j.gpb.2015.04.001."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal as D
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import correlation
import re
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import fitz

HERE=Path(__file__).resolve().parent
XML="PMC4563215.1.xml"
PDF="PMC4563215.1.pdf"
CLIN="GSE5479_clinical_information.txt"
M1="GSE5479_Final_processed_data_1.txt"
M2="GSE5479_Final_processed_data_2.txt"
RAEN="BIMJ-65-0-s001.zip"
PROP="LateTapak.PMC8476266.1.xml"


def tidy(x): return re.sub(r"\s+"," ",x).strip()


def source(name, local):
    meta=json.loads((HERE/"sources.json").read_text(encoding="utf-8"))["inputs"][name]
    b=(local/meta.get("local_name",name)).read_bytes() if local else urlopen(meta["url"],timeout=35).read()
    if hashlib.sha256(b).hexdigest()!=meta["sha256"]:
        raise ValueError(f"Unexpected publisher snapshot: {name}")
    return b


def rows(root,id):
    table=root.find(f".//table-wrap[@id='{id}']")
    return [[tidy("".join(n.itertext())) for n in tr] for tr in table.findall(".//tbody/tr")]


def precision(s):
    d=D(s)
    h=D(5).scaleb(d.as_tuple().exponent-1)
    return d-h,d+h


def cover(z1,z2):
    return max(z1[0],z2[0])<=min(z1[1],z2[1])


def selection_range(m, p, tp, fp):
    return tuple((m*tpv+(p-m)*fpv)/100 for tpv,fpv in zip(precision(tp),precision(fp)))


def out_r(z,n=7):
    return [round(float(i),n) for i in z]


def sim_audit(root):
    text=tidy("".join(root.find("body").itertext()))
    assert "One hundred datasets were generated" in text and "p = 5000" in text
    tab3=rows(root,"t0015")
    labels=["Elastic net","Lasso","Boosting"]
    output=[]
    for i,row in enumerate(tab3):
        if len(row)==7: row=row[1:]
        typ,s,TP,FN,FP,TN=row
        n,err=[z.strip() for z in s.split("±")]
        assert typ==str(1+i%2)
        band12=selection_range(12,5000,TP,FP)
        band16=selection_range(16,5000,TP,FP)
        n_range=precision(n)
        common=[m for m in range(1,5000) if cover(selection_range(m,5000,TP,FP),n_range)]
        pe=[p for p in range(12,6001) if cover(selection_range(12,p,TP,FP),n_range)]
        def sum_bounds(a,b):return tuple(x+y for x,y in zip(precision(a),precision(b)))
        po,ne=sum_bounds(TP,FN),sum_bounds(FP,TN)
        output.append({"method":labels[i//2],"event":int(typ),"printed_mean":n,
                 "printed_SE":err,"printed_TP_FN_FP_TN_percent":[TP,FN,FP,TN],
                 "selections_with_m12_p5000":out_r(band12),"selections_with_m16_p5000":out_r(band16),
                 "m_compatible_at_p5000":common,
                 "p_range_compatible_at_m12":None if not pe else [pe[0],pe[-1]],
                 "TP_plus_FN_percent_range":out_r(po),"FP_plus_TN_percent_range":out_r(ne),
                 "TP_FN_complement_possible":po[0]<=100<=po[1],"FP_TN_complement_possible":ne[0]<=100<=ne[1]})
    std=[]
    for nrep,sdev,s_err in [(100,"51.85","0.52"),(100,"76.29","0.76")]:
        lo,hi=precision(sdev); slo,shi=precision(s_err)
        compatible_int=[n for n in range(1,20001) if cover((D(n).sqrt()*slo,D(n).sqrt()*shi),(lo,hi))]
        std.append({"runs":nrep,"prose_plus_minus":sdev,"table_labeled_SE":s_err,
                    "SE_if_prose_is_SD":float(D(sdev)/D(nrep).sqrt()),
                    "implicit_n_bounds_if_same_data_and_sd_se":[compatible_int[0],compatible_int[-1]]})
    # A compatible artificial row, and the same row with deliberately reported k+1.
    ctrl=selection_range(12,5000,"33.33","1.00")
    assert cover(ctrl,precision("54.00")) and not cover(ctrl,precision("55.00"))
    matches={str(e):[r["p_range_compatible_at_m12"] for r in output if r["event"]==e] for e in (1,2)}
    return {"published_random_experiment":{"n":400,"p":5000,"runs_exact_in_methods":100,
                                            "informative_both_types":8,"extra_type1":4,"extra_type2":4},
            "rows":output,"alternative_effective_p_by_event_at_m12":matches,
            "elastic_net_interpretation_if_prose_sd":std,"artificial_54_selected_range":out_r(ctrl),
            "boosting_min_selection_any_true_count_if_p5000":28.75}


def plotting(pdf):
    with fitz.open(stream=pdf,filetype="pdf") as doc:
        pg=doc[2]
        ds=pg.get_drawings()
        y_ticks=[ds[i]["rect"].y0 for i in range(44,50)]
        assert all(abs(y_ticks[i+1]-y_ticks[i]-34.766)<.02 for i in range(5))
        y1,y0=y_ticks[0],y_ticks[-1]
        span=y0-y1
        out=[]
        for name,i,legend,stated in (("Elastic net",43,54,"0.808"),("Lasso",52,55,"0.695"),("Boosting",53,56,"0.729")):
            q=ds[i]
            assert q["dashes"]==ds[legend]["dashes"]
            items=q["items"]
            assert len(items)>=67 and all(t[0]=="l" for t in items)
            pts=[items[0][1]]+[q[2] for q in items]
            assert all(pts[i+1].x>=p.x for i,p in enumerate(pts[:-1]))
            auc=[(y0-p.y)/span for p in pts]
            area=sum((pts[i+1].x-p.x)*(auc[i]+auc[i+1])/2 for i,p in enumerate(pts[:-1]))
            mini,maxi=min(auc),max(auc)
            halfstroke=q["width"]/2/span
            result={"method":name,"vector_path_index_zero_based":i,"legend_path_index_zero_based":legend,
                    "dash_pattern":q["dashes"],"vertices":len(pts),"time_weeks":[0,70],
                    "auc_min_max":[round(mini,8),round(maxi,8)],"uniform_time_integral_average":round(area/(pts[-1].x-pts[0].x),8),
                    "worst_case_min_lower_including_half_stroke":round(mini-halfstroke,8),"published_mean_median_AUC":stated,
                    "outside_display_hull_even_with_rounding_and_half_stroke":not cover(precision(stated),(D(str(mini-halfstroke)),D(str(maxi+halfstroke)))),
                    "minimum_weight_outside_window_if_outside_AUC_zero":round(max(0,1-float(precision(stated)[1])/(mini-halfstroke)),7)}
            out.append(result)
        return {"page":3,"axis_y_1_to_0_points":y_ticks,"rows":out}


def toy_formula(root):
    s=next("".join(z.itertext()) for z in root.findall(".//disp-formula") if z.findtext("label")=="(5)")
    # Inside the risk-set exponential, original MathML uses i in the offset and l
    # in the covariate; the plus penalty is visible in both PDF and XML.
    ss=re.sub(r"\s+","",s)
    assert "k-1" in ss.replace("−","-") and "xlj" in ss and "λ" in ss
    vals=[]
    for a in (-2.,0.,2.):
        vals.append({"other_risk_subject_offset":a,"gradient_at_gamma_0_printed":0.5,
                  "gradient_at_gamma_0_with_risk_subject_offsets":1.-1./(1.+math.exp(a))})
    def sp(x):return max(x,0.)+math.log1p(math.exp(-abs(x)))
    return {"offset_toy":vals,"lambda":1.0,
            "printed_loglik_plus_penalty_values":[[i,i-sp(i)+i*i/2] for i in [-100,-10,0,10,100]],
            "valid_penalized_values_control":[[i,i-sp(i)-i*i/2] for i in [-100,-10,0,10,100]]}


def raw_geo(c,m1,m2):
    raw=list(csv.DictReader(io.StringIO(c.decode("latin1")),delimiter="\t"))
    rowsizes=[len(z) for z in csv.reader(io.StringIO(c.decode("latin1")),delimiter="\t")]
    def expr_packet(b):
        a=list(csv.reader(io.StringIO(b.decode("latin1")),delimiter="\t"))
        return a[0][1:], [z[0] for z in a[1:] if z and z[0]], a[1:]
    s1,p1,d1=expr_packet(m1);s2,p2,d2=expr_packet(m2)
    cs=[(i,j,z) for i,si in enumerate((s1,s2)) for j,z in enumerate(si,1)]
    dup=[j for j,v in Counter(z[2] for z in cs).items() if v>1]
    assert len(dup)==1
    kp=[(i,j) for i,j,z in cs if z==dup[0]]
    assert len(kp)==2
    dc=[[r[j] for r in [d1,d2][i]] for i,j in kp]
    assert p1==p2 and all(len(z)==1381 for z in dc)
    a,b=map(lambda w:[float(x.strip()) for x in w],dc)
    stage=Counter(z["Disease stage"] for z in raw if z["replicate#"]=="1")
    bcount=Counter()
    for z,n in stage.items():
        x=z.lower()
        if "pt1" in x or x=="pta":
            bcount["pure_or_substaged_Ta_T1"]+=n
        elif re.search(r"pt[234]",x): bcount["stage_T2_to_T4_including_mixed"]+=n
        elif x.startswith("pta"): bcount["Ta_with_CIS"]+=n
        else: bcount["isolated_Tis"]+=n
    h=rowsizes[0]
    return {"raw_clinical_fields":list(raw[0]),"rows_by_replicate":dict(sorted(Counter(z["replicate#"] for z in raw).items())),
            "clinical_tabular_widths":sorted(set(rowsizes)),"clinical_total":len(raw),
            "aggregate_stage_counts_by_first_technical_repeat":dict(sorted(bcount.items())),
            "public_processed_matrix_columns_excluding_probe_keys":[len(s1),len(s2)],
            "unique_processed_column_names":len(set(s1+s2)),
            "same_name_processed_columns":{"same_source_part":kp[0][0]==kp[1][0],
                   "compared_probes":len(a),"finite_pairs":sum(math.isfinite(x) and math.isfinite(y) for x,y in zip(a,b)),
                   "literal_value_matches":sum(x==y for x,y in zip(*dc)),
                   "numeric_value_matches":sum(x==y for x,y in zip(a,b)),
                   "pearson_r":round(correlation(a,b),10)},
            "processed_probe_rows":[len(p1),len(p2)],"same_probe_id_order":p1==p2}


def raen_audit(zip_bytes,article_bytes):
    ar=ET.fromstring(article_bytes)
    artext=tidy(" ".join("".join(p.itertext()) for p in ar.findall(".//body//p")))
    assert re.search(r"385 patients.*73.*deaths or progressions.*83.*deaths from other causes.*229",artext)
    assert "n = 320, 63 primary events" in artext and "n = 65, 15 primary events" in artext
    # Files released by the journal itself as computational reproducibility data.
    # Never export case labels, times, per-person status or expression values.
    import rdata
    import pandas as pd
    import warnings
    with ZipFile(io.BytesIO(zip_bytes)) as z:
        prefix="code_and_data/"
        script=z.read(prefix+"simulation/case_study.R").decode()
        raw=z.read(prefix+"case_study/data/tumor.Rdata")
        split_file=z.read(prefix+"case_study/data/trdat.Rdata")
        ln=script.splitlines()
        assert "rmsp<-which(tumor$SEX==''|is.na(tumor$AGE)|is.na(tumor$tumor) )" in ln[41]
        assert "clin$cens<-clin$Death.cause" in ln[46] and "clin$cens[clin$cens>1]<-2"==ln[47].strip()
        assert "clin$time<-clin$Progression.free.survival" in ln[49]
        assert "load('../case_study/data/trdat.Rdata')" in ln[257]
        assert "gendata[trdat" in ln[483] and "data=gclin[tdat,]" in ln[517]
        assert "timeROC(T=mydat$time[tdat],delta=mydat$cens[tdat]" in ln[556]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message='Missing constructor for R class "data.table".*')
            a=rdata.read_rda(io.BytesIO(raw))["tumor"]
            split=rdata.read_rda(io.BytesIO(split_file))
        sex=a["SEX"].astype("string").str.replace(r"\s+","",regex=True)
        cfg=a["Reevaluated.tumor.configuration...no.reevaluation"].astype("string")
        use=~(sex.eq("").fillna(False)|a["AGE"].isna()|cfg.isna()|cfg.eq("?").fillna(False))
        use_stored=~(sex.eq("").fillna(False)|a["AGE"].isna()|a["tumor"].isna())
        assert use.equals(use_stored)
        d=pd.to_numeric(a.iloc[:,21])
        p=pd.to_numeric(a.iloc[:,16])
        assert "Death.cause." in a.columns[21] and "Progression..0." in a.columns[16]
        d,p=d[use],p[use]
        died_cancer=d.eq(1)
        progressed=p.eq(2)
        first_if_prior_reported_progression=(progressed|died_cancer)
        validp=pd.to_numeric(a.iloc[:,30],errors="coerce").eq(1)
        assert use.sum()==385 and len(a)==404
        code_counts=[int(died_cancer.sum()),int(d.gt(1).sum()),int(d.eq(0).sum())]
        assert code_counts==[73,83,229]
        tr=[int(i) for i in split["trdat"]]; va=[int(i) for i in split["tdat"]]
        inter=set(tr)&set(va)
        assert not inter and set(tr)|set(va)==set(range(1,386))
        def count_target(dat): return int(d.iloc[[i-1 for i in dat]].eq(1).sum())
        return {"article":"10.1002/bimj.202100164","file":"code_and_data/case_study/data/tumor.Rdata",
                "raw_file_sha256":hashlib.sha256(raw).hexdigest(),"selection_code_lines":[14,28,30,42,44,47,48,50],
                "initial_rows":len(a),"selected_after_published_filter":int(use.sum()),
                "death_label_code_as_published":{"cause1":code_counts[0],"cause2":code_counts[1],"censored":code_counts[2]},
                "recorded_T2_progressions_among_selected":int(progressed.sum()),
                "T2_progressions_with_death_code_0_thus_censored_by_script":int((progressed&d.eq(0)).sum()),
                "T2_progressions_with_other_or_unknown_death_codes":int((progressed&d.gt(1)).sum()),
                "composite_case_count_if_reported_T2_or_cancer_death":int(first_if_prior_reported_progression.sum()),
                "original_progression_validation_flag_n":int(validp.sum()),
                "publication_train_validation_n":[320,65],"publication_train_validation_primary_events":[63,15],
                "official_archive_split_file_sha256":hashlib.sha256(split_file).hexdigest(),
                "official_archive_train_validation_n":[len(tr),len(va)],
                "official_archive_train_validation_primary_events":[count_target(tr),count_target(va)],
                "official_archive_split_intersect":len(inter),
                "archive_split_use_in_code_lines":[258,267,312,484,518,557,560,564,567]}


def real_counts(root,other):
    def evidence(node):
        return re.sub(r"\s+"," "," ".join("".join(p.itertext()) for p in node.findall(".//body//p")))
    s=evidence(root)
    t=evidence(ET.fromstring(other))
    assert re.search(r"occurred in 74 patients.*33 patients.*194 patients",s)
    assert re.search(r"were observed in 74 and 33 patients.*censoring for 194 patients",t)
    return {"GPB_2015_301_reported":[74,33,194],
            "Binder_2009_section4_transcribed_from_publisher":[84,33,194],
            "Binder_reported_sum":311,
            "Binder_if_assuming_mutually_exclusive_events_and_fixed_n301_censored_remainder":301-84-33,
            "Tapak_et_al_2021_reported":[74,33,194]}


def main():
    pa=argparse.ArgumentParser()
    pa.add_argument("--source-dir",type=Path)
    pa.add_argument("--out",type=Path)
    p=pa.parse_args(); local=p.source_dir
    ns=(XML,PDF,CLIN,M1,M2,PROP,RAEN,"PMC10087963.1.xml")
    with ThreadPoolExecutor(max_workers=4) as pool:
        b=dict(zip(ns,pool.map(lambda f:source(f,local),ns)))
    root=ET.fromstring(b[XML])
    out={"simulation_table3":sim_audit(root),"figure1_auc":plotting(b[PDF]),
         "written_formula5":toy_formula(root),
         "published_GEO_archive":raw_geo(b[CLIN],b[M1],b[M2]),
         "clinical_endpoint_article_comparison":real_counts(root,b[PROP]),
         "independent_open_RAEN_clinical_endpoint":raen_audit(b[RAEN],b["PMC10087963.1.xml"])}
    txt=json.dumps(out,ensure_ascii=False,indent=2)+"\n"
    if p.out: p.out.write_text(txt,encoding="utf-8")
    else: print(txt,end="")

if __name__=="__main__": main()
