#!/usr/bin/env python3
"""Replay of aggregate figures for Nie et al. and the public CMDE review.
Requirements: Python 3.10+, scipy. Optional source checks also use pdftotext.
Default is offline. The output contains aggregate observations only.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, ROUND_HALF_UP
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

from scipy.stats import binomtest, chi2, chi2_contingency, fisher_exact

# Samples and decisions visible in published figures: (n, number positive).
S1 = {"training_initial":362, "training_excluded":[6,5,12,10,3,2],
      "training_controls":[60,33,17,19], "training_GA":195,
      "validation_initial":1661,"validation_excluded":[55,24,94,84,5,18],
      "validation_controls":[272,123,39,93],"validation_GD":[26,13],
      "validation_GA":650,"other_malignancies":[24,29,20,62,8,22]}
FIG1D = {"RNF180":[300,460],"SEPT9":[260,506],"RS9":[404,447]}
S2D = [(1,8,152,84),(1,9,162,67),(1,10,164,60),
       (2,8,121,118),(2,9,128,114),(2,10,135,105),
       (3,8,94,123),(3,9,102,123),(3,10,110,117)]
S3 = {
    "A_GD_I_II_III_IV_NA": [(39,13),(175,89),(131,81),(254,171),(42,34),(48,29)],
    "B_GA_age": [(29,13),(256,143),(351,239),(14,9)],
    "C_GA_sex_male_female": [(472,279),(178,125)],
    "D_GA_Lauren": [(197,112),(222,146),(160,102),(71,44)],
    "E_controls": [(272,38),(123,18),(39,7),(93,17)],
    "F_other_cancers_breast_lung_liver_esophagus_pancreas_colorectal": [(24,3),(29,5),(20,4),(62,13),(8,2),(22,14)],
}
S4_ROWS = [["Characteristics","","","","P value","","","","P value"],["Age (years)","","","","0.112","","","","0.001"],["< 65","230","179","","","265","144","",""],["≥ 65","120","121","","","125","116","",""],["Sex","","","","0.003","","","","0.298"],["Male","271","201","","","289","183","",""],["Female","79","99","","","101","77","",""],["Primary tumor location","","","","0.121","","","","0.317"],["GE junction","101","66","","","94","73","",""],["Gastric","246","230","","","293","183","",""],["NA","3","4","","","3","4","",""],["Differentiation","","","","0.335","","","","0.577"],["High/Moderate","89","63","","","86","66","",""],["Poor or Mucinous","244","218","","","281","181","",""],["NA","17","19","","","23","13","",""],["T stage","","","","0.234","","","","<0.001"],["T1","85","60","","","111","34","",""],["T2","40","29","","","45","24","",""],["T3","73","56","","","74","55","",""],["T4","110","120","","","128","102","",""],["NA","42","35","","","32","45","",""],["N stage","","","","0.702","","","","<0.001"],["N0","125","108","","","162","71","",""],["N1","53","40","","","61","32","",""],["N2","58","62","","","66","54","",""],["N3","67","53","","","64","56","",""],["NA","47","37","","","37","47","",""],["Lauren subtype","","","","0.143","","","","0.775"],["Intestinal","118","79","","","123","74","",""],["Diffuse","108","114","","","131","91","",""],["Mixed","87","73","","","92","68","",""],["NA","37","34","","","44","27","",""],["Pathological TNM stage  (AJCC 8th)","","","","0.483","","","","<0.001"],["Stage I","102","73","","","133","42","",""],["Stage II","66","65","","","81","50","",""],["Stage III","132","122","","","139","115","",""],["Stage IV","21","21","","","15","27","",""],["NA","29","19","","","22","26","",""]]
S2_SEX_NEOPLASIA_AND_CONTROL = [(501,188),(237,290)]
S5_GD_PLUS_I_RS9 = (102,214)
S7_GA = [510,323,105,106,116,219]
S7_GD_PLUS_I = [163,78,9,11,20,36]
S6_THE_THREE_ON_SHARED_CONTROLS = [127,94]
CMDE = {"review_total":1382,"other_cancers":166,
        "all_n_case_ctrl":[680,536],"all_tp_tn":[420,456],
        "prospective_n_case_ctrl":[124,309],"prospective_printed_percent":["62.10","85.44"],
        "retrospective_n_case_ctrl":[556,227],"retrospective_tp_tn":[343,192],
        "sex_case_male_female":[493,187],"sex_control_male_female":[242,294],
        "GA_age_40_or_older":651}

def rounded(p,places):
    return D(str(p)).quantize(D('1').scaleb(-places),rounding=ROUND_HALF_UP)

def print_percent(k,n,places=2):
    return str((D(100*k)/n).quantize(D('1').scaleb(-places),rounding=ROUND_HALF_UP))

def q(a):
    return round(float(a),12)

def metrics(n1,n0,tp,tn):
    fn,fp=n1-tp,n0-tn
    return dict(n_case=n1,n_control=n0,tp=tp,tn=tn,fn=fn,fp=fp,
                prevalence=q(n1/(n1+n0)),sensitivity=q(tp/n1),specificity=q(tn/n0),
                PPV=q(tp/(tp+fp)),NPV=q(tn/(tn+fn)),
                accuracy=q((tp+tn)/(n1+n0)))

def pearson(tab):
    h=chi2_contingency(tab,correction=False)
    return q(h.statistic),q(h.pvalue)

def two_by_two(rows):
    tab=[[k,n-k] for n,k in rows]
    s,p=pearson(tab)
    return dict(table_positive_negative=tab,pearson_chi2=s,pearson_p=p,
                yates_p=q(chi2_contingency(tab,correction=True).pvalue),
                fisher_p=q(fisher_exact(tab,alternative='two-sided').pvalue))

def trend(pairs):
    m=sum(n for n,k in pairs)
    p=sum(k for n,k in pairs)/m
    xr=sum(i*n for i,(n,k) in enumerate(pairs))/m
    t=sum((i-xr)*k for i,(n,k) in enumerate(pairs))
    sx=sum(n*(i-xr)**2 for i,(n,k) in enumerate(pairs))
    z=(m-1)/m*t*t/(p*(1-p)*sx)
    return dict(n=m,stat=q(z),p=q(chi2.sf(z,1)))

def s4_slim(rows):
    return [[(v.strip() if i==0 else (v.strip() if i in (4,8) else
              (re.match(r'^\d+',v.strip()).group() if re.match(r'^\d+',v.strip()) else ''))
              if i in (1,2,4,5,6,8) else '') for i,v in enumerate(r)] for r in rows]

def same_p(p,label):
    return p<float(label[1:]) if label.startswith('<') else rounded(p,3)==D(label)

def all_s4(rows):
    k=[i for i,t in enumerate(rows) if i and t[4] and t[8]]+[len(rows)]
    ans=[]
    for a,b in zip(k,k[1:]):
        for ix,m in [(1,"RNF180"),(5,"SEPT9")]:
            tab=[[t[0],[int(t[ix]),int(t[ix+1])]] for t in rows[a+1:b]]
            full=[u for _,u in tab]
            cc=[u for v,u in tab if v!='NA']
            f=pearson(full)[1];c=pearson(cc)[1];p=rows[a][ix+3]
            ans.append(dict(group=rows[a][0],marker=m,printed=p,n_full=sum(map(sum,full)),
                n_complete=sum(map(sum,cc)),pearson_all_labels=f,pearson_complete=c,
                matches_all_labels=same_p(f,p),matches_complete=same_p(c,p)))
    return ans

def rounded_numerators(n,p,places=2):
    return [k for k in range(n+1) if D(print_percent(k,n,places))==D(p)]

def replay():
    a=S1
    train_n=a["training_initial"]-sum(a["training_excluded"])
    external_n=a["validation_initial"]-sum(a["validation_excluded"])
    assert train_n==a["training_GA"]+sum(a["training_controls"])==324
    n_gd=sum(a["validation_GD"]); n_control=sum(a["validation_controls"])
    n_ga=a["validation_GA"]; other=sum(a["other_malignancies"])
    assert n_gd+n_control+n_ga+other==external_n==1381
    for key in list(S3)[1:4]:
        assert sum(n for n,k in S3[key])==n_ga
        assert sum(k for n,k in S3[key])==FIG1D["RS9"][0]
    assert sum(k for n,k in S3["E_controls"])==n_control-FIG1D["RS9"][1]

    c=CMDE
    all_c=metrics(*c["all_n_case_ctrl"],*c["all_tp_tn"])
    retro=metrics(*c["retrospective_n_case_ctrl"],*c["retrospective_tp_tn"])
    kp=[rounded_numerators(n,p) for n,p in zip(c["prospective_n_case_ctrl"],c["prospective_printed_percent"])]
    assert list(map(len,kp))==[1,1]
    pro=metrics(*c["prospective_n_case_ctrl"],*(k[0] for k in kp))
    for k in ('n_case','n_control','tp','tn','fp','fn'):
        assert all_c[k]==pro[k]+retro[k]
    assert sum(c["all_n_case_ctrl"])+c["other_cancers"]==c["review_total"]
    assert sum(c["all_n_case_ctrl"])==external_n-other==1216
    sex_registry=[sum(x) for x in zip(c["sex_case_male_female"],c["sex_control_male_female"])]
    sex_paper=[sum(x) for x in zip(*S2_SEX_NEOPLASIA_AND_CONTROL)]
    max_if_stable_sex=sum(min(i,j) for i,j in zip(sex_registry,sex_paper))
    fullp=metrics(n_ga,n_control,*FIG1D["RS9"])
    gd_p=S3["A_GD_I_II_III_IV_NA"][0][1]
    ga_p=fullp["tp"]; ctrl_p=fullp["fp"]
    assert gd_p+ga_p==417 and n_gd==39 and ctrl_p==80
    unknown_all_major=all_c["tp"]+all_c["fp"]-(gd_p+ga_p+ctrl_p)
    reclass_n=all_c["n_case"]-n_ga
    reclass=[]
    for k in range(n_gd+1):
        if 0<=k<=reclass_n and 0<=gd_p-k<=n_gd-reclass_n:
            reclass.append((k,ga_p+k,ctrl_p+gd_p-k))
    assert all_c["tp"]>max(t for k,t,f in reclass)

    s4=all_s4(S4_ROWS)
    sex=s3c=two_by_two(S3["C_GA_sex_male_female"])
    rnf_sex=two_by_two([(472,201),(178,99)])
    sept_sex=two_by_two([(472,183),(178,77)])
    controls=dict(trend_stage_with_GD_excluding_NA=trend(S3["A_GD_I_II_III_IV_NA"][:-1]),
        trend_only_GA_stages=trend(S3["A_GD_I_II_III_IV_NA"][1:-1]),
        trend_age=trend(S3["B_GA_age"]))
    assert rounded(controls["trend_stage_with_GD_excluding_NA"]["stat"],1)==D("29.7")
    assert rounded(controls["trend_age"]["stat"],1)==D("12.0")
    assert not same_p(sex["pearson_p"],"0.003") and same_p(rnf_sex["pearson_p"],"0.003")

    train_points=[]
    for k,v,tp,tn in S2D:
        m=metrics(195,129,tp,tn)
        train_points.append(dict(rule=[k,v],sensitivity=m["sensitivity"],specificity=m["specificity"],
                                 J=q(m["sensitivity"]+m["specificity"]-1),fp=m["fp"],tp=m["tp"]))
    train_best=max((r for r in train_points if r["specificity"]>.85),key=lambda r:r["J"])
    assert train_best["rule"]==[2,9]
    base=FIG1D["RS9"]; binary_auc=q((base[0]/n_ga+base[1]/n_control)/2)
    counts_mced=S3["F_other_cancers_breast_lung_liver_esophagus_pancreas_colorectal"]
    othn=sum(n for n,k in counts_mced); othpos=sum(k for n,k in counts_mced)
    assert (othn,othpos)==(165,41)
    na,ka,*xa=S7_GD_PLUS_I
    same_marker_table=[]
    for h in range(max(0,ka+xa[-1]-na),min(ka,xa[-1])+1):
        b,d=ka-h,xa[-1]-h
        same_marker_table.append((h,float(f"{binomtest(b,b+d,.5).pvalue:.12g}")))
    sample_calcs=[]
    for E in (.10,.05):
        sample_calcs.append({"E":E,"ceiling":[math.ceil(1.96**2*p*(1-p)/E**2) for p in (.62,.90)],
                    "real_value":[q(1.96**2*p*(1-p)/E**2) for p in (.62,.90)]})

    return dict(sources_anchors="sources.json",J_selection={"points":train_points,"max_with_spec_gt_85":train_best},
        validation_fig1d={g:metrics(n_ga,n_control,*row) for g,row in FIG1D.items()},
        figure_s1={"train_initial":a["training_initial"],"retained":train_n,
                   "validation_initial":a["validation_initial"],"validation_retained":external_n,
                   "validation_GA_GD_control_other":[n_ga,n_gd,n_control,other]},
        figures_s3={"rows_n_test_positive":S3,"rs9_gender_printed_P":"0.003",
            "rs9_gender":s3c,"rnf180_gender":rnf_sex,"sept9_gender":sept_sex,
            "trend_controls":controls},
        s4_pearson={"results":s4,"matches_all_labels":sum(x["matches_all_labels"] for x in s4),
                    "matches_complete":sum(x["matches_complete"] for x in s4)},
        provenance={"cmde_total_all":c["review_total"],"paper_total_all":external_n,
            "cmde_main_without_other_cancers":all_c,"cmde_prospective":pro,"cmde_retrospective":retro,
            "pro_by_inverting_rounded_percent_candidates":kp,
            "cmde_case_age_lt40":c["all_n_case_ctrl"][0]-c["GA_age_40_or_older"],
            "paper_GA_age_lt40":S3["B_GA_age"][0][0],
            "ppv_absolute_difference_paper_vs_cmde_prospective":q(fullp["PPV"]-pro["PPV"]),
            "cmde_sex_male_female":sex_registry,"paper_sex_male_female":sex_paper,
            "cmde_positive_negative":[all_c["tp"]+all_c["fp"],all_c["fn"]+all_c["tn"]],
            "paper_positive_negative":[gd_p+ga_p+ctrl_p,1216-gd_p-ga_p-ctrl_p],
            "max_shared_if_sex_fixed_and_unique":max_if_stable_sex,
            "minimum_positive_total_change_if_same_unique_records":unknown_all_major,
            "if_only_relabeling_gd_n_reassigned_to_ga":reclass_n,
            "if_only_relabeling_gd_rows_label_shifted_positive_then_TP_FP":reclass,
            "observed_registry_TP_FP":[all_c["tp"],all_c["fp"]]},
        comparison_protein={"full_early_RS9_count_n":S5_GD_PLUS_I_RS9,"matched_early_counts":S7_GD_PLUS_I,
             "matched_GA_counts":S7_GA,"early_ratio_RS9_vs_three_OR":q(ka/xa[-1]),
             "GA_ratio_RS9_vs_individual_CEA_CA199_CA724":[q(S7_GA[1]/k) for k in S7_GA[2:5]],
             "early_exact_McNemar_bounds_if_same_patients":[min(p for _,p in same_marker_table),max(p for _,p in same_marker_table)],
             "proven_control_subset_RS9_specificity_count_bounds_if_exact_subset":[max(0,S6_THE_THREE_ON_SHARED_CONTROLS[0]-ctrl_p),S6_THE_THREE_ON_SHARED_CONTROLS[0]],
             "protein_triplet_n_tn":S6_THE_THREE_ON_SHARED_CONTROLS},
        sample_size_from_printed_formula={"published_ceil":[363,139],"replays":sample_calcs},
        ROC_scope={"printed_continuous_AUC_RS9":.804,"binary_operating_point_AUC":binary_auc,
            "external_non_gastric_malignancies_total_positive":[othn,othpos],
            "specificity_reclassifying_other_cancers_as_GA_negatives":q((base[1]+othn-othpos)/(n_control+othn)),
            "specificity_reclassifying_other_cancers_and_gd_as_GA_negatives":q((base[1]+othn-othpos+n_gd-gd_p)/(n_control+othn+n_gd))})

def get_source(row, source_dir):
    if source_dir:
        xs=[(source_dir/row["file"]).read_bytes()]
    else:
        xs=[]
        for url in [row["url"]]+row.get("mirrors",[]):
            try:
                req=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0","Accept":"*/*"})
                with urllib.request.urlopen(req,timeout=21) as f: d=f.read()
                if len(d)==row["size"] and hashlib.sha256(d).hexdigest()==row["sha256"]:
                    xs=[d];break
            except OSError:
                continue
    assert xs and len(xs[0])==row["size"] and hashlib.sha256(xs[0]).hexdigest()==row["sha256"],row["file"]
    return row["key"],xs[0]

def pdf_text(data, first, last):
    b=subprocess.run(["pdftotext","-f",str(first),"-l",str(last),"-layout","-","-"],
        input=data,capture_output=True,check=True).stdout.decode()
    return re.sub(r'\s+','',b).replace('‐','-').replace('–','-')

def verify_sources(source_dir,sources):
    with ThreadPoolExecutor(max_workers=3) as ex:
        raw=dict(ex.map(lambda r:get_source(r,source_dir),sources["frozen_files"]))
    a=pdf_text(raw["paper"],1,3)
    for t in ("1,381","527","689","650","39","70.2%","59.1%","0.003","29.7","12.0","47.9%","22.1%"):
        assert t in a, t
    b=pdf_text(raw["cmde"],13,19)
    for t in ("有效病例1382例","680例","536例","166例","420/680","456/536",
              "433例","双盲法入组","124例","309例","62.10%","85.44%","783例",
              "单盲法入组的已知胃镜结果","556例","227例","343例","35例","213例","192例",
              "493例男性、187例女性","242例男性、294例女性","651例"):
        assert t in b,t
    for t in ("空军军医大学第一附属医院","北京肿瘤医院","天津市肿瘤医院","西安交通大学第二附属医院",
              "厦门大学附属中山医院","中国医学大学附属第一医院"):
        assert t in b,t
    s=next(q for q in sources["frozen_files"] if q["key"]=="supplement")
    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(raw["supplement"])) as docx:
        for m in s["members"].values():
            assert hashlib.sha256(docx.read(m["file"])).hexdigest()==m["sha256"]
        root=ET.fromstring(docx.read("word/document.xml"))
    tb=root.findall("w:body/w:tbl",ns)
    def txn(node):
        return "".join(x.text or "" for x in node.findall(".//w:t",ns)).strip()
    rows=[[[txn(c) for c in r.findall("w:tc",ns)] for r in t.findall("w:tr",ns)] for t in tb]
    assert len(rows)==8 and s4_slim(rows[3])[1:]==S4_ROWS[1:]
    assert [tuple(int(re.search(r'\d+',c).group()) for c in r[1:]) for r in rows[1] if r[0] in ('Male','Female')]==[(237,501),(290,188)]
    assert rows[4][12][1]=="47.7 (102/214)"
    assert rows[5][5][2]=="74.0 (94/127)"
    assert [rows[6][i][4] for i in [4,5,6,7,8]]==["47.9 (78/163)","5.5 (9/163)","6.7 (11/163)","12.3 (20/163)","22.1 (36/163)"]
    td=txn(root)
    assert all(k in td for k in ("large prospective validation study","April 2016 and January 2020","363 GA patients",
                              "139 control subjects","10% was chosen","no missing data","No imputation"))
    ct=["Xijing Hospital","Peking University Cancer","Second Affiliated Hospital","Zhongshan Hospital",
          "Tianjin Medical University Cancer","First Affiliated Hospital of China Medical University"]
    assert all(x in r[0] for x,r in zip(ct,rows[7][1:]))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--online",action="store_true")
    p.add_argument("--source-dir",type=Path)
    p.add_argument("--manifest",type=Path,default=Path(__file__).with_name("sources.json"))
    a=p.parse_args()
    if a.online or a.source_dir is not None:
        verify_sources(a.source_dir,json.loads(a.manifest.read_text(encoding="utf-8")))
    print(json.dumps(replay(),ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":main()
