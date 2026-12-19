#!/usr/bin/env python3
"""Reconstruct the three-arm screening table, within-patient comparisons and two denominator shifts."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from pathlib import Path
from xml.etree import ElementTree as ET
from datetime import date
D=Path(__file__).resolve().parent
I=json.loads((D/"source-values.json").read_text())
A=argparse.ArgumentParser()
A.add_argument("--raw-dir",type=Path)
args=A.parse_args()

def fd(x): return round(x,10)
def round_int(x): return math.floor(x+.5)
def summ(xs): return [sum(x) for x in zip(*xs)]
def mcn(a,b):
    n=a+b
    c=max(0,abs(a-b)-1)**2/n
    return {"discordant":[a,b],
      "continuity_corrected_chi_sq":fd(c),
      "continuity_corrected_p":fd(math.erfc(math.sqrt(c/2))),
      "exact_two_sided_p":fd(min(1,2*sum(math.comb(n,k) for k in range(min(a,b)+1))/2**n))}
def fisher_yield(a,na,b,nb):
    m=a+b
    grid=[(k,math.comb(na,k)*math.comb(nb,m-k)) for k in range(max(0,m-nb),min(na,m)+1)]
    seen=dict(grid)[a]
    return fd(sum(w for _,w in grid if w<=seen)/math.comb(na+nb,m))
def pearson_yield(ev,n):
    pe=sum(ev)/sum(n)
    chi=sum((a-ni*pe)**2/(ni*pe*(1-pe)) for a,ni in zip(ev,n))
    df=len(n)-1
    assert df in (1,2)
    return {"chi_square":fd(chi),"df":df,"p":fd(math.erfc(math.sqrt(chi/2)) if df==1 else math.exp(-chi/2))}
def joint_sum(table):
    return [[sum(g[i][j] for g in table) for j in (0,1)] for i in (0,1)]
def pct(x,n): return fd(100*x/n)
def norm(text): return " ".join(unicodedata.normalize("NFKC",text).replace("\u2010","-").replace("\u2011","-").split())
def tx(root): return norm("".join(root.itertext()))
def raw_test(loc):
    src=json.loads((D/"sources.json").read_text())
    for f,v in src["raw_artifacts"].items():
        b=(loc/f).read_bytes()
        assert len(b)==v["bytes"]
        assert hashlib.sha256(b).hexdigest()==v["sha256"],f
    def pdf(p,start,end):
        return norm(subprocess.check_output(["pdftotext","-layout","-f",str(start),"-l",str(end),str(loc/p),"-"],text=True))
    b=pdf("shen2015.pdf",1,7)
    for p in ["1.19/1000","178.9/105","5/6985","11/7296","6913/6916","6910/6916","287 730","153 886"]:
        assert p in b,p
    assert re.search(r"13,339 Eligible and randomized",b)
    assert re.search(r"4135 Screened\s+2795 Screened",b)
    c=pdf("sun2022.pdf",1,4)
    assert "乳腺癌的检出率、准确性和成本效益比都显著优于" in c
    d=ET.parse(loc/"ding2022.xml").getroot()
    t=next(q for q in d.findall(".//table-wrap") if "Performance of US and MAM screening in programs in China" in tx(q))
    rows=[["".join(e.itertext()).strip() for e in row] for row in t.findall(".//tbody/tr")]
    for n,m in (("11,236","54"),("31,918","99"),("4,135","14"),("5,296","3,002")):
        assert any([n,m]==p[1:3] for p in rows),(n,m,rows)
    r=json.loads((loc/"shen-reg.json").read_text())["protocolSection"]
    assert r["designModule"]["enrollmentInfo"]["count"]==47709
    assert r["statusModule"]["studyFirstPostDateStruct"]["date"]=="2013-06-19"
    a=ET.parse(loc/"pubmed-controls.xml").getroot()
    b={q.findtext(".//PMID"):norm(" ".join(tx(p) for p in q.findall(".//AbstractText"))) for q in a.findall("PubmedArticle")}
    for p in ("53/58","41 of 59","89","7473"):
        assert p in b["26712110"],(p,b["26712110"])
    assert all(v in b["24519388"] for v in ("palpable breast","3,002 benign","2,294 cancer"))
    assert "31,918" in b["28887010"]
    assert "randomly assigned" in b["26547101"]

B=I["shen"]; P=I["berg_acrin6666"]; T=I["ding_table2"]
R=B["rounds"]
n=summ([r["visits"] for r in R]); ca=summ([r["cancer"] for r in R])
assert sum(B["randomized"])==13339
assert sum(n)==21211 and sum(ca)==30
rate=[fd(1000*b/a) for a,b in zip(n,ca)]
assert list(map(lambda x:round(x,2),rate))==B["printed_arm_yield_per_1000"]
combined_second=R[1]["cancer"][-1]/R[1]["visits"][-1]
combined_first=R[0]["cancer"][-1]/R[0]["visits"][-1]
assert round(1e5*combined_second,1)==B["discussion_combined_second_per_100000"]
assert round(1e3*combined_second,2)!=B["printed_combined_per_1000"][1]
assert round(1e3*combined_first,2)==B["printed_combined_per_1000"][0]
single=pearson_yield(ca[:2],n[:2])
three=pearson_yield(ca,n)
assert round(single["p"],2)==B["printed_single_arms_yield_p"]
assert round(three["p"],2)==B["printed_all_arms_yield_p"]

M=joint_sum(B["malignant_joint_table_by_round"]); N=joint_sum(B["benign_joint_table_by_round"])
d=sum(map(sum,M)); q=sum(map(sum,N))
assert (d,q)==(14,6916)
sens_n=[sum(M[0]), M[0][0]+M[1][0]]
spec_n=[sum(N[1]), N[0][1]+N[1][1]]
ppv=[pct(a,a+b) for a,b in zip(sens_n,[q-z for z in spec_n])]
sens=mcn(M[1][0],M[0][1]); spec=mcn(N[1][0],N[0][1])
assert round(sens["continuity_corrected_p"],2)==.04 and abs(spec["continuity_corrected_p"]-.51)<0.0051
ct=B["cost_parameters_RMB"]
comp=[[a*(ct["consult_per_visit"]+img)+p*ct["biopsy_each"]
        for a,img,p in zip(r["visits"],ct["image_arm"],r["positives"])]
        for r in R]
assert comp==B["cost_round_totals_RMB"]
cc=[c/a for c,a in zip(summ(comp),ca)]
assert list(map(round_int,cc))==B["cost_summary_RMB_per_case"]
for ii,units in enumerate(["cost_summary_USD_per_case","cost_summary_PPP_dollar_per_case"]):
    assert [round_int(z/B["RMB_per_USD_PPP"][ii]) for z in cc]==B[units]

p2=[pct(a,b) for a,b in zip(P["detected_invasive_us_mam"],P["detected_all_us_mam"])]
assert [round(x,1) for x in p2]==P["detected_invasive_fraction_published"]

def integer_matches(n,d,spec,ppv):
    all_f=[]
    def ok(a,b,p):
        g=round(10*p)
        return (2*g-1)*b <= 2000*a < (2*g+1)*b
    for tp in range(n+1):
        if not ok(tp,n,d): continue
        for tn in range(spec[0]+1):
            if not ok(tn,spec[0],spec[1]): continue
            fp=spec[0]-tn
            if ok(tp,tp+fp,ppv): all_f.append([tp,tn,fp,n-tp])
    return all_f

li_three=T["li_ding_reported_triplets_se_sp_ppv"]
li={}
for case,control in ((2294,3002),(3002,2294)):
    li[str(case)]={}
    for k,(d,sp,pr) in li_three.items():
        sets=integer_matches(case,d,(control,sp),pr)
        d,sp,pr=[x/100 for x in (d,sp,pr)]
        def prev(se,sp,ppv):
            v=ppv*(1-sp)
            return v/(v+se*(1-ppv))
        e=.0005
        li[str(case)][k]={"solutions_count":len(sets),"tp_tn_fp_fn":sets,
                         "implied_prevalence_pct_range":[fd(100*prev(d+e,sp+e,pr-e)),fd(100*prev(d-e,sp-e,pr+e))]}
assert all(x["solutions_count"] for x in li["2294"].values())
assert not any(x["solutions_count"] for x in li["3002"].values())

if args.raw_dir: raw_test(args.raw_dir)
print(json.dumps({
 "shen":{"going_from_eligible_to_randomized_pct":pct(sum(B["randomized"]),B["eligibility_evaluated"]),
  "registry_lead_or_lag_days":(date.fromisoformat(B["registry_first_posted"])-date.fromisoformat(B["study_database_lock"])).days,
  "visits_by_arm":n,"detected_ca_by_arm":ca,"screening_yield_per_1000_exam":rate,
  "printed_joint_rounds_per_1000":B["printed_combined_per_1000"],
  "recomputed_joint_rounds_per_1000":[fd(1000*combined_first),fd(1000*combined_second)],
  "joint_second_decline_relative_from_first_pct":fd(100*(1-combined_second/combined_first)),
  "same_decline_from_rounded_printed_pct":fd(100*(1-B["printed_combined_per_1000"][1]/B["printed_combined_per_1000"][0])),
  "all_three_yield_pearson":three,"single_arm_yield_pearson":single,
  "single_arm_yield_fisher":fisher_yield(ca[0],n[0],ca[1],n[1]),
  "mam_vs_joint_yield_pearson":pearson_yield([ca[0],ca[2]],[n[0],n[2]]),
  "us_vs_joint_yield_pearson":pearson_yield([ca[1],ca[2]],[n[1],n[2]]),
  "joint_discordance_malignant":M,"joint_discordance_benign":N,
  "joint_arm_sensitivity_mam_us_pct":[pct(x,d) for x in sens_n],
  "joint_arm_specificity_mam_us_pct":[pct(x,q) for x in spec_n],
  "joint_arm_sensitivity_McNemar":sens,"joint_arm_specificity_McNemar":spec,
  "joint_arm_positive_predictive_mam_us_pct":ppv,
  "classification_accuracy_at_frozen_binary_threshold_pct":[pct(x+y,d+q) for x,y in zip(sens_n,spec_n)],
  "rank_auc_mam_us":B["auc_mamm_us"],"total_RMB_by_round_by_arm":comp,
  "charges_per_detected_case_RMB":list(map(fd,cc)),"RMB_cost_per_detected_case_mam_over_us":fd(cc[0]/cc[1])},
 "berg":{"detected_ca_invasive_composition_us_mam_pct":p2,
  "among_all_89_invasive_detected_by_each_us_mam_pct":[pct(a,P["invasive_total"]) for a in P["detected_invasive_us_mam"]],
  "detected_invasive_per_1000_paired_visits":[fd(1000*x/P["paired_visits"]) for x in P["detected_invasive_us_mam"]],
  "all_detected_per_1000_paired_visits":[fd(1000*x/P["paired_visits"]) for x in P["detected_all_us_mam"]]},
 "ding":{"four_row_counts_and_sensitivity":T["rows"],
  "CBM_labelled_Li_cancer_fraction_pct":pct(3002,5296),
  "Li_original_cancer_fraction_pct":pct(2294,5296),
  "Li_integer_screen_metrics_check":li,
  "shen_initial_unique_and_two_round_exam_counts":[4135,6930],
  "conditional_shen_combined_any_test_ppv_pct":pct(14,14+9),
  "Ji_cases_sensitivity_reconstruction_pct":[pct(a,54) for a in (31,43,50)],
  "Dong_cases_sensitivity_reconstruction_pct":[pct(a,99) for a in (61,84,94)]}
},ensure_ascii=False,indent=2,allow_nan=False))
