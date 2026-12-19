#!/usr/bin/env python3
"""R75: aggregate HPR audit using named, hash-locked public source versions."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
from itertools import product
from json import dumps
from math import ceil, erfc, exp, fsum, lgamma, log, sqrt
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import fitz # PyMuPDF
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact, t

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC12418268.1/"
RAW=[
  [
    "PMC12418268.1.xml",
    124812,
    "ca2077bb7dc3a6bd09c384f62b72a5b4fefe30dac0e35d1d85deb67d7a76cd0f"
  ],
  [
    "cbm-22-08-964-g003a.jpg",
    259680,
    "6cceecb735bc85f7501ee21c0dcab6b62ac40e05371e44e2e617daec17974b2d"
  ],
  [
    "cbm-22-08-964-g003b.jpg",
    268197,
    "9e5e9680aa091ae33940bc2f03bc0494e770e106dfcc62c8a572b78503264d0e"
  ],
  [
    "cbm-22-08-964-s001.pdf",
    1732261,
    "fc506ece913892ad9acbf37a9bb968b410a1ba15b5d5dbb502208625f79adac1"
  ],
  [
    "cbm-22-08-964-g004.jpg",
    212748,
    "4866df4f2071ab6616d0c75ea5111a6229a6c5b6e2788700260dabac148348b8"
  ]
]

# Manual transcriptions of source figure panels, retained at printed precision.
# All case-example output from the supplement is reduced to counts before printing.
OPERATING=[
 ("development",2113,134,["95.82","71.21","39.39","98.98"]),
 ("development",2113,420,["13.11","99.99","97.50","85.56"]),
 ("validation",1012,134,["94.65","70.41","40.71","98.13"]),
 ("validation",1012,420,["5.41","100.0","100.0","84.44"]),
]
LEAVES=(184,85,16,54,60,57,59,75,88,100,113,136)
TIER={k:g for g,L in {"High":(1,2,3,6),"Moderate":(4,7,8,9),"Low":(5,10,11,12)}.items() for k in L}
OS_DEV=(299,111,42,21,15,7,3)
OS_VAL=(125,53,17,4,1,1,1)
OS_SURG=(388,150,52,22,15,7,3)
OS_PALL=(149,66,19,7,5,4,1)

def source(entry, folder):
 name,size,digest=entry
 if folder:
  b=(folder/name).read_bytes()
 else:
  for k in range(3):
   try:
    with urlopen(Request(BASE+name,headers={"User-Agent":"Med-repro/1.0"}),timeout=35) as f:b=f.read()
    break
   except OSError:
    if k==2:raise
 assert len(b)==size and sha256(b).hexdigest()==digest,name
 return b

def nt(e):
 return " ".join("".join(e.itertext()).split())

def norm(s):
 return " ".join(s.replace("\x08","").replace("\u200a"," ").split())

def possible_percent(s):
 p=Q(s)/100
 h=Q(1,200*10**len(s.partition(".")[2]))
 return (max(Q(0),p-h),min(Q(1),p+h))

def integer_range(n,r):
 a,b=r
 return range(ceil(a*n),int(b*n)+1)

def hit(x,n,R):
 return bool(n and R[0]<=Q(x,n)<=R[1])

def operating(n,printed):
 r=[possible_percent(s) for s in printed]
 a,b,c,d=r
 counts=[0]*5; solutions=[]; se_sp=[]
 for P in range(1,n):
  N=n-P
  counts[0]+=len(integer_range(N,b))
  for tp,tn in product(integer_range(P,a),integer_range(N,b)):
   fn=P-tp;fp=N-tn
   counts[1]+=1
   h=hit(tp,tp+fp,c); k=hit(tn,tn+fn,d)
   counts[2]+=h;counts[3]+=k
   se_sp.append((P,tp,fn,fp,tn))
   if h and k:
    counts[4]+=1
    solutions.append((tp,fn,fp,tn))
 # Algebraic P prevalence consequences, broad closed ranges after rounding.
 def pi1(se,sp,ppv):
  X=ppv*(1-sp);Y=se*(1-ppv)
  return X/(X+Y) if X+Y else None
 def pi2(se,sp,npv):
  X=sp*(1-npv);Y=(1-se)*npv
  return X/(X+Y) if X+Y else None
 lohi=lambda v:[float(m(v)) for m in (min,max)] if v else []
 # With 100%-like PPV and Sp, a bounding corner gives 0/0. Rather than
 # falsely bounding this degenerate case, report only NPV's restriction.
 if b[1]==c[1]==1:
  Ppv=None
 else:
  Ppv=lohi([pi1(*z) for z in product(a,b,c)])
 Npv=lohi([pi2(*z) for z in product(a,b,d)])
 return {
   "possible_spec_only_P_TN_pairs":counts[0],"matching_Se_and_Sp":counts[1],
   "matching_Se_Sp_PPV":counts[2],"matching_Se_Sp_NPV":counts[3],"matching_all_four":counts[4],
   "all_solutions_TP_FN_FP_TN":solutions,"candidate_total_HPR_if_only_Se_Sp_match":sorted({z[0] for z in se_sp}),
   "implied_prevalence_from_PPV":Ppv,"implied_prevalence_from_NPV":Npv,
   "integer_HPR_candidates_as_implied_by_NPV_continuous_identity":list(range(ceil(n*Npv[0]),int(n*Npv[1])+1))
 }

def reconciling_tree():
 by={g:sum(n for i,n in enumerate(LEAVES,1) if TIER[i]==g) for g in ("High","Moderate","Low")}
 h=299+125-by["High"]
 hpr=506
 se_hi_max=max(possible_percent(OPERATING[i][3][0])[1] for i in (1,3))
 ppv_hi_min=min(possible_percent(OPERATING[i][3][2])[0] for i in (1,3))
 upper=int(se_hi_max*hpr)
 lower=ceil(ppv_hi_min*h)
 s=( [0,6668], [0,3835], [0,4544,9089], [0,4261,8523], [0,6241], [0,10000] )
 pts=[sum(x) for x in product(*s)]
 result={
   "leaves_total":sum(LEAVES),"counts_of_12_leaves":LEAVES,"sum_by_published_tier":by,
   "pooled_high_or_very_high":299+125,"implied_very_high_if_same_tree_scope":h,
   "max_true_HPR_by_largest_sensitivity_and_all_506_HPR":upper,
   "min_true_HPR_by_lowest_PPV_and_very_high_n":lower,
   "144_nomogram_term_combinations":len(pts),
   "count_above_420":sum(x>42000 for x in pts),
   "score_bounds_either_side_each_cut":{str(k):[max(x for x in pts if x<k*100)/100,
                                           min(x for x in pts if x>k*100)/100] for k in (134,420)}
 }
 assert sum(LEAVES)==1027 and by["High"]==342 and h==82
 assert upper==66 and lower==80 and 42000 not in pts and 13400 not in pts
 return result

def examples(page):
 s=norm(page)
 rr=re.findall(r"\bPatient\s+(\d{1,2})\s+(.+?)(?=\bPatient\s+\d{1,2}\s+|\Z)",s)
 x=[]
 for k,f in rr:
  m=re.search(r"(High|Moderate|Low) risk \(node (\d+)\)\s+(No HPR|HPR)\b",f)
  assert m is not None
  g,leaf,y=m.groups(); age=int(re.match(r"\d+",f)[0]);leaf=int(leaf)
  assert TIER[leaf]==g
  x.append((int(k),g,leaf,y,age))
 assert len(x)==10
 h=[i for i in x if i[3]=="HPR"]
 yes=[i for i in h if i[1]=="High"]
 assert len(h)==5 and len(yes)==4
 assert sorted(i[0] for i in yes)==[3,5,7,9]
 assert sum(i[2]==7 and i[4]>45 for i in x)==1
 return {"n":len(x),"HPR_n":len(h),"actual_HPR_assigned_high":len(yes),
         "actual_HPR_assigned_moderate":sum(i[1]=="Moderate" for i in h),
         "printed_3_5_7_9_match_four_example_numbers":True,
         "from_tree_leaves_3_5_7_9_number_in_high_set":sum(TIER[x]=="High" for x in (3,5,7,9)),
         "positive_control_all_S3_tier_labels_match_leaf_legend":True,
         "node7_example_older_than_45_count":1,
         "figure3B_printed_age_branches_node6_node7":["≤45 years","<45 years"]}

def exact_fixed_2xk(a,b):
 # Probability-ordered conditional test with fixed margins (Freeman–Halton).
 c=[x+y for x,y in zip(a,b)]; s=sum(b); N=sum(c)
 def logcomb(n,k):
  return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
 tables=[[logcomb(n,k) for k in range(n+1)] for n in c]
 denom=logcomb(N,s)
 obs=sum(v[j] for v,j in zip(tables,b))
 terms=[]
 for i in range(max(0,s-c[1]-c[2]),min(c[0],s)+1):
  for j in range(max(0,s-i-c[2]),min(c[1],s-i)+1):
   k=s-i-j
   v=tables[0][i]+tables[1][j]+tables[2][k]
   if v<=obs+1e-9:
    terms.append(exp(v-denom))
 return fsum(terms)

def base(para1,para2):
 f=lambda s:float(s.replace(",",""))
 s1=norm(para1);s2=norm(para2)
 age=re.search(r"Age \(mean ± SD, years\)\s+([\d.]+) ± ([\d.]+)\s+([\d.]+) ± ([\d.]+)\s+([\d.]+)",s1)
 A,Sa,B,Sb,p=map(float,age.groups())
 n,m=2113,1012
 V=Sa*Sa/n;W=Sb*Sb/m
 df=(V+W)**2/(V*V/(n-1)+W*W/(m-1))
 p0=2*t.sf((B-A)/sqrt(V+W),df)
 grams={}
 def features(s,regex,k,name):
  ma=re.search(regex,s)
  z=list(map(f,ma.groups()));p=z[0]; a=list(map(int,z[1::2]));b=list(map(int,z[2::2]))
  assert k==len(a)==len(b) and sum(a)==n and sum(b)==m
  grams[name]={"printed_P":p,"counts_development_validation":[a,b],
      "Pearson_P":float(chi2_contingency([a,b],correction=False).pvalue),
      "two_sided_conditional_exact_P":float(fisher_exact([a,b]).pvalue if k==2 else exact_fixed_2xk(a,b))}
 features(s2,r"Tumor size▲ ([\d.]+) < 5 cm ([\d,]+) ([\d,]+) 5–10 cm ([\d,]+) ([\d,]+) ≥ 10 cm ([\d,]+) ([\d,]+)",3,"tumor size")
 features(s2,r"Node number ([\d.]+) Single ([\d,]+) ([\d,]+) 2–3 nodes ([\d,]+) ([\d,]+) > 3 nodes ([\d,]+) ([\d,]+)",3,"node number")
 features(s2,r"Edmondson grade▲ ([\d.]+)\*? Well differentiated ([\d,]+) ([\d,]+) Moderately differentiated ([\d,]+) ([\d,]+) Poorly differentiated ([\d,]+) ([\d,]+)",3,"grade")
 features(s1,r"Sex ([\d.]+) Male ([\d,]+) ([\d,]+) Female ([\d,]+) ([\d,]+)",2,"sex")
 features(s1,r"HCV \(anti-HCV\) ([\d.]+) Negative ([\d,]+) ([\d,]+) Positive ([\d,]+) ([\d,]+)",2,"HCV")
 features(s1,r"AFP level ([\d.]+) < 400 ng/mL ([\d,]+) ([\d,]+) ≥ 400 ng/mL ([\d,]+) ([\d,]+)",2,"AFP")
 features(s1,r"HBV-DNA ([\d.]+) < 500 IU/ML ([\d,]+) ([\d,]+) ≥ 500 IU/ML ([\d,]+) ([\d,]+)",2,"HBV-DNA")
 assert all(round(grams[k]["Pearson_P"],3)==grams[k]["printed_P"] for k in ("sex","AFP","HCV","HBV-DNA"))
 return {"mean_age_printed_main":45,"Table_S2_means_sds_and_P":[A,Sa,B,Sb,p],
         "overall_age_mean_by_weighting":(n*A+m*B)/(n+m),"Welch_P_if_same_means_sds_and_unrounded_n":float(p0),
         "categorical_2xk":grams}

def odds(t1):
 D={}
 keys=[("size_mid",("5–10 vs.","1.948")),("size_large",(">10 cm vs.","3.995")),
       ("comorbid",("Comorbid illnesses","0.566")),("age",("Age","4.956"))]
 for R in t1.findall(".//tbody/tr"):
  row=[nt(a) for a in R]
  for k,(f,z) in keys:
   if any(f in x for x in row):
    cand=[(x,row[i+1]) for i,x in enumerate(row[:-1]) if x.startswith(z+" (")]
    assert len(cand)==1,(k,row)
    x,p=cand[0]
    q,l,h=map(float,re.findall(r"\d+\.\d+",x))
    se=(log(h)-log(l))/(2*1.959963984540054)
    P=lambda b:erfc(abs(log(b))/(sqrt(2)*se))
    D[k]={"OR":q,"CI":[l,h],"printed_P":p,"geometric_center":sqrt(l*h),
          "two_sided_Wald_P_using_printed_OR_and_CI_width":P(q),
          "two_sided_Wald_P_using_geometric_center_and_CI_width":P(sqrt(l*h))}
 a,b=[D[k] for k in ("size_mid","size_large")]
 assert round(a["geometric_center"],3)==b["OR"]
 assert round(a["two_sided_Wald_P_using_geometric_center_and_CI_width"],3)==0.001
 return D

def survival(s1,s2,s4):
 a=norm(s1);b=norm(s2)
 assert "OS was determined as the time from hepatectomy to the date of the last follow-up visit or death." in a
 assert "less than 2 years of follow-up and no definite recurrence" in a
 assert "Patients who died from serious complications" in b
 assert "PA-TACE/HAIC was performed 4 weeks after hepatectomy" in b
 f=norm(s4)
 assert "Surgical group Palliative treatment group P-value (HCCs: n = 424) (HCCs: n = 149)" in f
 h=re.search(r"HCV \(anti-HCV\) Negative (\d+) (\d+) ([.0-9]+) Positive (\d+) (\d+)",f)
 a,b,p,c,d=h.groups()
 assert [int(a),int(b),int(c),int(d)]==[413,149,11,3]
 pool=[a+b for a,b in zip(OS_DEV,OS_VAL)]
 dif=[a-b for a,b in zip(pool,OS_SURG)]
 assert all(x>=y for x,y in zip(dif,dif[1:])) and dif[0]==36
 return {"supplement_S4_surgical_palliative_n":[424,149],"Figure_3E_baseline_at_risk":[388,149],
         "same_clock_subset_compatible_aggregate_necessary_check":{
           "months":[0,12,24,36,48,60,72],"Figure_3CD_pool_hi_OS":pool,
           "Figure_3E_surgical_OS":OS_SURG,"Figure_3E_palliative_OS":OS_PALL,"subtracted_pool_minus_E_surgical":dif},
         "S4_palliative_anti_HCV_negative_positive":[int(b),int(d)],"S4_palliative_anti_HCV_sum":int(b)+int(d)}

def auc_calib(a,b):
 aa=norm(a);bb=norm(b)
 out=[]
 for s,x,y in ((aa,.936,.929),(bb,.942,.934)):
  m=re.search(r"c-statistic:\s*([.0-9]+)",s)
  z=re.search(r"AUC:\s*([.0-9]+)%",s)
  assert abs(float(m[1])-x)<1e-10 and abs(float(z[1])/100-y)<1e-10
  out.append({"calibration_plot_c_statistic":x,"ROC_panel_AUC":y,
              "both_reported_calibration_slope_1_intercept_0": ("Slope: 1.000" in s and "Intercept: –0.000" in s)})
 return out

def postop():
 # Manual figure labels: development Figure 4E + F, validation Supplement S3.
 # Starting risk-set numbers equal the full low-to-moderate cohort by split.
 rows={"development":(1814,195,1619,"36.4","2.9",299,220,"87.3","89.0"),
       "validation":(887,84,803,"46.4","4.2",125,95,"75.1","89.8")}
 res={}
 for k,(N,H,L,rh,rl,exclude,positive_excluded,pSe,pSp) in rows.items():
  assert H+L==N
  a,b=[list(integer_range(n,possible_percent(r))) for n,r in ((H,rh),(L,rl))]
  assert len(a)==len(b)==1
  tp,fn=a[0],b[0]
  fp,tn=H-tp,L-fn
  P=tp+fn;Neg=fp+tn
  Pf=P+positive_excluded;Nf=N+exclude
  res[k]={"lower_risk_subcohort_n":N,"all_dev_or_val_n":Nf,"exclusion_high_preop_risk_n":exclude,
          "excluded_HPR_n_reported_in_main_text":positive_excluded,"all_HPR_n_at_harmonized_scope":Pf,
          "postop_gt205_6_n_high_low":[H,L],"HPR_bar_percent_high_low":[rh,rl],
          "reconstructed_same_threshold_TP_FN_FP_TN":[tp,fn,fp,tn],
          "reconstructed_Se_Sp":[tp/P,tn/Neg],
          "main_text_Se_Sp_percent":[pSe,pSp],
          "all_cohort_TP_needed_to_round_as_printed":list(integer_range(Pf,possible_percent(pSe))),
          "all_cohort_TP_max_keep_figure_subset_and_give_all_HPR_excluded_to_TP":tp+positive_excluded,
          "all_cohort_Se_upper_keep_figure_subset":(tp+positive_excluded)/Pf}
 assert res["development"]["all_cohort_TP_needed_to_round_as_printed"]==[295]
 assert res["development"]["all_cohort_TP_max_keep_figure_subset_and_give_all_HPR_excluded_to_TP"]==291
 assert res["validation"]["all_cohort_TP_needed_to_round_as_printed"]==[]
 assert sum(o["all_HPR_n_at_harmonized_scope"] for o in res.values())==506
 return res

def clean(x):
 if isinstance(x,float):return float(f"{x:.12g}")
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(t) for t in x]
 return x

def main():
 ap=ArgumentParser(description=__doc__);ap.add_argument("--source-dir",type=Path);args=ap.parse_args()
 with ThreadPoolExecutor(max_workers=4) as ex:
  xml,j1,j2,pdf,j4=ex.map(lambda a:source(a,args.source_dir),RAW)
 media=[Image.open(BytesIO(x)).size for x in [j1,j2,j4]]
 assert media==[(755,909),(749,1011),(728,792)]
 x=ET.fromstring(xml)
 assert "10.20892/j.issn.2095-3941.2024.0514" in [a.text for a in x.findall(".//article-id")]
 body=nt(x.find("body"))
 assert all(t in body for t in ("mean age of 45 years","506/3,125","1,027 patients with scores of 134–420","87.3% and 89.0%","75.1% and 89.8%","2,701 patients had very low to moderate",
                                 "nodes 3, 5, 7, and 9","424 patients (299 and 125","specificity (99.99% and 100%"))
 d=fitz.open(stream=pdf,filetype="pdf")
 assert len(d)==22
 pp=lambda i:d[i-1].get_text()
 o=[]
 for k,n,v,p in OPERATING:
  z=operating(n,p)
  assert z["matching_all_four"]==0
  o.append({"cohort":k,"cohort_n":n,"threshold":v,"printed_Se_Sp_PPV_NPV_percent":p,"integer_enumeration":z})
 out={"Figure_4_and_S3_postoperative_fixed_threshold_reconciliation":postop(),
      "Figure_3A_operating_point_consistency":o,
      "Figure_3AB_joint_group_rule_reconciliation":reconciling_tree(),
      "Figure_3B_S3_case_examples_aggregate":examples(pp(10)),
      "Table_S2_baseline":base(pp(7),pp(8)),
      "Table_1_regression":odds(x.find(".//table-wrap[@id='tb001']")),
      "Figure_3E_and_S4_patient_scope":survival(pp(1),pp(2),pp(11)),
      "Figures_S1_and_S2_validation_binary_score_metrics":auc_calib(pp(16),pp(17))}
 print(dumps(clean(out),ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
 main()
