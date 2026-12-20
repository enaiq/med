#!/usr/bin/env python3
"""Fold and audit already published aggregate counts without network access."""
import json
import sys
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path


def rounded(x, digits):
    scale = 10 ** digits
    q = (2 * x.numerator * scale + x.denominator) // (2 * x.denominator)
    return f"{q / scale:.{digits}f}"


def as_digits(v):
    return "0"+v if v.startswith(".") else v


def same_round(x, printed, digits, multiplier=1):
    return rounded(x * multiplier, digits) == as_digits(printed)


def trunc(x, digits):
    scale = 10 ** digits
    return f"{(x.numerator*scale // x.denominator) / scale:.{digits}f}"


def report_fractions(d):
    return {k: float(v) if isinstance(v, F) else v for k, v in d.items()}


def binary(tp, fn, fp, tn):
    n = tp + fn + fp + tn
    se, sp = F(tp, tp+fn), F(tn, tn+fp)
    po = F(tp+tn,n)
    pe = F((tp+fp)*(tp+fn)+(fn+tn)*(fp+tn),n*n)
    return dict(n=n,cells=[tp,fn,fp,tn],se=se,sp=sp,ba=(se+sp)/2,raw_agreement=po,
                ppv=F(tp,tp+fp),npv=F(tn,tn+fn),kappa=(po-pe)/(1-pe))


def matrix(m):
    n = sum(map(sum,m))
    row, col = tuple(map(sum,m)), tuple(map(sum,zip(*m)))
    diag = tuple(m[i][i] for i in range(len(m)))
    dm = [binary(d,c-d,r-d,n-c-r+d) for d,c,r in zip(diag,col,row)]
    po, pe = F(sum(diag),n), F(sum(c*r for c,r in zip(col,row)),n*n)
    return dm, dict(n=n,diagonal=sum(diag),raw_agreement=po,kappa=(po-pe)/(1-pe),
                    macro_recall=sum(x["se"] for x in dm)/len(dm),
                    macro_mean_binary_ba=sum(x["ba"] for x in dm)/len(dm))


def pearson(a,b,c,d):
    n=a+b+c+d
    stat = F(n*(a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
    return float(stat), erfc(sqrt(float(stat)/2))


def fisher(a,b,c,d):
    row=a+b
    col=a+c
    n=row+c+d
    lo,hi=max(0,row-(n-col)),min(row,col)
    ws = [comb(col,x)*comb(n-col,row-x) for x in range(lo,hi+1)]
    return float(F(sum(w for w in ws if w <= ws[a-lo]),comb(n,row)))


raw=json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
Q=raw["qims"]
T=Q["table4"]
m5,m4=T["matrix5"],T["matrix4"]
mapping=T["collapse5_to4"]
collapse=[[0]*4 for i in range(4)]
for i,xs in enumerate(m5):
    for j,x in enumerate(xs):
        collapse[mapping[i]][mapping[j]]+=x
matches=sum(x==y for xs,ys in zip(collapse,m4) for x,y in zip(xs,ys))
assert collapse==m4 and matches==16
stats5,all5=matrix(m5)
stats4,all4=matrix(m4)
formal5=[same_round(x["ba"],p,2) for x,p in zip(stats5,T["printed_five_label_ba"])]
formal4=[same_round(x["se"],p,2) for x,p in zip(stats4,T["printed_four_label_ba"])]
contrast4=[same_round(x["ba"],p,2) for x,p in zip(stats4,T["printed_four_label_ba"])]
fixed=[T["order4"][i] for i,j in ((0,0),(2,3),(3,4)) if stats4[i]["cells"]==stats5[j]["cells"]]
assert all(formal5+formal4) and not any(contrast4) and len(fixed)==3
markers={}
for name, d in Q["table3"].items():
    m=binary(*d["cells"])
    markers[name] = {**report_fractions(m), "abstract_number_matches_BA":same_round(m["ba"],d["abstract_cr_percent"],0,100),
                     "abstract_number_matches_raw_agreement":same_round(m["raw_agreement"],d["abstract_cr_percent"],0,100),
                     "table_number_matches_BA":same_round(m["ba"],d["ba"],2),
                     "table_CR_matches_raw_agreement":same_round(m["raw_agreement"],d["cr"],2)}
assert all(x["abstract_number_matches_BA"] for x in markers.values())
assert [k for k,x in markers.items() if x["abstract_number_matches_raw_agreement"]]==["HER2"]
M=Q["table2"]
binaries={}
for label in ("broad","grade"):
    d=M[label]
    fn=d["fn"]
    tp=d["se_pos"]-fn
    fp=d["cnb_pos"]-tp
    tn=d["se_neg"]-fp
    assert fn+tn==d["cnb_neg"]
    binaries[label]=binary(tp,fn,fp,tn)
C=Q["cohort"]
assert C["operative_malignant"]-C["exclusions_other"]==C["abstract_ihc"]
assert C["abstract_ihc"]-C["cn_benign_resection_malignant"]==C["subtyping"]
assert all5["n"]==all4["n"]==C["subtyping"]
assert C["operative_benign"]+C["operative_malignant"]==C["total"]==binaries["broad"]["n"]
X=raw["qingdao"]
x,y,n=X["confirmed_dcis"],X["with_invasive"],X["eligible_lesions"]
assert x+y==n
# Positive printed fraction confines its denominator below double the numerator/printed-proportion.
p=F(X["printed_with_invasive_percent"])/100
upper=int(F(y,1)/(p-F(1,2000)))
ns=[k for k in range(y,upper+1) if same_round(F(y,k),X["printed_with_invasive_percent"],1,100)]
assert ns==[87]
ts=raw["controls"]["tan"]
tl,th=ts["cnb_dcis_upgrade"],ts["cnb_high_risk_upgrade"]
tan_pair=[tl["k"],tl["n"]-tl["k"],th["k"],th["n"]-th["k"]]
li=raw["controls"]["li"]
l0,l1=li["unupgraded"],li["upgraded"]
li_pair=[l0["mass"],l0["nonmass"],l1["mass"],l1["nonmass"]]
b=raw["controls"]["brennan"]
z=raw["controls"]["zhou_vab"]
output={
 "Tian": {
   "subtypes": {
      "collapsed_cells_match_count":matches, "one_vs_rest_unchanged":fixed,
      "five_printed_BA_matches_mean_of_sensitivity_specificity":formal5,
      "four_printed_BA_matches_sensitivity":formal4,
      "four_printed_BA_matches_mean_of_sensitivity_specificity":contrast4,
      "four_rank_by_printed_BA":sorted(T["order4"],key=lambda name:float(T["printed_four_label_ba"][T["order4"].index(name)]),reverse=True),
      "four_rank_by_common_binary_BA":sorted(T["order4"],key=lambda name:stats4[T["order4"].index(name)]["ba"],reverse=True),
      "five_by_class":dict(zip(T["order5"],map(report_fractions,stats5))),
      "four_by_class":dict(zip(T["order4"],map(report_fractions,stats4))),
      "five_overall":report_fractions(all5),"four_overall":report_fractions(all4),
   },
   "marker_table":markers,
   "pathology": {k:report_fractions(v) for k,v in binaries.items()},
   "cis_to_invasive_fraction":float(1-binaries["grade"]["npv"]),
   "counts_round_to_40_percent_if_same_cnb_cis_denominator":[k for k in range(M["grade"]["cnb_neg"]+1)
       if same_round(F(k,M["grade"]["cnb_neg"]),M["discussion_dcis_upgrade_percent"],0,100)],
   "published_ihc_stages":[C["abstract_ihc"],C["subtyping"]]
 },
 "Qingdao":dict(cases=n,confirmed_dcis_percent=float(F(100*x,n)),invasive_percent=float(F(100*y,n)),
                invasive_minus_published_percentage_points=float(F(100*y,n)-F(X["printed_with_invasive_percent"])),
                possible_nearest_tenth_denominators_for_printed_invasive=ns,
                confirmed_dcis_truncate_percent=trunc(F(100*x,n),1),
                invasive_truncate_percent=trunc(F(100*y,n),1)),
 "controls":{
    "Tan":dict(binary=report_fractions(binary(*ts["table3"])),upgrades=[float(F(tl["k"],tl["n"])),float(F(th["k"],th["n"]))],
               comparison_pearson_chi_square=pearson(*tan_pair)[0],comparison_pearson_p=pearson(*tan_pair)[1]),
    "Li":dict(upgrade=float(F(sum(l1.values()),sum(li_pair))),mass_pearson_p=pearson(*li_pair)[1],
              mass_fisher_p=fisher(*li_pair),nonmass_upgrade=float(F(l1["nonmass"],l1["nonmass"]+l0["nonmass"])),
              mass_upgrade=float(F(l1["mass"],l1["mass"]+l0["mass"]))),
    "Zhou_VAB":dict(upgrade=float(F(z["early_invasion_after_surgery"],z["vab_dcis_n"])),
                    atypia_followed_fraction=float(F(z["selected_for_surgery_all_high_risk_n"],z["all_high_risk_n"]))),
    "Brennan":dict(crude=float(F(b["invasive_at_excision"],b["excision_checked"])),published_random_effect_percent=b["random_effect_percent"])
 }
}
print(json.dumps(output,indent=2,ensure_ascii=False,sort_keys=True))
