#!/usr/bin/env python3
"""Offline arithmetic over aggregate, published colposcopy/pathology results."""
from fractions import Fraction as F
import json
from math import floor
from pathlib import Path
import sys


def rounded(v, digits):
    scale = 10**digits
    iv = (2*v.numerator*scale+v.denominator)//(2*v.denominator)
    return f"{iv/scale:.{digits}f}"


def match(v, printed, digits, multiplier=100):
    return rounded(v*multiplier,digits) == printed


def closed_rate_bounds(printed, digits):
    value=F(printed)/100
    margin=F(1,2*(10**digits)*100)
    return max(0,value-margin),min(1,value+margin)


def matching_numerators(denom, printed, digits):
    lo,hi=closed_rate_bounds(printed,digits)
    start=max(0,-floor(-lo*denom))
    stop=min(denom,floor(hi*denom))
    return range(start,stop+1)


def scalar(k,n):
    return F(k,n) if n else None


def binary(a,b,c,d):
    """TP, FN, FP, TN. Reference is in the publishing table's columns."""
    se,sp=scalar(a,a+b),scalar(d,c+d)
    return dict(cells=[a,b,c,d],n=a+b+c+d, se=se,sp=sp,ppv=scalar(a,a+c),
                npv=scalar(d,d+b),fpr=scalar(c,c+d),fnr=scalar(b,a+b),
                fdr=scalar(c,a+c),correct=a+d,any_disagreement=b+c,
                reference_positive=a+b,reference_negative=c+d,
                youden=None if se is None or sp is None else se+sp-1)


def fold(m, prediction, reference):
    counts=[0]*4
    for i,xs in enumerate(m):
        for j,x in enumerate(xs):
            k=0 if i>=prediction and j>=reference else 1 if j>=reference else 2 if i>=prediction else 3
            counts[k]+=x
    return binary(*counts)


def reverse(m):
    a,b,c,d=m["cells"]
    return binary(d,c,b,a)


def matchup(metric, printed):
    return [match(metric[k],p,1) for k,p in zip(("se","sp","ppv","npv"),printed)]


def render(d):
    if isinstance(d,F):
        return float(d)
    if isinstance(d,dict):
        return {k:render(v) for k,v in d.items()}
    if isinstance(d,(tuple,list)):
        return [render(v) for v in d]
    return d


def from_ppv(s,t,q):
    return q*(1-t)/((1-q)*s+q*(1-t))


def from_npv(s,t,r):
    return t*(1-r)/(r*(1-s)+t*(1-r))


def prev_intervals(values):
    (a,b),(c,d),(e,f),(g,h)=map(lambda x:closed_rate_bounds(x,1),values)
    # Monotonicity: PPV inversion increases with q, decreases with Se and Sp.
    # NPV inversion increases with Se and Sp, decreases with NPV.
    qp=(from_ppv(b,d,e),from_ppv(a,c,f))
    rp=(from_npv(a,c,h),from_npv(b,d,g))
    return dict(from_ppv=qp,from_npv=rp,separated=qp[1]<rp[0] or rp[1]<qp[0])


def enumerated_at_n(n, printed, digits):
    rows=[]
    for pos in range(1,n):
        neg=n-pos
        for a in matching_numerators(pos,printed[0],digits):
            for d in matching_numerators(neg,printed[1],digits):
                row=binary(a,pos-a,neg-d,d)
                ks=("se","sp","ppv","npv")
                if all(row[t] is not None and match(row[t],p,digits) for t,p in zip(ks,printed)):
                    rows.append(row["cells"])
    return rows


def fan_kappa(m):
    rows=list(map(sum,m))
    cols=list(map(sum,zip(*m)))
    n=sum(rows)
    thresholds={}
    for k in (1,2,3):
        obs=sum(x for i,xs in enumerate(m) for j,x in enumerate(xs) if abs(i-j)>=k)
        exp=sum(rows[i]*cols[j] for i in range(4) for j in range(4) if abs(i-j)>=k)
        thresholds[k]=dict(observed_disagreement_count=obs, expected_disagreement_numerator=exp,
                           observed_agreement=1-F(obs,n), expected_agreement=1-F(exp,n*n),
                           kappa=1-F(obs*n,exp))
    po=thresholds[2]["observed_agreement"]
    pe=thresholds[1]["expected_agreement"]
    max_k=max(x["kappa"] for x in thresholds.values())
    return dict(n=n,thresholds=thresholds,mixed_observed_within_one_expected_exact=(po-pe)/(1-pe),
                max_for_common_monotone_distance_weights=max_k)


d = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
l=d["luo"]
m=l["table3_colposcopy_rows_histology_columns"]
folds={f"index_{i}_ref_{j}":fold(m,i,j) for i in (2,3) for j in (2,3)}
l5=l["table5_rates_percent"]["colposcopy"]
l4=l["table4_rates_percent"]["colposcopy"]
threshold_match={k:matchup(x,l5) for k,x in folds.items()}
assert [k for k,x in threshold_match.items() if all(x)]==["index_3_ref_2"]
assert folds["index_3_ref_2"]["cells"]==[125,53,0,24]
assert folds["index_3_ref_3"]["cells"]==[125,26,0,51]
assert folds["index_2_ref_2"]["cells"]==[138,40,7,17]
assert matchup(folds["index_2_ref_2"],l4)==[True,True,False,True]
scores=dict(exact=sum(m[i][i] for i in range(5)),
            under=sum(m[i][j] for i in range(5) for j in range(5) if i<j),
            over=sum(m[i][j] for i in range(5) for j in range(5) if i>j))
assert scores==l["known_grade_agreement"]
l4_bayes={k:prev_intervals(v) for k,v in l["table4_rates_percent"].items()}
assert all(r["separated"] for r in l4_bayes.values())
altfp=[]
a,b,_,_=folds["index_2_ref_2"]["cells"]
n=folds["index_2_ref_2"]["reference_negative"]
for c in range(n+1):
    metric=binary(a,b,c,n-c)
    if match(metric["ppv"],l4[2],1) and match(metric["fpr"],l["table4_colposcopy_results_fpr_percent"],1):
        altfp.append(metric)
assert [i["cells"] for i in altfp]==[[138,40,4,20]]
nluo=folds["index_2_ref_2"]["n"]
l5_all={k:enumerated_at_n(nluo,r,1) for k,r in l["table5_rates_percent"].items()}
assert l5_all["colposcopy"]==[[125,53,0,24]]
assert all(not enumerated_at_n(nluo,r,1) for r in l["table4_rates_percent"].values())

f=d["fan"]
fm=f["table1_colposcopy_rows_biopsy_columns"]
fk=fan_kappa(fm)
assert sum(fm[i][i] for i in range(4))==f["printed_agree_strict"]
assert fk["n"]-fk["thresholds"][2]["observed_disagreement_count"]==f["printed_agree_within_one"]
assert match(fk["thresholds"][1]["kappa"],f["printed_kappa_strict_as_weighted"],3,1)
assert match(fk["mixed_observed_within_one_expected_exact"],f["printed_kappa_within_one"],3,1)
assert fk["max_for_common_monotone_distance_weights"]<F(f["printed_kappa_within_one"])-F(1,2000)
fk["diagnostic_controls"]={}
for t,name in enumerate(("LSIL","HSIL"),1):
    q=fold(fm,t,t)
    assert all(matchup(q,f["table2_rate_percent_by_threshold"][name]))
    fk["diagnostic_controls"][name]=q
tz=f["transformations"]
fk["transformation_zones"]=dict(total=sum(tz.values()),type1_or_2=tz["TZ1"]+tz["TZ2"],
      type3=tz["TZ3"],type3_share_full=F(tz["TZ3"],sum(tz.values())),
      type3_divided_by_cited_denominator=F(tz["TZ3"],f["wei_cited_fan_total"]))
assert fk["transformation_zones"]["type1_or_2"]==f["wei_cited_fan_total"]
assert match(fk["transformation_zones"]["type3_share_full"],f["wei_cited_fan_tz3_percent"],1)

b=d["bai"]
bai_solutions=[]
for pos in range(1,b["total"]):
    neg=b["total"]-pos
    for a in matching_numerators(pos,b["rates_percent"]["se"],2):
        tn=b["reported_agreements"]-a
        if not 0<=tn<=neg:
            continue
        q=binary(a,pos-a,neg-tn,tn)
        if all(q[k] is not None and match(q[k],b["rates_percent"][k],2) for k in ("se","sp","ppv")):
            bai_solutions.append(q)
assert [q["cells"] for q in bai_solutions]==[[108,147,196,679]]
assert match(bai_solutions[0]["fdr"],b["rates_percent"]["npv"],2)
assert bai_solutions[0]["any_disagreement"]==b["reported_nonagreements"]
bz=bai_solutions[0]
bz["fraction_agreement"]=F(bz["correct"],bz["n"])

z=d["zhang"]
validations={}
for t,name in enumerate(("LSIL","HSIL"),1):
    disease_high=fold(z["table1_colposcopy_rows_histology_columns"],t,t)
    low_class_positive=reverse(disease_high)
    matches_high=matchup(disease_high,z["table2_rates_percent_by_threshold"][name])
    matches_low=matchup(low_class_positive,z["table2_rates_percent_by_threshold"][name])
    assert not any(matches_high) and all(matches_low)
    assert match(disease_high["youden"],z["table2_youden_by_threshold"][name],3,1)
    validations[name]=dict(disease_high=disease_high,low_class_positive=low_class_positive,
              printed_rates_match_high=matches_high,printed_rates_match_low=matches_low)
ina=F(z["adequacy_inadequate_count"],z["total"])
assert match(ina,z["adequacy_results_percent"],1)
res=dict(Luo=dict(total=nluo,table3_controls=scores,threshold_folds=folds,table5_colposcopy_matches=threshold_match,
                  table4_bayes=l4_bayes,table4_alt_false_positive_counts=altfp,
                  max_ppv_if_any_false_positive=F(nluo-1,nluo),table5_candidate_matrices_at_n202=l5_all),
         Fan=fk,Bai=bz,Zhang=dict(binary=validations,inadequate_proportion=ina,
                                  transformation_zone_share_3=F(z["transformation_zones"][2],z["total"])))
print(json.dumps(render(res),sort_keys=True,indent=2,ensure_ascii=False))
