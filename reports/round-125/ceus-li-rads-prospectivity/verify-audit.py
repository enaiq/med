#!/usr/bin/env python3
"""Offline audit of published aggregate CEUS LI-RADS tables. Python stdlib only."""
from math import comb, erfc, sqrt
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from datetime import date
import json

inp = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(x, n):
    return 100.0 * x/n

def rounded(x, d):
    return Decimal(str(x)).quantize(Decimal(10) ** -d, rounding=ROUND_HALF_UP)

def two_group(p1, p2):
    a, n = p1
    c, m = p2
    b, d = n-a, m-c
    num = a*d-b*c
    both = n+m
    uv = (a+c)*(b+d)
    x2 = both*num**2/(n*m*uv)
    y2 = both*max(0, abs(num)-both/2)**2/(n*m*uv)
    def weight(k):
        pos = a+c
        return comb(n, k)*comb(m, pos-k)
    w0 = weight(a)
    fisher = sum(weight(k) for k in range(max(0,a+c-m),min(n,a+c)+1) if weight(k) <= w0) / comb(both,a+c)
    return dict(fractions=[list(p1),list(p2)], pearson_chi2=x2, pearson_p=erfc(sqrt(x2/2)),
                yates_p=erfc(sqrt(y2/2)), fisher_exact_p=fisher)

def paired_p(b, c):
    n = b+c
    return dict(only_ceus=b,only_mri=c,
                exact_p=min(1,2*sum(comb(n,k) for k in range(min(b,c)+1))/2**n),
                asympt_p=erfc(abs(b-c)/sqrt(2*n)) if n else None)

def fractions(tbl):
    a,b,c,d=tbl # TP, FP, FN, TN
    return [(a,a+c),(d,b+d),(a,a+b),(d,c+d),(a+d,a+b+c+d)]

def confusion(joint,k,margin,both_override=None):
    n=sum(map(sum,joint)); pos=sum(margin[0]); neg=n-pos
    both=joint[k][k]
    rows=[sum(joint[k]),sum(r[k] for r in joint)]
    a,c=margin[0][k],margin[1][k]
    b,d=rows[0]-a, rows[1]-c
    poss=range(max(0,a+c-pos,both-min(b,d)),min(a,c,both,both-max(0,b+d-neg))+1)
    matches=[]
    for x in poss:
        y=both-x
        if both_override is not None and x!=both_override:
            continue
        p=[x,a-x,c-x,pos-a-c+x];q=[y,b-y,d-y,neg-b-d+y]
        assert min(p+q)>=0
        matches.append([p,q])
    assert len(matches)==1
    p,q=matches[0]
    return ([[a,b,pos-a,neg-b],[c,d,pos-c,neg-d]],p,q)

def paired_auc(p,q):
    # For binary ROC h(pos,neg)=1, 1/2, 0, thus AUC=(sensitivity+specificity)/2.
    # Paired DeLong projections reduce to signed call differences by disease stratum.
    def var(x,n):
        d=x[1]-x[2]
        return (x[1]+x[2]-d*d/n)/(n*(n-1))
    m,n=sum(p),sum(q)
    diff=((p[1]-p[2])/m-(q[1]-q[2])/n)/2
    aps=((p[0]+p[1])/m+1-(q[0]+q[1])/n)/2
    bps=((p[0]+p[2])/m+1-(q[0]+q[2])/n)/2
    se=sqrt(var(p,m)+var(q,n))/2
    return dict(auc=[aps,bps],delta=diff,se=se,z=diff/se,p=erfc(abs(diff/se)/sqrt(2)),joint_positive=p,joint_negative=q)

def current(joint,k,margin,both_override=None):
    tables, p, q=confusion(joint,k,margin,both_override)
    ju=paired_auc(p,q)
    return dict(metric_two_group=[two_group(*z) for z in zip(*map(fractions,tables))],
           joint_order=["both_positive","ceus_only","mri_only","both_negative"],
           sensitivity_paired=paired_p(p[1],p[2]),specificity_paired=paired_p(q[1],q[2]),
           binary_auc_paired=ju,confusion_count_order=["TP","FP","FN","TN"],margins=tables)

def kap(m):
    n=sum(map(sum,m))
    obs=Fraction(sum(m[i][i] for i in range(len(m))),n)
    exp=sum(Fraction(sum(row)*sum(col),n*n) for row,col in zip(m,zip(*m)))
    return float((obs-exp)/(1-exp))

def wilson(n,k,z=1.959963984540054):
    t=k/n;c=1+z*z/n
    w=z*sqrt(t*(1-t)/n+z*z/(4*n*n))
    return [100*(t+z*z/(2*n)-w)/c,100*(t+z*z/(2*n)+w)/c]

out={}
a=inp["ding"]
dh=current(a["table3"],2,a["hcc_margin"])
do=current(a["table3"],3,a["om_margin"])
out["ding"]={"HCC_LR5":dh,"other_malignancy_LRM":do,"kappa_T1_T2_T3":[kap(a[x]) for x in ("table1","table2","table3")],
             "P_range_df1_if_chisquare_rounds_to_3_82":[erfc(sqrt(3.825/2)),erfc(sqrt(3.815/2))]}

q=inp["qin"]; src=q["source_audit"]
u=src["table5_tp"];f=src["table5_fp"]
intersect=u[0]+u[1]-u[2]
assert intersect==q["table2"][2][2] and f[0]+f[1]-f[2]==0
qh=current(q["table2"],2,q["hcc_margin"],intersect)
out["qin"]={"HCC_LR5":qh,"kappa_T2":kap(q["table2"]),
            "rounded_ding_p_printed_to_two_decimals":[str(rounded(p,2)) for p in a["source_audit"]["HCC_LR5_reported"][1:]],
            "qin_three_p_printed":src["hcc_lr5_reported"][1:],
            "qin_three_computed_pearson_to_two_decimals":[str(rounded(t["pearson_p"],2)) for t in qh["metric_two_group"][1:4]],
            "qin_table5_combined_1_to_3_auc_paired":paired_auc([u[0],0,u[2]-u[0],82-u[2]],[f[0],0,f[2]-f[0],45-f[2]]),
            "qin_table5_criteria_sensitivity":[pct(x,x+y) for x,y in zip(u,src["table5_fn"])],
            "qin_table5_criteria_ppv":[pct(x,x+y) for x,y in zip(u,f)],
            "registry":dict(actual_start_to_first_submit_days=(date.fromisoformat(q["registry"]["first_submit"])-date.fromisoformat(q["registry"]["start_actual"])).days,
                actual_start_to_first_post_days=(date.fromisoformat(q["registry"]["posted"])-date.fromisoformat(q["registry"]["start_actual"])).days,
                paper_excess_people_vs_current_registry=q["people"]-q["registry"]["enrolment"],
                closure_to_article_end_months_label=(int(q["window"][1][:4])-int(q["registry"]["completion_actual"][:4]))*12+int(q["window"][1][5:])-int(q["registry"]["completion_actual"][5:7]))}

w=inp["wuhan"]
out["wuhan"]={k:[two_group(*z) for z in zip(*([f[i] for i in (0,1,4,2,3)] for f in map(fractions,w[k])))] for k in ("retro","pro")}
wr=out["wuhan"]
wr["pearson_reproduced_to_3_dp"]={k:[rounded(t["pearson_p"],3)==rounded(f,3) for t,f in zip(wr[k],w[k+"_P"])] for k in ("retro","pro")}
wr["abstract_printed_fractions_take_as_specificity"]=two_group(*w["abstract_specificity_fractions"])
wr["persons_lesions"]= {k:sum(z[k] for z in w["units"]) for k in ("people","lesions")}
wr["prospective_ppv_95_wilson"]=[wilson(a+b,a) for a,b,c,d in w["pro"]]
# Every arbitrary common subset retains at most two misses in either group,
# so both discordant cell counts individually range from 0 to 2.
wr["any_common_subset_mcnemar_min_exact"]=min(paired_p(i,j)["exact_p"] for i in range(3) for j in range(3))
ww=w["RFminus_table3"]
wr["RFminus_table3"]={"malignancy_printed_sum":sum(ww["all_malignancy"]),"benign_printed_sum":sum(ww["benign"]),
  "sum_shortfall":sum(ww["counts"])-sum(ww["all_malignancy"])-sum(ww["benign"]),"LR4_benign_printed_fraction_percent":pct(ww["benign"][3],ww["counts"][3]),
  "LR4_benign_candidate_complement":ww["counts"][3]-ww["all_malignancy"][3],
  "LR4_benign_candidate_complement_percent":pct(ww["counts"][3]-ww["all_malignancy"][3],ww["counts"][3])}

f=inp["foundations"];z=f["zheng"];t=f["terzi"];y=f["huang_jy"]
out["foundations"]={"T_LR4_HCC_given_LR4_pct":pct(*t["lr4"]),"T_LR4_given_HCC_pct":pct(t["lr4"][0],t["hcc"]),
   "H_LR4_HCC_given_LR4_pct":pct(*y["lr4"]),"H_LR4_given_HCC_pct":pct(y["lr4"][0],y["positive"]),
   "Y_LR5_PPV_pct":pct(*y["lr5"]),"Hou_ref16_LR5_PPV_pct":pct(*f["hou_refs"]["yang_lr5"]),"Z_LR5_PPV_pct":pct(*z["lr5"]),"Z_specificity_table_pct":pct(*z["specificity_table"]),
   "Z_HCC_sum_results_and_table":sum(z["hcc_classes_LR3_LR4_LR5_LRM"]),
   "Z_sensitivity_conditional_pct_for_table_vs_results":[pct(z["lr5"][0],j) for j in (z["hcc_diagnostic_table"],z["hcc_text"])],
   "Z_specificity_conditional_pct_for_table_vs_results":[pct(z["lesions"]-j-(z["lr5"][1]-z["lr5"][0]),z["lesions"]-j) for j in (z["hcc_diagnostic_table"],z["hcc_text"])]}

if "published_illustration_registration" in inp:
    im=inp["published_illustration_registration"]
    out["illustration_fingerprints"]={k:{m:[min(r[m] for r in v),max(r[m] for r in v)] for m in ("highpass_ncc","gray_r")} for k,v in im["results"].items()}
    out["illustration_fingerprints"]["same_position_highpass_gt_0_65"]={k:sum(r["highpass_ncc"]>.65 for r in v) for k,v in im["results"].items()}

print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))

