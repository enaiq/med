"""Reproduce checks from printed article aggregates; Python standard library only."""
from fractions import Fraction as F
from math import sqrt, log
from pathlib import Path
from statistics import NormalDist
import json

base = Path(__file__).resolve().parent
data = json.loads((base / "inputs.json").read_text(encoding="utf-8"))

def fraction_window(print_value):
    s = str(print_value)
    eps = F(1, 2 * 10**(len(s.split(".")[1]) if "." in s else 0))
    return F(s) - eps, F(s) + eps

def allowed(x, print_value):
    lo, hi = fraction_window(print_value)
    return lo <= x <= hi

def rounded_list(vals):
    return [round(float(v), 12) for v in vals]

def per(x, n):
    return F(100*x, n)

def indicators(tp, fn, tn, fp):
    return per(tp,tp+fn), per(tn,tn+fp), per(tp,tp+fp), per(tn,tn+fn)

def inverse(n, printed, scale=100):
    return [k for k in range(n+1) if allowed(F(scale*k,n), printed)]

def qstat(a, b):
    n, m = sum(a), sum(b)
    return sum((F(x*m-y*n)**2 / ((x+y)*n*m) for x,y in zip(a,b) if x+y), F(0))

def average(numbers):
    return sum(numbers, F(0))/len(numbers)

def average_bounds(g1,g2,n1,n2):
    a,b = fraction_window(g1), fraction_window(g2)
    return tuple((n1*a[i]+n2*b[i])/(n1+n2) for i in (0,1))

l=data["li"]
lp,ln=l["metrics"]["n_positive"], l["metrics"]["n_negative"]
lrows={}
for name,se,sp,ppv,npv,label in l["metrics"]["rows"]:
    choices=[]
    for tp in inverse(lp,se):
        for tn in inverse(ln,sp):
            fn,fp=lp-tp,ln-tn
            choices.append((tp,fn,tn,fp))
    assert len(choices)==1 and 200-F(se)-F(sp)==F(label)
    tp,fn,tn,fp=choices[0]
    values=indicators(tp,fn,tn,fp)
    err_sum=per(fp,ln)+per(fn,lp)
    assert allowed(err_sum,label)
    lrows[name]={"TP_FN_TN_FP":choices[0],
                "SE_SP_PPV_NPV_percent":rounded_list(values),
                "SE_SP_PPV_NPV_compatible":[allowed(x,y) for x,y in zip(values,(se,sp,ppv,npv))],
                "ordinary_error_percent":float(per(fn+fp,lp+ln)),
                "printed_error_column_percent":float(F(label)),
                "false_positive_plus_false_negative_percent_from_exact_counts":float(err_sum)}
assert [k for k,v in lrows.items() if not all(v["SE_SP_PPV_NPV_compatible"])]==["GPCOG-I"]
lc=l["cohort"]
lgroup={}
for name,c,o,cp,op in lc["strata"]:
    denominators=[sum(c),sum(o)]
    assert all(allowed(per(k,denominators[0]),p) for k,p in zip(c,cp))
    assert all(allowed(per(k,denominators[1]),p) for k,p in zip(o,op))
    lgroup[name]=denominators
layout={}
for n1,n2 in [lc["listed"], lgroup["age"]]:
    rows={}
    for key,tot,c,o in lc["average_rows"]:
        a,b=average_bounds(c,o,n1,n2)
        lo,hi=fraction_window(tot)
        rows[key]={"mixture_envelope":rounded_list((a,b)),
                   "overlaps_printed_total":max(a,lo)<=min(b,hi)}
    clow=fraction_window(lc["mmse_sd"][1])[0]
    olow=fraction_window(lc["mmse_sd"][2])[0]
    low=sqrt(((n1-1)*clow**2+(n2-1)*olow**2)/(n1+n2-1))
    rows["MMSE_SD_within_group_only_lower_bound"]=round(low,12)
    layout[f"{n1}+{n2}"]=rows
assert sum(lc["listed"])==sum(lgroup["age"])==lc["total"]==lp+ln
l_out={"label_identity_rows":len(lrows),"threshold_rows":lrows,
       "printed_demographic_denominators":lgroup,"mean_and_sd_checks":layout,
       "dementia_by_printed_recruitment_denominators_percent":rounded_list(
           [per(k,n) for k,n in zip(lc["cases"],lc["listed"])])}

x=data["xu"]
xp=x["reference_dementia"]; xn=x["total"]-xp
x_out={"dementia":{"reported_reference_positive":xp,"reported_reference_negative":xn},
       "mci":{"patient_intermediate":x["patient_score_bands"][1],
              "informant_branches":x["informant_branches"]}}
assert sum(x["patient_score_bands"])==x["total"]
assert sum(x["informant_branches"])==x["patient_score_bands"][1]
assert x["patient_score_bands"][0]+x["informant_branches"][0]==x["screen_rows"][0][1]
for name,screen,se,sp in x["screen_rows"]:
    possible=[]
    for tn in inverse(xn,sp):
        fp=xn-tn
        tp=screen-fp
        fn=xp-tp
        assert 0<=tp<=xp
        possible.append({"TP_FN_TN_FP":[tp,fn,tn,fp],
                         "SE_SP_percent":rounded_list(indicators(tp,fn,tn,fp)[:2])})
    x_out["dementia"][name]={
        "computed_using_screen_positive_and_specificity":possible,
        "se_compatible_rows_over_all_denominators_le_reference_positive":
            [[n,k] for n in range(1,xp+1) for k in inverse(n,se)]}
tp=x["screen_mci_true_positive"]; xp=x["reference_mci"]; xn=x["total"]-xp
fp=x["informant_branches"][1]-tp
x_out["mci"]["SE_SP_percent"]=rounded_list(indicators(tp,xp-tp,xn-fp,fp)[:2])
assert x_out["dementia"]["GPCOG-dementia"]["se_compatible_rows_over_all_denominators_le_reference_positive"]==[]

u=data["liu"]; up=u["n_positive"]; un=u["n_negative"]
uout={"all_case_universe":{},"ROC_compatible_integer_counts":{}}
total,missing,bad=u["cohort_flow"]
done,valid=total-missing,total-missing-bad
assert sum(u["cohort_groups"])==valid
assert allowed(per(u["cohort_groups"][1],valid),u["mci_prevalence"])
uout["all_case_universe"]={"completed":done,"valid":valid,"mci_percent":float(per(u["cohort_groups"][1],valid))}
for cut,sens,fpr,j in u["printed_roc_points"]:
    ts,fs=inverse(up,sens,1),inverse(un,fpr,1)
    uout["ROC_compatible_integer_counts"][cut]={"TP":ts,"FP":fs,"joint_TP_FP":[
        [tp,fp] for tp in ts for fp in fs if allowed(F(tp,up)-F(fp,un),j)
    ]}
tp,fn,tn,fp=u["table5"]
assert tp+fn==up and tn+fp==un
assert all(allowed(i,v) for i,v in zip(indicators(tp,fn,tn,fp),u["table5_printed"]))
uout["table5"]={"TP_FN_TN_FP":[tp,fn,tn,fp],"metrics_percent":rounded_list(indicators(tp,fn,tn,fp)),
                "sensitivity_FPR_Youden":rounded_list([F(tp,up),F(fp,un),F(tp,up)-F(fp,un)])}
assert uout["ROC_compatible_integer_counts"]["12.5"]["joint_TP_FP"]==[[138,58],[139,58]]

y=data["yang"]; a=y["nc"]; b=y["mci"]; m=sum(a); n=sum(b)
ybins=([sum(a[:5]),sum(a[5:9]),a[9]],[sum(b[:5]),sum(b[5:9]),b[9]])
itemvals=[qstat([pc,m-pc],[pt,n-pt]) for pc,pt in zip(y["correct_nc"],y["correct_mci"])]
assert all(allowed(c,k) for c,k in zip(itemvals,y["printed_chi2_items"]))
totals=[sum(i*k for i,k in enumerate(arr)) for arr in (a,b)]
assert totals==[sum(y["correct_nc"]),sum(y["correct_mci"])]
win_mci=[F(2*sum(a[i+1:])+a[i],2*m) for i in range(len(a))]
win_nc=[F(2*sum(b[:i])+b[i],2*n) for i in range(len(b))]
auc=sum(k*v for k,v in zip(b,win_mci))/n
assert auc==sum(k*v for k,v in zip(a,win_nc))/m
vs=[sum(k*(v-auc)**2 for k,v in zip(gr,win))/(sum(gr)-1) for gr,win in ((b,win_mci),(a,win_nc))]
se=sqrt(vs[0]/n+vs[1]/m)
z95=NormalDist().inv_cdf(.975)
ci=[float(auc)-z95*se,float(auc)+z95*se]
auc_ci=[auc,*[F(str(c)) for c in ci]]
assert all(allowed(k,v) for k,v in zip(auc_ci,y["printed_auc_ci"]))
N=m+n
tie=sum((x+y)**3-(x+y) for x,y in zip(a,b))
U=auc*m*n
z=(float(U)-m*n/2)/sqrt(m*n/12*((N+1)-tie/(N*(N-1))))
assert allowed(F(str(z)),y["printed_rank_z"])
t=y["positive_cutoff_inclusive"]+1
tp,fn,tn,fp=sum(b[:t]),sum(b[t:]),sum(a[t:]),sum(a[:t])
contiguous=[]
for mask in range(1,1<<(len(a)-1)):
    cuts=[0]+[i for i in range(1,len(a)) if mask & (1<<(i-1))]+[len(a)]
    obs=[[sum(row[i:j]) for i,j in zip(cuts,cuts[1:])] for row in (a,b)]
    contiguous.append((qstat(*obs), cuts))
nearest,cutpoints=min(contiguous,key=lambda row: abs(row[0]-F(y["printed_chi2"])))
matches=sum(allowed(v,y["printed_chi2"]) for v,_ in contiguous)
g_stat=2*sum(cell*log(cell*N/((a[i]+b[i])*sum(row))) for row in (a,b)
              for i,cell in enumerate(row) if cell)
yout={"group_NC_MCI":[m,n],"pearson_df9":float(qstat(a,b)),
      "df9_likelihood_ratio_g":g_stat,
      "contiguous_partitions":{"examined":len(contiguous),"matches_at_printed_precision":matches,
                                "nearest_pearson":float(nearest),"nearest_edges_half_open":cutpoints},
      "pearson_df2_for_0_4_5_8_9":float(qstat(*ybins)),
      "pearson_df1_for_cutoff":float(qstat([fp,tn],[tp,fn])),
      "pearson_items":rounded_list(itemvals),"matching_item_tests":len(itemvals),
      "score_sum_and_item_sum":totals,"rank_U":float(U),"tie_corrected_rank_z":z,
      "empirical_auc_ci_delong":rounded_list(auc_ci),"cutoff_TP_FN_TN_FP":[tp,fn,tn,fp],
      "cutoff_metrics_percent":rounded_list(indicators(tp,fn,tn,fp)),
      "nc_ad8_eligible_max":y["nc_ad8_limit_exclusive"]-1,
      "nc_ad8_reported_p75":y["nc_ad8_p50_p25_p75"][2]}

print(json.dumps({"li_2013":l_out,"xu_2019":x_out,"liu_2021":uout,"yang_2024":yout},
                 ensure_ascii=False, indent=2, sort_keys=True))
