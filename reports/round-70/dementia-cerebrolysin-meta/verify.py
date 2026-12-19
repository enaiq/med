from pathlib import Path
import itertools, math, json
from decimal import Decimal as D, ROUND_HALF_UP
d=json.loads(Path(__file__).with_name("inputs.json").read_text())
z95=1.959963984540054
def logor(a,n,b,k):
    OR=a*(k-b)/((n-a)*b)
    y=math.log(OR)
    e=math.sqrt(1/a+1/(n-a)+1/b+1/(k-b))
    return dict(odds_ratio=OR,logOR=y,SE=e,wald_CI=[math.exp(y-z95*e),math.exp(y+z95*e)])
def fixed_or_random(rows,tau2=None):
    x=[v[1] for v in rows]
    w0=[1/(v[2]**2) for v in rows]
    weight0=sum(w0)
    m=sum(z*w for z,w in zip(x,w0))/weight0
    q=sum(w*(z-m)**2 for z,w in zip(x,w0))
    if tau2 is None:tau2=max(0,(q-len(w0)+1)/(weight0-sum(w*w for w in w0)/weight0))
    ws=[1/(r[2]**2+tau2) for r in rows]
    est=sum(w*y for y,w in zip(x,ws))/sum(ws)
    se=1/math.sqrt(sum(ws))
    return dict(estimate=est,SE=se,CI=[est-z95*se,est+z95*se],
                p=math.erfc(abs(est)/se/math.sqrt(2)),Q=q,tau_squared=tau2)
q=d["wei2006_aeadverse_table2_printed"]
a={k:[sum(v) for v in zip(*(r[k] for r in q["rows"]))] for k in q["printed"]}
bad={k:[v-w for v,w in zip(x,q["printed"][k])] for k,x in a.items()}
xnum,xden,xperc=d["wei2007_table2_xiao_control_displayed_n_percent"]
matching=[n for n in range(xnum,110) if (D(xnum)*100/n).quantize(D(xperc),rounding=ROUND_HALF_UP)==D(xperc)]
cgi=d["wei2007_table2_cgi_rows"]
pred=[]
for name,A,n,B,k,target in cgi:
    if name.startswith("Xiao"):
        pred.append(dict(name=name,with_printed_n=logor(A,n,B,xden),using_percent_compatible_n=logor(A,n,B,k),
                         target_2006_forest=target,match_3_decimal_if_pct_denominator=round(logor(A,n,B,k)["logOR"],3)==target,match_3_decimal_using_printed_n=round(logor(A,n,B,xden)["logOR"],3)==target))
    else:
        pred.append(dict(name=name,**logor(A,n,B,k),target_2006_forest=target,
                         match_3_decimal=(round(logor(A,n,B,k)["logOR"],3)==target) if target else None))
res={"wei2006_aeadverse_column_sums":a,"wei2006_computed_minus_printed":bad,
     "wei2006_wei2007_CGI_fingerprints":pred,
     "wei2007_Xiao_control_percent_n_candidates":matching,
     "wei2007_nominal_two_table_total":{
        "five_rows_printed_n_with_80":sum(a[2]+a[4] for a in cgi[:5])-1,
        "five_rows_pct_consistent_Xiao_81":sum(a[2]+a[4] for a in cgi[:5]),
        "six_rows_printed_n_with_80":sum(a[2]+a[4] for a in cgi)-1},
     "panisset_source_vs_wei2007_3mo_difference":{},
     "wei2007_adas_meta_positive_control":{},
     "als2021_Xiao_CGI_exact_repeated_row":logor(*d["als_2021_xiao_CGI_both_fig3C_4B"]),
     "zhou2005_study_nominal_groups_sum":sum(a[1]+a[2] for a in d["zhou2005_study_nominal_groups"])}
for k in ["panisset_2002_table2_3_month_ADAS_cog_active_mean_SE_and_control_mean_SE","wei2007_table3_3_month_panisset"]:
    m,se,x,s=d[k]
    res["panisset_source_vs_wei2007_3mo_difference"][k]=dict(active_minus_placebo=m-x,unadjusted_independent_group_combination_SE=math.hypot(se,s))
vals=d["wei2007_table5_ADAS_rows"]
res["wei2007_adas_meta_positive_control"]={"fixed_from_printed_contrasts":fixed_or_random(vals,0),
                       "DL_by_printed_contrasts_as_independent_example":fixed_or_random(vals)}
def smd_rows(rows):
    out=[]
    for name,m,s,n,c,t,k in rows:
        N=n+k; df=N-2
        pooled=math.sqrt(((n-1)*s*s+(k-1)*t*t)/df)
        g=(m-c)/pooled*(1-3/(4*df-1))
        se=math.sqrt(N/(n*k)+g*g/(2*(N-3.94)))
        out.append([name,g,se])
    return out
for part,outcome in [("3D","BPSD"),("3E","ADL")]:
    fig=d["als_2021_fig"+part+"_"+outcome]
    allN=sum(r[3]+r[6] for r in fig)
    retained=fig[:-4]
    combos={}
    for j,k in itertools.product((0,1),repeat=2):
        sub=retained+[fig[-4+j],fig[-2+k]]
        combos[str(j)+str(k)]={"without_dependence_fixed":fixed_or_random(smd_rows(sub),0),
                             "without_dependence_DL":fixed_or_random(smd_rows(sub))}
    res["als2021_fig"+part+"_overcounts"]={"all_fig_n":allN,"text_n":d["als_2021_fig"+part+"_text_n"],
          "same_cohort_persons_repeated":allN-d["als_2021_fig"+part+"_text_n"],
          "raw_fixed":fixed_or_random(smd_rows(fig),0),"raw_DL":fixed_or_random(smd_rows(fig)),
          "one_endpoint_per_trial_sensitivities":combos}
assert matching==[81]
assert a["active_grades"]==[67,40,25]
assert bad["active_grades"]==[0,0,12]
assert res["zhou2005_study_nominal_groups_sum"]==802
print(json.dumps(res,ensure_ascii=False,indent=2))
