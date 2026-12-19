from pathlib import Path
import decimal as dec
import itertools as it
import json, math
from statistics import mean
d=json.loads(Path(__file__).with_name("inputs.json").read_text())
sqrt,exp,log=math.sqrt,math.exp,math.log
z975=1.959963984540054
def p_from_z(z): return math.erfc(abs(z)/sqrt(2))
def sig(est,var,onlog=False):
    if onlog:
        lo,hi=exp(log(est)-z975*sqrt(var)),exp(log(est)+z975*sqrt(var))
        z=log(est)/sqrt(var)
    else:
        lo,hi=est-z975*sqrt(var),est+z975*sqrt(var)
        z=est/sqrt(var)
    return dict(estimate=est,CI=[lo,hi],z=z,p=p_from_z(z))
def continuous(rows,random=False):
    v=[sa**2/na+sb**2/nb for _,a,sa,na,b,sb,nb in rows]
    x=[a-b for _,a,sa,na,b,sb,nb in rows]
    w=[1/u for u in v]
    fixed=sum(a*b for a,b in zip(w,x))/sum(w)
    q=sum(a*(b-fixed)**2 for a,b in zip(w,x))
    tau=max(0,(q-len(w)+1)/(sum(w)-sum(a*a for a in w)/sum(w))) if random else 0.
    w=[1/(u+tau) for u in v]
    return dict(**sig(sum(a*b for a,b in zip(w,x))/sum(w),1/sum(w)),Q_fixed=q,tau_squared=tau,weights=[a/sum(w) for a in w])
def rr_mh(rows):
    rr_num=sum(a*nc/(nt+nc) for _,a,nt,c,nc in rows)
    ws=[c*nt/(nt+nc) for _,a,nt,c,nc in rows]; rr_den=sum(ws)
    var_num=sum((nt*nc*(a+c)-a*c*(nt+nc))/(nt+nc)**2 for _,a,nt,c,nc in rows)
    return dict(**sig(rr_num/rr_den,var_num/(rr_num*rr_den),onlog=True),
                events=[sum(r[1] for r in rows),sum(r[3] for r in rows)],
                totals=[sum(r[2] for r in rows),sum(r[4] for r in rows)],
                weights=[w/rr_den for w in ws],
                rows={r[0]:sig(r[1]/r[2]/(r[3]/r[4]),
                              1/r[1]-1/r[2]+1/r[3]-1/r[4],onlog=True) for r in rows})
def candidates(percent,n):
    D=dec.Decimal
    a=D(percent)
    return [j for j in range(n+1) if (D(100)*j/n).quantize(a,rounding=dec.ROUND_HALF_UP)==a]
def contingency(a,nt,c,nc):
    b,dd=nt-a,nc-c
    N=nt+nc
    def hyp(x): return math.comb(nt,x)*math.comb(nc,a+c-x)/math.comb(N,a+c)
    cutoff=hyp(a)
    fisher=sum(p for p in (hyp(x) for x in range(max(0,a+c-nc),min(nt,a+c)+1)) if p<=cutoff*(1+1e-13))
    den=nt*nc*(a+c)*(b+dd)
    x2=N*(a*dd-b*c)**2/den
    y2=N*max(0,abs(a*dd-b*c)-N/2)**2/den
    return dict(table=[[a,b],[c,dd]],Pearson_chi2=x2,Pearson_P=p_from_z(sqrt(x2)),Yates_P=p_from_z(sqrt(y2)),Fisher_two_sided=fisher)
def lower_F(q):
    u,s,n=q["mean"],q["sd"],q["n"]
    # Three repeated observations on identical participants. Bessel-corrected SDs.
    # SS_time = n/k * sum_{j<l}(mu_j-mu_l)^2;
    # MS_error = tr(P S P)/(k-1) <= sum(s_j^2)/(k-1), P = I - 11'/k.
    # Conservative lower bounds move both means and SDs in favourable rounding directions.
    num=n*sum(max(0,abs(a-b)-.010)**2 for a,b in it.combinations(u,2))/len(u)
    minf=num/sum((x+.005)**2 for x in s)
    t_low=[sqrt(n)*max(0,abs(u[j]-u[0])-.010)/(s[j]+s[0]+.010) for j in (1,2)]
    answer=dict(F_lower_bound=minf,F_as_printed=q["F_as_printed"],P_as_printed=q["P_as_printed"],
                minimum_abs_paired_t_6m_and_12m=t_low)
    if q["endpoint"]=="MMSE":
        answer["min_people_below_meta_eligibility_24"]=math.ceil(n*(24-(u[0]+.005))/24)
    return answer
mm=d["meta2017_fig3_MMSE_12_months"]
orig_han=mm[-1][:4]+[22.55,3.54,60]
six_han=d["meta2017_fig3_MMSE_6_months_Han"]
assert mm[-1][4:7]==six_han[1:4] and six_han[1:4]==[25.11,3.08,60]
assert orig_han[4:7]==d["han2016_original_table4_MQ_and_table5_MMSE"][0]["mean"][2:]+[3.54,60]
tvals=[abs(a["mean"][i]-b["mean"][i])/sqrt(a["sd"][i]**2/a["n"]+b["sd"][i]**2/b["n"])
       for i in range(3) for a,b in [d["han2016_original_table4_MQ_and_table5_MMSE"][:2]]]
rows={k:rr_mh(v) for k,v in d["meta2017_fig5_RR"].items()}
ct=d["meta2017_Table2_roster"]
fig_names=set(r[0] for v in d["meta2017_fig5_RR"].values() for r in v)
res={
 "han_12m_original_vs_copied": dict(original=continuous([orig_han]),copied=continuous([mm[-1]]),
         source_between_arm_abs_t_baseline_6m_12m=tvals),
 "meta2017_12m_MMSE_as_printed":continuous(mm,True),
 "meta2017_12m_MMSE_with_only_Han_cell_restored":continuous(mm[:-1]+[orig_han],True),
 "meta2017_12m_MMSE_without_Han":continuous(mm[:-1],True),
 "han_2016_same_n_RM_ANOVA_lower_bounds":{
         q["endpoint"]+" "+q["arm"]:lower_F(q) for q in d["han2016_original_table4_MQ_and_table5_MMSE"]},
 "meta2017_CDT_fixed_IV":{n:continuous(v) for n,v in d["meta2017_fig4_CDT"].items()},
 "meta2017_conversion_MH":rows,
 "meta2017_12m_conversion_without_Han_sensitivity":rr_mh([r for r in d["meta2017_fig5_RR"]["12"] if r[0]!="Han 2016"]),
 "meta2017_reporting_trials_vs_rows":dict(all_randomized_from_table2=sum(x[1]+x[2] for x in ct),
      trials_with_dementia_reported=[r[0] for r in ct if "dementia" in r[4]],
      fig5_unique_trials=sorted(fig_names), fig5_rows=sum(map(len,d["meta2017_fig5_RR"].values())),
      group_of_Li=[r[3] for r in ct if r[0]=="Li 2013"][0]),
 "original_percent_back_enumeration_and_tests":{},
 "Dodge_2008_observed_risks_not_KM_or_Cox":{},
 "GEM_2008_arm_totals":None}
for n,p,nt,q,nc in d["dong2012_liu_2017_quote_and_original_percentages"]:
    ls,rs=candidates(p,nt),candidates(q,nc)
    assert len(ls)==len(rs)==1
    res["original_percent_back_enumeration_and_tests"][n]=contingency(ls[0],nt,rs[0],nc)
D=d["dodge2008"]
assert sum(D["analyzed"])+sum(D["after_randomization_exclusions"])==D["randomized"]
for k in ["CDR_zero_to_half_events","subsequent_CDR_ge_1_events"]:
    res["Dodge_2008_observed_risks_not_KM_or_Cox"][k]=[x/n for x,n in zip(D[k],D["analyzed"])]
res["GEM_2008_arm_totals"]=dict(randomized=sum(d["gem2008"]["randomized"]),MCI=sum(d["gem2008"]["MCI_randomized"]))
assert res["meta2017_reporting_trials_vs_rows"]["all_randomized_from_table2"]==815
assert [round(rows[v]["estimate"],2) for v in ("6","12")]==[.27,.32]
assert res["han_2016_same_n_RM_ANOVA_lower_bounds"]["MMSE control"]["F_lower_bound"]>0.987
assert res["han_2016_same_n_RM_ANOVA_lower_bounds"]["MMSE active"]["F_lower_bound"]>15.260
print(json.dumps(res,ensure_ascii=False,indent=2))
