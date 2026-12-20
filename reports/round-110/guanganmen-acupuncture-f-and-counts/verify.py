#!/usr/bin/env python3
"""Reproduce audit arithmetic using public arm-level summaries."""
from datetime import date
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, localcontext
import json
from math import erfc,sqrt,lgamma,log,log1p,exp
from pathlib import Path

i=json.loads(Path(__file__).with_name("inputs.json").read_text())
p=i["pilot_domestic"]; m=i["main_guanganmen"]

def half(x):
    return D(".5").scaleb(D(x).as_tuple().exponent)

def rounding_interval(x):
    return D(x)-half(x),D(x)+half(x)

def one_decimal(x): return str(x.quantize(D(".1"),rounding=ROUND_HALF_UP))
def two_decimals(x): return str(x.quantize(D(".01"),rounding=ROUND_HALF_UP))
def at_n(mean,n):
    lo,hi=rounding_interval(mean)
    return list(range(int((n*lo).to_integral_value(rounding=ROUND_CEILING)),int((n*hi).to_integral_value(rounding=ROUND_FLOOR))+1))

# For X=chi-square(df1)/df1 and Y=chi-square(df2)/df2, E(X^2)<=3 for df1>=1.
# Thus P(X>=a)*P(Y<=a/f) >= (1-a)^2 / 3 * (1-f/a), for f<a<1.
def f_lower_printed(stat,a):
    _,f=rounding_interval(stat)
    return (1-a)**2/D(3)*(1-f/a)

def norm_control(z,p):
    (l,u)=rounding_interval(str(abs(D(z))))
    lp,up=rounding_interval(p)
    low,high=erfc(float(u)/sqrt(2)),erfc(float(l)/sqrt(2))
    return {"p_range_if_normal":[round(low,7),round(high,7)],"compatible":low<=float(up) and high>=float(lp)}

def beta_fraction(a,b,x):
    # Standard continued fraction for the regularized beta CDF.
    tiny=1e-300
    c=1.0; d=1-(a+b)*x/(a+1)
    d=1/(d if abs(d)>tiny else tiny)
    h=d
    for n in range(1,400):
        aa=n*(b-n)*x/((a+2*n-1)*(a+2*n))
        d=1+aa*d; d=d if abs(d)>tiny else tiny
        c=1+aa/c; c=c if abs(c)>tiny else tiny
        d=1/d; h*=d*c
        aa=-(a+n)*(a+b+n)*x/((a+2*n)*(a+2*n+1))
        d=1+aa*d; d=d if abs(d)>tiny else tiny
        c=1+aa/c; c=c if abs(c)>tiny else tiny
        d=1/d; delta=d*c; h*=delta
        if abs(delta-1)<1e-14:
            return h
    raise ValueError("CDF fraction convergence")

def beta_reg(a,b,x):
    bt=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    return bt*beta_fraction(a,b,x)/a if x<(a+1)/(a+b+2) else 1-bt*beta_fraction(b,a,1-x)/b

def f_upper(f,a,b):
    return beta_reg(b/2,a/2,b/(b+a*f))

def conservative_GG_tail(f_upper_endpoint):
    # A two-arm, four-visit repeated-measures ANOVA gives
    # d1=3*epsilon in [1,3], d2=(N-2)*d1, 3<=N<=19.
    # The regularized beta CDF is decreasing in its first shape and increasing in
    # its second shape. This covers each entire quarter-df interval, not just a grid.
    f=float(f_upper_endpoint)
    bag=[]
    for k in range(1,18):
        tph=f/(f+k)
        for j in range(4,12):
            lo,hi=j/4,(j+1)/4
            lower=1-beta_reg(lo/2,k*hi/2,tph)
            bag.append((lower,k,lo,hi))
    return min(bag)

f_cases = {}
for key,(f,pv) in p["table3_ADAS_Cog"]["F_labeled"].items():
    picked=(1,17) if key=="group" else (3,51)
    row = {"printed":[f,pv],"illustrative_numerator_denominator_df":list(picked),
           "illustrative_standard_F_upper_tail":round(f_upper(float(f),*picked),9)}
    if D(f)<D(".999"):
        # Convenient near-optimal fixed threshold a=(f_upper+0.25) ~0.86 or ~0.37;
        # use exact rational numbers independent of numerator/denominator degrees.
        a=D(".735") if key=="time" else D(".50")
        bound=f_lower_printed(f,a)
        row.update({"Paley_Zygmund_numerator_threshold":str(a),"upper_tail_conservative_lower_bound":f"{bound:.12f}",
                    "printed_p_rounding_upper":str(rounding_interval(pv)[1]),
                    "rounding_excluded_using_bound":bound>rounding_interval(pv)[1]})
    if key in ("time","interaction"):
        lower,k,l,u=conservative_GG_tail(rounding_interval(f)[1])
        row["if_four_visit_two_arm_GG_n_max_19"]={
            "F_tail_lower":round(lower,9),"minimum_bound_at_complete_n":k+2,"enclosing_numerator_df_interval":[l,u],
            "rounded_printed_p_excluded":lower>float(rounding_interval(pv)[1])}
    f_cases[key]=row
assert f_cases["time"]["rounding_excluded_using_bound"]
assert f_cases["interaction"]["if_four_visit_two_arm_GG_n_max_19"]["rounded_printed_p_excluded"]

recruit=p["recruitment_2021"]
n=sum(p["n"].values())
nch={k:sum(v) for k,v in recruit["channels"].items()}
assert sum(nch.values())==n
rates={k:one_decimal(D(v)*100/n) for k,v in nch.items()}
assert rates==recruit["channel_percent_reported"]

# Necessary integer raw moments for unweighted sample mean and sample SD.
# For integer observations x_i, Q=sum(x_i^2) and S=sum(x_i) must have the same parity.
def moments(mean,sd,n,max_x):
    rs=[]
    lo,hi=rounding_interval(sd)
    for s in at_n(mean,n):
        if s<0 or s>max_x*n: continue
        pla,plb=(n-1)*lo**2+D(s*s)/n,(n-1)*hi**2+D(s*s)/n
        for q in range(int(pla.to_integral_value(rounding=ROUND_CEILING)),int(plb.to_integral_value(rounding=ROUND_FLOOR))+1):
            if q%2==s%2 and s<=q<=max_x*s:
                rs.append([s,q])
    return rs

adh={}
for g,a in m["table4_integer_sessions"].items():
    n=m["n"][g]; keys=m["table4_order"]
    each={k:[c for c in range(1,n+1) if at_n(mu,c)] for k,mu in zip(keys,a["means"])}
    check={k:[c for c in range(2,n+1) if moments(mu,sd,c,m["table4_maximum_scheduled_sessions"])] for k,mu,sd in zip(keys,a["means"],a["SDs"])}
    z3=dict(zip(keys,[at_n(mu,n) for mu in a["means"]]))
    adh[g]={"candidate_n_by_mean":each,"common_n_by_mean":sorted(set.intersection(*[set(v) for v in each.values()])),
            "candidate_n_by_mean_and_necessary_sample_sd_moments":check,
            "integer_numerators_at_randomized_n":z3}
assert adh["EA"]["common_n_by_mean"]==[] and adh["sham"]["common_n_by_mean"]==[33]
ea=adh["EA"]["integer_numerators_at_randomized_n"]
forced=ea["all_objective"][0]-ea["weather"][0]-ea["pandemic"][0]
alternative={"holiday_count_if_categories_partition_common_33":forced,
             "mean_2dp_for_that_count":two_decimals(D(forced)/m["n"]["EA"]),
             "sample_mean_sd_necessary_integer_moments_at_1_88":moments("1.88","1.32",m["n"]["EA"],m["table4_maximum_scheduled_sessions"]),
             "sample_mean_sd_necessary_integer_moments_if_effective_n_18":moments("1.89","1.32",18,m["table4_maximum_scheduled_sessions"])}
assert alternative["mean_2dp_for_that_count"]=="1.88"
sh=adh["sham"]["integer_numerators_at_randomized_n"]
assert sh["all_objective"][0]==sum(sh[k][0] for k in ("holidays","weather","pandemic"))

adl={}
for key,vs in m["ADL_parts"].items():
    if len(vs)!=3: continue
    tot,b,i=map(D,vs)
    adl[key]={"reported_total":str(tot),"sum_reported_components":str(b+i),"total_minus_sum_of_public_estimates":str(tot-b-i)}
assert all(adl[k]["total_minus_sum_of_public_estimates"]=="0.00" for k in ("baseline_EA","baseline_sham"))

method=m["adas_cog"]
absent=sorted(set(map(int,method["table2_I_minus_Sham"]))-set(method["methods_weeks"]))
assert absent==[4,12]
crit=-D(method["MCID_magnitude"])
c24={}
for name,r in [("ITT",method["table2_I_minus_Sham"]["24"]),("PP",method["PP_week24"])]:
    x,l,u=map(D,r[:3])
    c24[name]={"point_more_negative_than_negative_MCID":x<crit,"interval_contains_negative_MCID":l<=crit<=u,
               "interval_below_zero":u<0,"reported_P":r[3]}

dates={k:date.fromisoformat(v) for k,v in m["dates"].items()}
print(json.dumps({
"pilot_time_group_interaction":f_cases,"pilot_timepoint_Z_P_positive_checks":[norm_control(z,pr) for z,pr in zip(p["table3_ADAS_Cog"]["by_visit_Z"],p["table3_ADAS_Cog"]["by_visit_P"])],
"pilot_recruitment_positive_check":{"n":n,"counts_by_channel":nch,"percent":rates},
"pilot_table7_equal_summary_coordinates":[k for k in ("EA","sham","between_ZP") if p["table7_CIBIC"][k+"_before"]==p["table7_CIBIC"][k+"_after"]],
"main_trial_additional_result_weeks":absent,"main_trial_week24_ADAS_Cog_MCID":c24,
"main_trial_adherence_integer_lattice":adh,"main_trial_adherence_alternative_hypotheses":alternative,
"main_trial_ADL_component_check":adl,
"main_trial_registry":{"registration_to_planned_recruitment_days":(dates["registry_planned_recruitment_start"]-dates["registry_first_registration"]).days,
"reported_end_minus_latest_registered_planned_end_days":(dates["article_end"]-dates["registry_planned_execute_end"]).days}
},ensure_ascii=False,sort_keys=True,indent=2))
