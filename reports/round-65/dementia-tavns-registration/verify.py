#!/usr/bin/env python3
"""统计指纹复算：标准正态与有限自由度 Student t；仅使用发表汇总。"""
import json
import math
from pathlib import Path
from correlation_power import power_for_r

x=json.loads(Path(__file__).with_name("inputs.json").read_text())
g=x["guo2026"]
nu=2*g["n_arm"]-2

def normalp(z):
    """标准正态双侧。"""
    return math.erfc(abs(z)/math.sqrt(2))

def student_even_df(t,df):
    """双侧 Student t。偶数df时把 CDF 积分化为有限多项式。"""
    assert df%2==0
    p=df//2-1
    u=abs(t)/math.sqrt(df+t*t)
    integ=math.fsum((-1)**k*math.comb(p,k)*u**(2*k+1)/(2*k+1) for k in range(p+1))
    factor=2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(math.pi)
    return 1-factor*integ

def interval(printed):
    f=float(printed)
    gap=.5*10**(-len(printed.split(".")[-1]))
    return f-gap,f+gap

def rank_audit(stat,ps,df=nu):
    z=float(stat); p=float(ps)
    l,u=interval(stat); lp,up=interval(ps)
    least_abs=min(abs(l),abs(u)) if l*u>=0 else 0
    most_abs=max(abs(l),abs(u))
    p_min_t=student_even_df(most_abs,df)
    return {"stat_as_printed":stat,"p_as_printed":ps,
            "p_normal":round(normalp(z),10),
            "normal_matches_to_3dp":round(normalp(z),3)==float(ps),
            "normal_compatible_with_both_printed_roundings":max(normalp(most_abs),lp)<=min(normalp(least_abs),up),
            "normal_display_interval":[round(normalp(most_abs),10),round(normalp(least_abs),10)],
            "p_t_max_df":round(student_even_df(z,df),10),
            "t_min_allowed_by_stat_rounding":round(p_min_t,10),
            "p_incompatible_with_any_two_sided_t_at_df_le_max":p_min_t>up}

a={q["measure"]:rank_audit(q["stat"],q["p"]) for q in g["rank_stat_as_printed"]}
assert len(a)==10 and all(q["normal_compatible_with_both_printed_roundings"] for q in a.values())
assert all(a[q]["p_incompatible_with_any_two_sided_t_at_df_le_max"] for q in ("MoCA-B评分","FAQ评分"))
tb=g["baseline_table"]
stats=next(q for q in tb if q[0]=="统计值")
ps=next(q for q in tb if q[0]=="P值")
base=[rank_audit(k.rstrip("b"),v) for k,v in zip(stats[2:],ps[2:])]
assert len(base)==2 and all(r["normal_matches_to_3dp"] for r in base)
# 自由度1 Pearson卡方的右尾等于正态统计量平方的对应尾概率。
sex_obs=[8,12,6,14]
chi=sum((a-e)**2/e for a,e in zip(sex_obs,[7,13,7,13]))
sexp=math.erfc(math.sqrt(chi/2))
assert round(chi,3)==.440 and round(sexp,3)==.507
pearson={}
for c in g["correlations"]:
    r=float(c["r_print"]); n=g["n_arm"]
    t=r*math.sqrt((n-2)/(1-r*r))
    pv=student_even_df(t,n-2)
    rr=interval(c["r_print"]); pl,ph=interval(c["p_print"])
    pv_range=[student_even_df(z*math.sqrt((n-2)/(1-z*z)),n-2) for z in rr]
    assert max(min(pv_range),pl)<=min(max(pv_range),ph)
    pearson[c["region"]]={"n_if_complete":n,"r_as_printed":c["r_print"],"p":round(pv,10),
                         "p_range":sorted(round(v,10) for v in pv_range)}
reg=x["who9940"]
xu=x["xu2026"]
assert g["registration"]==xu["registration"] and g["ethics"]==xu["ethics"]
assert [a-b-c for a,b,c in zip(xu["randomized"],xu["lost_to_followup"],xu["unusable_mri"])]==xu["per_protocol_n"]==[29,23]
assert xu["healthy_baseline_n"]==28
assert x["wang2022"]["registration"]!=xu["registration"]
print(json.dumps({"registration_trajectories":{"guo_publication":{"registration":g["registration"],
                 "n_arm":g["n_arm"],"followup_weeks":g["followup_weeks"]},
                 "who_public_copy":reg,"xu_publication":xu,"wang_different_trial":x["wang2022"]},
                  "df_cap_for_two_independent_groups":nu,
                  "xu_n29_correlation_power":power_for_r(xu["study_reported_correlation_mde"],xu["study_reported_correlation_n"]),
                  "guo_table2":a,"guo_table1_two_continuous":base,
                  "guo_pearson_controls":pearson,
                  "guo_table1_sex_chi_square_control":{"n":40,"chi2":round(chi,10),"p":round(sexp,10)},
                  "guo_frontal_region":{"table3":[q for q in g["brain_peak_table"] if "BA10" in q][0],
                    "abstract_and_results":g["frontal_label_in_text"],"figure2a":g["frontal_label_in_figure2a"]}},
                 indent=2,ensure_ascii=False))
