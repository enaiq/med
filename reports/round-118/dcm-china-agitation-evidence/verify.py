#!/usr/bin/env python3
"""Recompute arithmetic from the transcribed public aggregates in inputs.json."""
import json
import math
from decimal import Decimal
from pathlib import Path

d = json.loads(Path(__file__).with_name("inputs.json").read_text())
rnd = lambda x: round(x, 9)

def band(s):
    x = Decimal(s)
    h = Decimal(5).scaleb(x.as_tuple().exponent - 1)
    return float(x-h), float(x+h)

def intersect(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1])

def t_p(t,df):
    """Two-sided Student law; t=√df tan(u), then Simpson quadrature."""
    a = math.atan(abs(t)/math.sqrt(df))
    n = 2048
    h = (math.pi/2-a)/n
    acc = math.cos(a)**(df-1)
    for j in range(1,n):
        acc += (4 if j%2 else 2)*math.cos(a+j*h)**(df-1)
    return 2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))*h*acc/(3*math.sqrt(math.pi))

def pooled_se(s1,s2,n1,n2):
    return math.sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)*(1/n1+1/n2))

def row(r,n1,n2):
    name,m1,s1,m2,s2,t,p = r
    df=n1+n2-2
    delta=abs(float(m1)-float(m2))
    m1l,m1h=band(m1);m2l,m2h=band(m2)
    s1l,s1h=band(s1);s2l,s2h=band(s2)
    tprint=sorted(map(abs,band(t)))
    tcalc=[max(0,m1l-m2h,m2l-m1h)/pooled_se(s1h,s2h,n1,n2),max(m1h-m2l,m2h-m1l)/pooled_se(s1l,s2l,n1,n2)]
    common=[max(tcalc[0],tprint[0]),min(tcalc[1],tprint[1])]
    pt=[t_p(tprint[1],df),t_p(tprint[0],df)]
    ti=delta/pooled_se(float(s1),float(s2),n1,n2)
    compat=common[0]<=common[1] and intersect([t_p(common[1],df),t_p(common[0],df)],band(p))
    return {"name":name,"t_at_printed_m_sd":rnd(ti),"p_at_printed_m_sd":rnd(t_p(ti,df)),
            "abs_t_allowed_by_m_sd":list(map(rnd,tcalc)),"p_if_t_printed_centre_df":rnd(t_p(float(t),df)),
            "t_and_p_compatible":intersect(pt,band(p)),"m_sd_t_p_jointly_compatible":compat}

def mean_sums(mean,n):
    a,b=band(mean)
    return [s for s in range(math.ceil(a*n-1e-10),math.floor(b*n+1e-10)+1)]

def fixed_random(rows):
    # Columns: name, treatment mean, SD, n, usual mean, SD, n.
    a=[(r[1]-r[4],r[2]**2/r[3]+r[5]**2/r[6]) for r in rows]
    w=[1/v for x,v in a]
    W=sum(w); m=sum(x*z for (x,v),z in zip(a,w))/W
    Q=sum(z*(x-m)**2 for (x,v),z in zip(a,w))
    den=W-sum(z*z for z in w)/W
    tau=max(0,(Q-len(rows)+1)/den) if den else 0
    def pool(t):
        w=[1/(v+t) for x,v in a]; W=sum(w)
        m=sum(x*z for (x,v),z in zip(a,w))/W
        se=1/math.sqrt(W); z=abs(m)/se
        return {"md":rnd(m),"ci":[rnd(m-1.95996398454*se),rnd(m+1.95996398454*se)],
                "normal_p":float(format(math.erfc(z/math.sqrt(2)),".10g")),"weight_pct":[rnd(100*x/W) for x in w]}
    return {"arms":[sum(r[3] for r in rows),sum(r[6] for r in rows)],"Q":rnd(Q),
            "i2_pct":rnd(100*max(0,(Q-len(rows)+1)/Q)) if Q else 0,
            "tau2_DL":rnd(tau),"fixed":pool(0),"random_DL":pool(tau)}

D=d["doll"]; N=D["cohort_n"]
t1=[row(r,N,N) for r in D["table1"]]
t3=[row(r,*D["table3_arm_n"]) for r in D["table3"]]
for r,out in zip(D["table1"],t1):
    t=sorted(map(abs,band(r[-2]))); printed=band(r[-1])
    out["paired_t_p_compatible_df18"]=intersect([t_p(t[1],N-1),t_p(t[0],N-1)],printed)
    out["paired_p_at_printed_t_df18"]=rnd(t_p(float(r[-2]),N-1))
    out["equal_n_integer_score_sums"]={str(n):[mean_sums(r[1],n),mean_sums(r[3],n)] for n in (N,N-1)}
epi=d["epic"]; misses=[]
for sample,rows in epi["missing_in_control_intervention_total"].items():
    for label,(a,b,c) in zip(epi["labels"],rows):
        if a+b != c: misses.append({"sample":sample,"row":label,"arms":[a,b],"paper":c,"additive":a+b})
nall=sum(len(rows) for rows in epi["missing_in_control_intervention_total"].values())
m=d["meta"]; mt=sum(r[1] for r in m["table1"]);mc=sum(r[2] for r in m["table1"])
before=sum(t1[i]["equal_n_integer_score_sums"][str(N)][0][0] for i in range(2,6))
after_known=sum(t1[i]["equal_n_integer_score_sums"][str(N)][1][0] for i in (2,4,5))
after_total=t1[1]["equal_n_integer_score_sums"][str(N)][1][0]
out={"meta":{"table1_summed_total_arms":[mt+mc,mt,mc],
             "printed_total_arms":m["reported_total"],
             "cmai_prose_references":[m["cmai_text"]["studies"],len(m["cmai_text"]["reference_labels"])],
             "absolute_primary_point_differences":{k:str(abs(Decimal(v["section34"][0])-Decimal(v["abstract"][0]))) for k,v in m["estimates"].items()},
             "zero_in_reported_intervals":{k:{b:float(a[1])<=0<=float(a[2]) for b,a in v.items()} for k,v in m["estimates"].items()},
             "duplicate_bibliography_pairs":m["duplicate_reference_pairs"],
             "forests":{k:fixed_random(r) for k,r in m.get("forests",{}).items()}},
     "doll":{"table1":t1,"table3":t3,
             "cmai_additivity":{"before_subscores_and_total":[before,t1[1]["equal_n_integer_score_sums"][str(N)][0][0]],
                                "after_total_and_three_subscores":[after_total,after_known],
                                "implied_after_verbal_aggressive_sum":after_total-after_known,
                                "implied_after_verbal_aggressive_mean":rnd((after_total-after_known)/N)}},
     "epic":{"matching_missing_entries":nall-len(misses),"all_entries":nall,"discrepancies":misses,
             "primary_arm_sum":sum(epi["primary_arms"]),
             "closed_survivors_in_cross_section":epi["primary_n"]-epi["newcomers_n"],
             "observed_closed_primary":epi["initial_n"]-sum(epi["missing_in_control_intervention_total"]["closed_month16"][0][:2])},
     "cadres":{"sum_randomized":sum(n for _,n in d["cadres"]["arms"]),
               "intervention_control_used_by_meta_table1":m["table1"][1][1:]}}
def sd_range_bound(n,mean,lower,upper):
    return math.sqrt(n/(n-1)*(mean-lower)*(upper-mean))

out["cadres"]["se_fingerprint"]={}
for source,fig in zip(d["cadres"]["trial_table2_post_adjusted"],("fig4_cmai","fig6_qualid")):
    o,m1,se1,m2,se2,lo,hi=source
    r=next(r for r in m["forests"][fig] if "CADRES" in r[0])
    data=[]
    for mean,se,n,shown in ((m1,se1,r[3],r[2]),(m2,se2,r[6],r[5])):
        sd=se*math.sqrt(n)
        # Widen the range to accommodate the publication precision for the mean.
        candidates=[sd_range_bound(n,x,lo,hi) for x in (mean-.05,mean+.05)]
        if mean-.05<=(lo+hi)/2<=mean+.05: candidates.append(sd_range_bound(n,(lo+hi)/2,lo,hi))
        data.append({"mean":mean,"n":n,"source_adjusted_se":se,"forest_sd":shown,
                     "se_times_sqrt_n":rnd(sd),"forest_sd_div_sqrt_n":rnd(shown/math.sqrt(n)),
                     "widest_possible_raw_sd":rnd(max(candidates)),
                     "inside_source_SE_rounding":abs(shown/math.sqrt(n)-se)<=.05,
                     "forest_sd_exceeds_raw_bound":shown-.05>max(candidates)})
    out["cadres"]["se_fingerprint"][o]=data
out["meta"]["retained_rows_sensitivity"]={}
for key,needle,model in (("fig5_cmai","Xu","fixed"),("fig7_qualid","Ying","fixed"),("fig8_painad","Ying","fixed")):
    group=m["forests"][key]
    out["meta"]["retained_rows_sensitivity"][key]=fixed_random([r for r in group if needle not in r[0]])[model]
nam=m["namaste_cmai_week4"]
out["meta"]["namaste_cmai_week4_observed"]=[n-z for n,z in zip(nam["available_before_endpoint"],nam["missing"])]
r3=D["table3"][1]
out["doll"]["p_if_baseline_table3_decimal_candidate_is_0p673_df17"]=rnd(t_p(.673,17))
out["meta"]["forest_presence"]={k:{"cadres_n_rows":sum("CADRES" in x[0] for x in rows),
                                  "ying_n_rows":sum("Ying" in x[0] for x in rows)} for k,rows in m["forests"].items()}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
