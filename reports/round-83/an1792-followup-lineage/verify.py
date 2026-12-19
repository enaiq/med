"""Audit published aggregate data and reconstruct the illustrated unadjusted Cox fit."""
from datetime import date
from itertools import product
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent
d=json.loads((ROOT/"inputs.json").read_bytes())
h=d["Holmes"]

def wald_feasible(s):
    values = [float(v) for v in s]
    eps = [.5*10**-len(v.split(".")[1]) for v in s]
    h,l,u=values
    e,f,g=eps
    lo=math.sqrt((l-f)*(u-g));hi=math.sqrt((l+f)*(u+g))
    fits=lo < h+e and hi > h-e
    return {"printed_center":round(math.sqrt(l*u),5),"compatible_with_log_symmetric_Wald_and_print_rounding":fits,
            "upper_range_implied_by_printed_HR_and_lower":[round((h-e)**2/(l+f),5),round((h+e)**2/(l-f),5)]}

def merged_steps(f):
    coords={}
    for i,k in enumerate(("curve_steps_active","curve_steps_placebo")):
        for x,n in f[k]:
            coords.setdefault(x,[0,0])[i]+=n
    return [(x,*n) for x,n in sorted(coords.items())]

def cox_at(b, steps, efron):
    ra,rp=h["randomized"]
    v=math.exp(b)
    score=info=ll=0.0
    for a,p in steps:
        n=a+p
        score+=a
        ll+=a*b
        for j in range(n):
            portion=(j/n) if efron else 0.0
            y=(ra-portion*a)*v
            z=rp-portion*p
            q=y/(y+z)
            score-=q
            info+=q*(1-q)
            ll-=math.log(y+z)
        ra-=a;rp-=p
    return score,info,ll

def fit(steps,method):
    b=0.
    for _ in range(30):
        score,I,LL=cox_at(b,steps,method=="Efron")
        delta=score/I
        b+=delta
        if abs(delta)<1e-14:
            break
    spec=cox_at(b,steps,method=="Efron")
    se=1/math.sqrt(spec[1])
    return {"HR":math.exp(b),"se":se,"lower":math.exp(b-1.95996398454*se),"upper":math.exp(b+1.95996398454*se),
            "two_sided_Wald_p":math.erfc(abs(b/se)/math.sqrt(2))}

def cox_sensitivity(f, events):
    groups=[]
    i=0
    while i<len(events):
        x,a,p=events[i]
        if (i+1<len(events) and events[i+1][0]-x <= f["max_cross_curve_order_sensitivity_pt"] and
            ((a and events[i+1][2]) or (p and events[i+1][1]))):
            a+=events[i+1][1]; p+=events[i+1][2]
            i+=1
        if a and p:
            # Treat close graphical steps as ties, or split by every possible ordinal placement.
            opts=[[(a,p)]]
            for j in range(a+1):
                opts.append(([(j,0)] if j else [])+[(0,p)]+ ([(a-j,0)] if a-j else []))
            groups.append(opts)
        else:
            groups.append([[(a,p)]])
        i+=1
    q=[]
    for parts in product(*groups):
        seq=[v for g in parts for v in g]
        for tie in ("Breslow","Efron"):
            q.append(fit(seq,tie))
        q.append(fit([n for a,p in seq for n in [(1,0)]*a+[(0,1)]*p],"Breslow"))
    return {"close_order_n_models":len(q),"ranges":{k:[min(m[k] for m in q),max(m[k] for m in q)] for k in q[0]}}

f=h["figure_4"]
events=merged_steps(f)
assert [sum(z[j] for z in events) for j in (1,2)]==h["deaths_total"]
read=[]
for m,at,pt in f["positive_control_at_risk"]:
    x=f["axes"]["x_origin_pt" if m==0 else f"x_pt_for_month_{m}"]
    rr=[h["randomized"][j]-sum(k[j+1] for k in events if k[0]<x) for j in (0,1)]
    assert rr==[at,pt],(m,rr,at,pt)
    read.append([m,*rr])
steps=[(a,p) for _,a,p in events]
same_fit={m:fit(steps,m) for m in ("Efron","Breslow")}
rr=cox_sensitivity(f,events)
assert rr["ranges"]["upper"][1]<2.10
assert rr["ranges"]["HR"][0]<.93<rr["ranges"]["HR"][1]
checks={name:wald_feasible(vals) for name,*vals in h["intervals"]}
assert sorted(r for r,w in checks.items() if not w["compatible_with_log_symmetric_Wald_and_print_rounding"])==[
    "table 2 severe dementia group B","unadjusted death"
]
v=d["Vellas"]
assert sum(v["follow_up_entered"])==159
assert v["follow_up_low_or_nonresponders"]+v["treated_responders"][1]==v["follow_up_entered"][0]
vv=[float(x) for x in v["follow_up_responders_control_DAD_changes"]]
assert all(k<0 for k in vv)
dead=h["deaths_total"]
assert [a+b for a,b in zip(h["deaths_before_planned_extension"],h["deaths_during_extension_period"])]==dead
f2=d["Phase_II"]
assert sum(f2["Orgogozo_2003_arm_counts"])==sum(f2["Gilman_2005_arm_counts"])==372
obs_days=(date.fromisoformat(h["administrative_cutoff"])-date.fromisoformat(h["first_enrolment_month"]+"-01")).days
out={
 "figure_4":{"event_counts":dead,"risk_positive_controls":read,"right_tail_no_early_censor_fit":same_fit,
             "order_and_ties_sensitivity":rr,"approximate_observed_KM_terminal_survival":[(n-k)/n for n,k in zip(h["randomized"],dead)],
             "outer_observed_followup_window_days":obs_days,"outer_observed_followup_window_calendar_months":77},
 "printed_Cox_intervals":checks,
 "extension":{"participated":sum(v["follow_up_entered"]),"DAD_n":v["follow_up_responders_control_DAD_n"],
     "DAD_changes":v["follow_up_responders_control_DAD_changes"],"DAD_relative_less_decline_pct":100*(1-vv[0]/vv[1]),
     "DAD_unadjusted_difference_of_reported_changes":round(vv[0]-vv[1],2)},
 "phase_II_reported_safety":{"2003_exposed_over_two_arms":f2["Orgogozo_2003_arm_counts"],
 "2005_trial_report_over_two_arms":f2["Gilman_2005_arm_counts"],
 "18_over_298_pct":100*18/298,"18_over_300_pct":100*18/300,"18_over_372_pct":100*18/372}}
print(json.dumps(out,indent=2,ensure_ascii=False))
