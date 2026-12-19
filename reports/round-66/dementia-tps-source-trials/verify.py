#!/usr/bin/env python3
"""R66: 明示自由度的方差检验和跨表分母，可独立复算。"""
from pathlib import Path
import json,math
x=json.loads(Path(__file__).with_name("inputs.json").read_text())

def bf(a,b,x):
    vab=a+b
    a1=a+1
    a0=a-1
    c=1.0
    eps=1e-300
    d=1-vab*x/a1
    d=1/(d if abs(d)>eps else eps)
    h=d
    for i in range(1,501):
        m=2*i
        step=i*(b-i)*x/((a0+m)*(a+m))
        d=1+step*d;c=1+step/c
        d=1/(d if abs(d)>eps else eps)
        c=c if abs(c)>eps else eps
        h*=d*c
        step=-(a+i)*(vab+i)*x/((a+m)*(a1+m))
        d=1+step*d;c=1+step/c
        d=1/(d if abs(d)>eps else eps)
        c=c if abs(c)>eps else eps
        change=d*c; h*=change
        if abs(change-1)<2e-14:return h
    raise Exception("beta continued fraction did not converge")

def ib(a,b,x):
    assert 0<x<1
    p=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):return p*bf(a,b,x)/a
    return 1-p*bf(b,a,1-x)/b

def fsurv(f,df1,df2):
    return ib(df2/2,df1/2,df2/(df2+df1*f))

def compatible(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1])

f=x["fong"]
audit=[]
for q in f["anova"]:
    y=float(q["F"]);p=float(q["P"]);df1,df2=q["df"]
    p0=fsurv(y,df1,df2)
    a=[fsurv(y+.005,df1,df2),fsurv(y-.005,df1,df2)]
    b=[p-.0005,p+.0005]
    audit.append({"measure":q["measure"],"printed_F_P":[y,p],"df":[df1,df2],
                  "theoretical_P":round(p0,9),"P_allowed_by_rounding_F":list(map(lambda z:round(z,9),a)),
                  "printed_P_rounding_interval":b,"compatible":compatible(a,b)})
target=next(k for k in audit if k["measure"]=="TMT interference")
assert len(audit)==10 and [k["measure"] for k in audit if not k["compatible"]]==["TMT interference"]
assert target["theoretical_P"] > .67
low,high=1/3,1
for _ in range(60):
    ep=(low+high)/2
    if fsurv(.51,3*ep,54*ep) < .487: low=ep
    else: high=ep
eps=(low+high)/2
m=x["matt"]
cnt=sum(m["printed_MMSE_counts"]);n=m["ITT"]
assert all(a[1]<b[0] or b[1]<a[0] for i,a in enumerate(m["printed_MMSE_bins"]) for b in m["printed_MMSE_bins"][i+1:])
assert cnt==62 and sum(m["diagnosis_counts"])==sum(m["randomized_by_sequence"])==sum(m["BDI_category_counts"])==n==60
means=[float(a[0]) for a in m["mean_age_by_sequence"]];sds=[float(a[1]) for a in m["mean_age_by_sequence"]]
sizes=m["randomized_by_sequence"];mu=sum(z*k for z,k in zip(means,sizes))/n
s=math.sqrt(sum((k-1)*sd**2+k*(m1-mu)**2 for k,m1,sd in zip(sizes,means,sds))/(n-1))
assert [round(mu,2),round(s,2)]==list(map(float,m["mean_age_all"]))
ms=m["MMSE_supplement2_eTable1"]
u,v=[list(map(float, a)) for a in ms["by_sequence"]]
# Equal nominal n=30 each, stop at the limits allowed by the printed rounding.
def sd_mm(sd1,sd2,mud):
    return math.sqrt((29*sd1*sd1+29*sd2*sd2+15*mud*mud)/59)
z=u[0]-v[0]
ss=[sd_mm(u[1]-.005,v[1]-.005,z-.01),sd_mm(u[1]+.005,v[1]+.005,z+.01)]
assert compatible(ss,[3.145,3.155]) and not compatible(ss,[3.525,3.535])
cts=m["cts_mean_by_condition_visits"];rg=x["registration_Vienna"]
start=rg["study_start"]["date"]
print(json.dumps({
  "fong_all_repeated_ANOVAs":audit,
  "fong_negative_statistics_in_chi_square_column":[d for d in f["baseline_labels"] if d["label_as_printed"].startswith("-")],
  "fong_TMT_if_fractional_df_adjustment_condition":{"F_at_df1_df18_p":round(fsurv(.51,1,18),9),"label_tested":[3,54],
       "conditional_epsilon_for_p_equal_point_487":round(eps,8),"implied_df":[round(3*eps,8),round(54*eps,8)]},
  "fong_gender_even_ignoring_sign_p_at_df1":round(math.erfc(math.sqrt(.52/2)),9),
  "matt_MMSE_printed_count_total":cnt,"matt_ITT_n":n,
  "matt_excess_subgroup_counts":cnt-n,
  "matt_MMSE_recomputed_SD_interval_from_two_nominal_n30_arms":ss,
  "matt_MMSE_SD_body_and_supplement":[m["MMSE_body_overall"][1],ms["overall"][1]],
  "matt_diagnosis_and_randomization_counts_positive_control":m["diagnosis_counts"]+m["randomized_by_sequence"],
  "matt_age_moments_positive_control":{"mean":round(mu,8),"sample_SD":round(s,8)},
  "matt_conditions_registered_cognition_and_change_from_table1":{
      "primary":rg["primary"],"real_3month_from_own_baseline":round(cts["real"][-1]-cts["real"][0],8),
      "sham_3month_from_own_baseline":round(cts["sham"][-1]-cts["sham"][0],8),
      "printed_primary_omnibus_P":m["primary_P_condition_visit"],
      "post_hoc_younger_subgroup_P":m["age_subgroup_post_hoc_P"]},
  "Vienna_registry_start_public_dates":[start,rg["first_public"],rg["last_public"]],
  "distinct_CUHK_registration":x["registration_CUHK"]},ensure_ascii=False,indent=2))
