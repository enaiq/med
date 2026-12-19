#!/usr/bin/env python3
"""可复算全部表格互锁，用标准库；证据只含发表汇总。"""
from decimal import Decimal as D
from itertools import combinations
from pathlib import Path
import json

x=json.loads(Path(__file__).with_name("inputs.json").read_text())

def rng(s):
    v=D(s); e=D("0.5")*D(10)**v.as_tuple().exponent
    return v-e,v+e

def intersect(p,q):
    return max(p[0],q[0])<=min(p[1],q[1])

def fmt(x):
    return [round(float(z),8) for z in x]

def weights(n1,m1,n2,m2):
    return tuple((n1*q+n2*t)/(n1+n2) for q,t in zip(rng(m1),rng(m2)))

def diff(left,right):
    l,h=rng(left); j,k=rng(right)
    return l-k,h-j

def pooled_sd(n1,m1,s1,n2,m2,s2):
    n=n1+n2
    a,b=rng(s1);c,d=rng(s2);lo,hi=diff(m1,m2)
    # 允许所有显示值独立移动到舍入区间的最有利端点。
    dl=min(abs(lo),abs(hi)) if lo*hi>0 else D(0)
    dh=max(abs(lo),abs(hi))
    def f(ss1,ss2,dm):
        return (((n1-1)*ss1**2+(n2-1)*ss2**2+D(n1*n2)/n*dm**2)/(n-1)).sqrt()
    return f(max(D(0),a),max(D(0),c),dl), f(b,d,dh)

# 同一次PET、同一ROI，表4两年龄层重建表3均值。
loz=[]
for roi, by_time in x["lozano_table3_all"].items():
    for t, arms in by_time.items():
        r=x["lozano_table4_strata"][roi][t]
        for arm in ("off","on"):
            yn,ym,ys=r["y_"+arm]; on,om,os=r["o_"+arm]
            interval=weights(yn,ym,on,om)
            pr=arms[arm][0]; pp=rng(pr)
            loz.append({"region":roi,"months":int(t),"arm":arm,"n":yn+on,
                        "pooled_printed_centers":round(float((D(ym)*yn+D(om)*on)/(yn+on)),8),
                        "possible_pooled_mean":fmt(interval),"all_mean_as_printed":float(pr),
                        "possible_all_mean":fmt(pp),"compatible":intersect(interval,pp),
                        "minimum_disjoint_gap":round(float(max(D(0),pp[0]-interval[1],interval[0]-pp[1])),8)})
assert len(loz)==28
assert [(r["region"],r["months"],r["arm"]) for r in loz if not r["compatible"]] == [
       ("Parietal Association Cortex",6,"off"),("Parietal Association Cortex",6,"on")]

# 四个统计字段、两组样本量和月份的完整同值指纹。
dup=[]
for t in ("6","12"):
    for a,b in combinations(x["lozano_table4_strata"],2):
        r=x["lozano_table4_strata"][a][t]; s=x["lozano_table4_strata"][b][t]
        if (r["o_off"],r["o_on"])==(s["o_off"],s["o_on"]):
            dup.append({"months":t,"regions":[a,b],"older_OFF_ON":[r["o_off"],r["o_on"]],"p":[r["o_p"],s["o_p"]]})
assert len(dup)==1 and dup[0]["p"]==["0.55","0.02"]
off_ranges={m:fmt((min(-D(r[m]["off"][0]) for r in x["lozano_table3_all"].values()),
                 max(-D(r[m]["off"][0]) for r in x["lozano_table3_all"].values()))) for m in ("6","12")}
assert off_ranges=={"6":[9.4,12.0],"12":[1.2,5.0]}
p3=x["xu_table3_paired_followup"];p4=x["xu_table4_arm_followup"];p5=x["xu_table5_arm_deltas"]
mo=["1","3","6","9","12"]
n={"NBM":6,"f":14}
cross=[]; pooled=[]; delta=[]; contrast=[]
for measure,z in p3.items():
    for i,m in enumerate(["0",*mo]):
        def zstat(a):
            return z[a]["base"] if m=="0" else z[a]["followup"][m][0]
        for a in ("NBM","f"):
            t3=zstat(a);t4=p4[measure][a][i]
            for i2,what in enumerate(("mean","SD")):
                if t3[i2]!=t4[i2]:
                    cross.append([measure,a,int(m),what,t3[i2],t4[i2]])
        for tab in (3,4):
            gg=[zstat(a) if tab==3 else p4[measure][a][i] for a in ("NBM","f")]
            mm=[v[0] for v in gg]; ss=[v[1] for v in gg]
            oo=zstat("all"); ww=weights(6,mm[0],14,mm[1])
            sd=pooled_sd(6,mm[0],ss[0],14,mm[1],ss[1])
            if not intersect(rng(oo[0]),ww) or not intersect(rng(oo[1]),sd):
                pooled.append({"arm_table":tab,"measure":measure,"month":int(m),"all_printed_mean_sd":oo,
                               "compatible_mean":intersect(rng(oo[0]),ww),"compatible_sample_SD":intersect(rng(oo[1]),sd),
                               "allowed_mean":fmt(ww),"allowed_sample_SD":fmt(sd)})
    for m in mo:
        b=p5[measure][m]
        if b["f_minus_NBM"]=="NA":
            continue
        dc=diff(b["f"][0],b["NBM"][0])
        if not intersect(dc,rng(b["f_minus_NBM"])):
            contrast.append([measure,int(m),fmt(dc),b["f_minus_NBM"]])
        for ti,which in ((3,p3),(4,p4)):
            for a in ("NBM","f"):
                if ti==3:
                    base=z[a]["base"][0]; post=z[a]["followup"][m][0][0]
                else:
                    base=p4[measure][a][0][0]; post=p4[measure][a][mo.index(m)+1][0]
                iv=diff(post,base)
                if not intersect(iv,rng(b[a][0])):
                    delta.append([ti,measure,a,int(m),base,post,b[a][0],fmt(iv)])
assert len(cross)==3
assert [c[:2] for c in contrast]==[["MMSE",3]]
assert all((t,"MMSE","f",3) in [tuple(k[:4]) for k in delta] for t in [3,4])
repro_positive={}
for tab in (3,4):
    if tab==3: a=p3["PSQI"]["NBM"]["followup"]["3"][0];b=p3["PSQI"]["f"]["followup"]["3"][0]
    else: a=p4["PSQI"]["NBM"][2];b=p4["PSQI"]["f"][2]
    repro_positive[tab]=fmt(pooled_sd(6,a[0],a[1],14,b[0],b[1]))
t2=x["xu_sex"];ad=[a+b for a,b in zip(t2["table2_f"],t2["table2_NBM"])]
assert ad==t2["table2_total"] and ad!=t2["abstract"]
p_after={s:{m:v[1] for m,v in p3[s]["all"]["followup"].items() if int(m)>=6 and D(v[1])<D(".05")}
         for s in ("MMSE","MoCA","ADAS‐cog")}
print(json.dumps({"lozano_table3_reconstruction":loz,"lozano_identical_older_stats":dup,
 "lozano_off_PET_decrease_percentage_ranges_by_month":off_ranges,
 "xu_abstract_sex_counts":t2["abstract"],"xu_recomputed_sex_counts":ad,
 "xu_table3_vs_4_different_reported_fields":cross,
 "xu_NBM6_f14_pool_sensitivity_table_3_and_4":pooled,
 "xu_PSQI_month3_pooled_SD_by_arm_table":repro_positive,
 "xu_incompatible_nominal_arm_changes":delta,"xu_table5_own_between_arm_display_contrast":contrast,
 "xu_whole_cohort_nominal_p_lt_0p05_at_or_after_6_months":p_after,
 "registry_outcomes":x["registry_outcomes"]},ensure_ascii=False,indent=2))
