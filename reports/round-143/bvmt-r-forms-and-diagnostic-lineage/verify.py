#!/usr/bin/env python3
"""Reproduce BVMT-R/HVLT published-aggregate checks. No network, Python stdlib."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
import math

def f(x):
    return F(str(x))

def interval(x,d):
    h=F(1,2*10**d)
    return f(x)-h,f(x)+h

def ok(v,x,d):
    a,b=interval(x,d)
    return a<=v<=b

def out(v):
    return round(float(v),10)

def rate(v,n):
    a,b=interval(v,3)
    return list(range(max(0,math.ceil(n*a)),min(n,math.floor(n*b))+1))

def source_moment_candidates(mu,sd,n,ddof,L):
    mlo,mhi=interval(mu,2)
    slo,shi=interval(sd,2)
    for s in range(max(0,math.ceil(n*mlo)),min(n*L,math.floor(n*mhi))+1):
        qmin=F(s*s,n)+(n-ddof)*slo*slo
        qmax=F(s*s,n)+(n-ddof)*shi*shi
        z=[q for q in range(math.ceil(qmin),min(L*s,math.floor(qmax))+1) if (q-s)%2==0]
        yield s,qmin,qmax,z

def marginal_count(n,s,q,L):
    # Reflect scores about range midpoint for speed; counts of score multisets
    # only. No ordering, allocations, or candidate score multisets are emitted.
    if 2*s>n*L:
        s,q=n*L-s,q-2*L*s+n*L*L
    @lru_cache(None)
    def C(n,s,q,L):
        if n==0:
            return int(s==0 and q==0)
        if L<0 or min(s,q)<0 or s>n*L or q>L*s or s*s>n*q:
            return 0
        if L==0:
            return int(s==q==0)
        return sum(C(n-m,s-m*L,q-m*L*L,L-1) for m in range(min(n,s//L,q//(L*L))+1))
    return C(n,s,q,L)

def moments(mu,sd,n,ddof,L):
    ans=[]
    for s,_,_,Q in source_moment_candidates(mu,sd,n,ddof,L):
        for q in Q:
            ways=marginal_count(n,s,q,L)
            if ways:
                ans.append([s,q,ways])
    return ans

def f_tail(stat,df1=5,df2=114):
    # Right tail I_x(df2/2, df1/2); finite Simpson on [0,x].
    a,b=df2/2,df1/2
    x=df2/(df2+df1*stat)
    N=4096
    h=x/N
    def data(i):
        t=i*h
        return t**(a-1)*(1-t)**(b-1)
    return (data(0)+data(N)+sum((4 if i%2 else 2)*data(i) for i in range(1,N)))*h/3*math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b))

def chisq5(stat):
    v=stat/2
    return math.erfc(math.sqrt(v))+2/math.sqrt(math.pi)*math.sqrt(v)*math.exp(-v)*(1+2*v/3)

def ordinary_f_with_outer_box(m_sd,n):
    m=[f(x[0]) for x in m_sd]
    sd=[f(x[1]) for x in m_sd]
    g=len(m)
    H=F(1,200)
    def between(v):
        center=sum(v)/g
        return n*sum((x-center)**2 for x in v)/(g-1)
    def within(v):
        return sum(x*x for x in v)/g
    low=n*sum(max(F(0),abs(m[i]-m[j])-2*H)**2 for i in range(g) for j in range(i+1,g))/(g*(g-1))
    high=max(between([x+h for x,h in zip(m,offset)]) for offset in product([-H,H],repeat=g))
    return [between(m)/within(sd),low/within([s+H for s in sd]),high/within([s-H for s in sd])]

def verify_cai(c):
    n=c["sample_all_versions"]
    bv=c["table9"]["BVMT"]
    tests={}
    for nm,i,j in [("BVMT_Form1_Delay",0,4),("BVMT_Form6_Trial3",5,2),("HVLT_Form4_Trial1",3,0)]:
        x,y=c["table9"][nm.split("_")[0]][i][j]
        L=c["measure_limits"][j]
        z={}
        for k in range(2,n+1):
            d={}
            for ddof in (1,0):
                S=list(source_moment_candidates(x,y,k,ddof,L))
                if not S:
                    continue
                d[str(ddof)]=[{"S":s,"Q_rounding_interval":[out(lo),out(hi)],"parity_ok_q":Q,"bounded_marginal_count":sum(marginal_count(k,s,q,L) for q in Q)} for s,lo,hi,Q in S]
            if d:
                z[str(k)]=d
        assert not any(r["bounded_marginal_count"] for d in z.values() for a in d.values() for r in a)
        tests[nm]=z
    sub=[]
    compat=0
    for i,row in enumerate(bv):
        for j,(x,y) in enumerate(row):
            if moments(x,y,n,1,c["measure_limits"][j]):
                compat+=1
            else: sub.append([i+1,j+1])
    assert compat==28 and sub==[[1,5],[6,3]]

    # Exact moment + number compatible marginal multisets; data not reconstructed.
    repeats={}
    for nm,ix in [("Form2_Trial3",[1,2]),("Form2_Delay",[1,4]),("Form3_Trial3",[2,2]),("Form3_Delay",[2,4]),("Form5_Trial3",[4,2]),("Form5_Delay",[4,4])]:
        i,j=ix
        repeats[nm]=moments(*bv[i][j],n,1,12)
    assert repeats["Form2_Trial3"]==repeats["Form2_Delay"]==repeats["Form5_Trial3"]==repeats["Form5_Delay"]==[[228,2640,3]]
    assert repeats["Form3_Trial3"]==repeats["Form3_Delay"]==[[230,2708,1]]

    gaps={a:[out(f(row[3][0])-sum(f(x[0]) for x in row[:3])) for row in rows] for a,rows in c["table9"].items()}
    assert gaps["HVLT"]==[-.1,0.,0.,0.,0.,0.] and not any(gaps["BVMT"])
    demog={}
    for nm,printed in [("age",c["table1"]["printed"][0]),("ed",c["table1"]["printed"][1])]:
        F0,lo,hi=ordinary_f_with_outer_box(c["table1"][nm],c["n_single_each"])
        demog[nm]={"printed_F_P":printed,"F_point_and_conservative_range":[out(v) for v in (F0,lo,hi)],
                   "ordinary_F_tail_p_point_and_range":[out(v) for v in (f_tail(float(F0)),f_tail(float(hi)),f_tail(float(lo)))]}
    assert demog["age"]["F_point_and_conservative_range"][1]<.570<demog["age"]["F_point_and_conservative_range"][2]
    assert demog["ed"]["F_point_and_conservative_range"][1]>1.9325
    genders=[c["table1"]["men"],c["table1"]["women"]]
    chi=sum((f(x)-F(sum(g),6))**2/F(sum(g),6) for g in genders for x in g)
    demog["gender_Pearson_chi_P"]=[out(chi),out(chisq5(float(chi)))]
    assert ok(chi,3.070,3) and ok(chisq5(float(chi)),.689,3)
    pooled=[]
    for (x,y),all_mean in zip(c["table2_means"],c["table7_pooled_means"]):
        S=[]
        for a,k in zip([x,y],c["table2_female_male_n"]):
            lo,hi=interval(a,2);S.append(list(range(math.ceil(k*lo),math.floor(k*hi)+1)))
        assert all(len(k)==1 for k in S)
        combo=F(S[0][0]+S[1][0],c["sample_single_version"])
        assert ok(combo,all_mean,2)
        pooled.append([S[0][0],S[1][0],out(combo),all_mean])
    control_F=[out(f_tail(a)) for a,b in c["table8_F_P"]]
    control_chi=[out(chisq5(a)) for a,b in c["table10_Q_P"]]
    assert all(ok(a,b,3) for a,(_,b) in zip(control_F,c["table8_F_P"]))
    assert all(ok(a,b,3) for a,(_,b) in zip(control_chi,c["table10_Q_P"]))
    return {"table9_exact_BVMT_n20_sample_SD_compatible_count":compat,
            "table9_review_cells_any_denominator_2_through_20":tests,
            "repeated_cells_fixed_S_Q_marginal_count":repeats,
            "table9_printed_total_learning_minus_sum_of_trials":gaps,
            "table1_ANOVA_and_Pearson_from_public_summary":demog,
            "table2_to_table7_sum_female_male_pooled_mean_printed":pooled,
            "table8_F_P_control":control_F,"table10_chisquare_P_control":control_chi}

def verify_hammers(h):
    n,m,d=h["diagnostic_final_NC_MCI_AD"]
    positive=m+d
    mode={}
    for pr,nr in [[positive,n],h["methods_ROC_impaired_intact"]]:
        got=[[rate(x,[pr,nr][i%2]) for i,x in enumerate(row)] for row in h["table7_Se_Sp_LR_Se_Sp_RLS"]]
        mode[f"{pr}_{nr}"]={"compatible_cells":sum(bool(x) for row in got for x in row),"counts":got}
    assert mode["71_52"]["compatible_cells"]==24 and mode["72_51"]["compatible_cells"]==0
    tp,fp,fn,tn=h["table8_TP_FP_FN_TN"]
    point=[F(tp,tp+fn),F(tn,tn+fp),F(tp,tp+fp),F(tn,tn+fn),F(tp+tn,tp+tn+fp+fn)]
    match=[ok(p,x,3) for p,x in zip(point,h["table8_Se_Sp_PPV_NPV_acc"])]
    assert match==[True,False,True,True,True]
    roc={}
    for i,(rows,a) in enumerate(zip(mode["71_52"]["counts"],h["table4_AUC_LR_RLS"])):
        name=h["table7_metric_order"][i]
        roc[name]={}
        for j in range(2):
            y=F(rows[2*j][0],positive)+F(rows[2*j+1][0],n)-1
            bound=F(1,2)+y-y*y/2
            alo=interval(a[j],3)[0]
            roc[name][["LR","RLS"][j]]={"AUC_printed":a[j],"selected_J":out(y),
                                        "upper_AUC_if_selected_J_maximal":out(bound),
                                        "lower_bound_on_unknown_J_max":out(1-math.sqrt(2*(1-float(alo)))),
                                        "reported_AUC_exceeds_selected_J_bound":alo>bound}
    assert [x for x,v in roc.items() if v["RLS"]["reported_AUC_exceeds_selected_J_bound"]]==["BVMT-R","RBANS Aggregate"]
    assert not any(v["LR"]["reported_AUC_exceeds_selected_J_bound"] for v in roc.values())
    return {"Table7_two_denominator_routes":mode,
            "Table8_Se_Sp_PPV_NPV_Accuracy":list(map(out,point)),
            "Table8_rounds_to_printed":match,"selected_cut_vs_AUC_Youden_conditional":roc}

j=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
print(json.dumps({"Cai_2023":verify_cai(j["cai"]),"Hammers_2022":verify_hammers(j["hammers"])},indent=2,ensure_ascii=False,sort_keys=True))
