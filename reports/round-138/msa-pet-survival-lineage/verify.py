#!/usr/bin/env python3
"""Recalculate published MSA aggregates; no networking or individual records."""
from datetime import date
from fractions import Fraction as F
from itertools import product
from math import erfc, log, sqrt
from statistics import NormalDist
import json

# Kang 2024 supplementary Tables S2, S4. Each record is group mean, sample SD.
N=(21,8,19,6)
S4={
 "age":{"means":("67.7","62.8","60.5","67.5"),"sd":("6.8","10.1","8.9","12.0")},
 "onset_age":{"means":("63.8","60.1","55.8","65.2"),"sd":("8.9","10.4","9.5","12.7")},
 "disease_duration_years":{"means":("3.9","2.6","4.7","2.3"),"sd":("4.0","1.3","3.7","2.0")},
 "followup_years":{"means":("6.2","4.9","4.7","2.7"),"sd":("3.3","2.2","3.2","1.9")},
}
S2={
 "age":("64.0","9.1"),"onset_age":("60.6","10.2"),
 "disease_duration_years":("3.8","3.4"),"followup_years":("5.1","3.1"),
}
S4_MSA_P=(18,1,15,2)
S4_MSA_C=(3,7,4,4)
S4_MEN=(12,3,5,4)
S4_WOMEN=(9,5,14,2)
MAIN_TESTS={
 "cluster4_vs_1":{"values":("5.81","1.10","30.69","0.0001"),"location":"Kang body p2"},
 "cluster4_vs_2":{"values":("4.94","1.17","20.93","0.009"),"location":"Kang body p2"},
 "cluster":{"values":("2.00","1.33","3.01","0.001"),"location":"Additional File 1 Table S5"},
 "brainstem":{"values":("0.070","0.0083","0.63","0.018"),"location":"Additional File 1 Table S5"},
}
Z95=NormalDist().inv_cdf(0.975)

def rnd(s):
    """Closed outer interval containing all values rounding to printed s."""
    q=F(s)
    pp=len(s.split(".")[-1]) if "." in s else 0
    h=F(1,2*10**pp)
    return q-h,q+h

def average(values, weights=N):
    return sum(i*w for i,w in zip(values,weights))/sum(weights)

def between_ss(v):
    m=average(v)
    return sum(n*(x-m)**2 for n,x in zip(N,v))

def pooled_rows():
    out={}
    for key,inputs in S4.items():
        m0=tuple(map(F,inputs["means"]))
        s0=tuple(map(F,inputs["sd"]))
        mb=[rnd(u) for u in inputs["means"]]
        sb=[rnd(u) for u in inputs["sd"]]
        # Minimize convex between-group sum of squares over rounded-mean box.
        # At the minimum, x_i = clamp(mu, range_i) and mu = weighted mean of x.
        lwr,hgr=min(t[0] for t in mb),max(t[1] for t in mb)
        for _ in range(49):
            m=(lwr+hgr)/2
            if average([max(a,min(b,m)) for a,b in mb])>m:lwr=m
            else:hgr=m
        clamp=[max(a,min(b,(lwr+hgr)/2)) for a,b in mb]
        # Subtract <1e-12 squared units to keep a conservative outward bound after bisection.
        min_b=max(F(0),between_ss(clamp)-F(1,10**12))
        max_b=max(between_ss(v) for v in product(*mb))
        ww=lambda ls:sum((n-1)*s*s for n,s in zip(N,ls))
        a=tuple(map(float,(average([x[0] for x in mb]),average([x[1] for x in mb]))))
        v=(sqrt(float((min_b+ww([x[0] for x in sb]))/(sum(N)-1))),
           sqrt(float((max_b+ww([x[1] for x in sb]))/(sum(N)-1))))
        pm,ps=map(rnd,S2[key])
        out[key]={"S4":inputs,"pooled_mean":float(average(m0)),
                  "pooled_sample_sd":sqrt(float((between_ss(m0)+ww(s0))/(sum(N)-1))),
                  "pooled_mean_range_from_rounding":a,"pooled_sd_range_from_rounding":v,
                  "S2":S2[key],"S2_mean_range":list(map(float,pm)),"S2_sd_range":list(map(float,ps)),
                  "compatible_mean":max(a[0],float(pm[0]))<=min(a[1],float(pm[1])),
                  "compatible_sd":max(v[0],float(ps[0]))<=min(v[1],float(ps[1]))}
    return out

def wald_table():
    out={}
    for name,r in MAIN_TESTS.items():
        hr,lo,hi,p0=r["values"]
        b=abs(log(float(hr)))
        se=log(float(F(hi)/F(lo)))/(2*Z95)
        h,l,u,pr=[tuple(map(float,rnd(s))) for s in r["values"]]
        znums=sorted([abs(log(x)) for x in h])
        sens=(log(u[0]/l[1])/(2*Z95),log(u[1]/l[0])/(2*Z95))
        pb=(erfc(znums[1]/sens[0]/sqrt(2)),erfc(znums[0]/sens[1]/sqrt(2)))
        g=(sqrt(l[0]*u[0]),sqrt(l[1]*u[1]))
        out[name]={"printed_hr":hr,"printed_confidence_interval":[lo,hi],"printed_p":p0,
                   "source":r["location"],"estimated_se_from_CI_width":se,"wald_p_center":erfc(b/se/sqrt(2)),
                   "wald_p_bounds_from_rounding":pb,"printed_p_bounds":pr,
                   "p_compatible":max(pb[0],pr[0])<=min(pb[1],pr[1]),
                   "ci_geometric_center_bounds_from_rounding":g,
                   "compatible_CI_center_with_HR":max(g[0],h[0])<=min(g[1],h[1])}
    return out

def calendar_and_moments():
    # Kang body p1: months and sample SD; congress results: dead 28.
    total, surv = 54,26
    m,s,ma,sa=map(F,["60.9","37.2","79.4","36.3"])
    dead=total-surv
    md=(total*m-surv*ma)/dead
    var=((total-1)*s*s-(surv-1)*sa*sa-surv*(ma-m)**2-dead*(md-m)**2)/(dead-1)
    end=date(2020,9,1) # Sep 1 exclusive: even this is a 140-month limit.
    start=date(2009,1,1)
    return {"start_earliest_PET":str(start),"last_registry_month":"2020-08",
            "exclusive_month_boundary":str(end),"calendar_day_outer_limit":(end-start).days,
            "pet_to_aug2020_upper_limit_calendar_months":140,
            "published_largest_followup_months":147.4,
            "published_excess_over_140_month_bound":7.4,
            "full_followup_months_mean_and_sd":[float(m),float(s)],
            "survivors_followup_months_mean_and_sd":[float(ma),float(sa)],
            "dead_count":dead,"alive_count":surv,
            "derived_dead_months_mean_and_sd":[float(md),sqrt(float(var))],
            "derived_dead_years_mean_and_sd":[float(md/12),sqrt(float(var))/12],
            "conference_dead_pet_to_death_years_mean_and_sd":[3.6,2.4]}

def main():
    grouped=pooled_rows()
    condwald=wald_table()
    assert sum(N)==54 and not grouped["age"]["compatible_mean"] and grouped["age"]["compatible_sd"]
    assert all(grouped[k]["compatible_mean"] for k in S4 if k!="age")
    assert [condwald[k]["p_compatible"] for k in MAIN_TESTS]==[False,False,True,False]
    assert not condwald["brainstem"]["compatible_CI_center_with_HR"]
    for i,n in enumerate(N):assert S4_MSA_P[i]+S4_MSA_C[i]==S4_MEN[i]+S4_WOMEN[i]==n
    assert sum(S4_MSA_P)==36 and sum(S4_MSA_C)==18 and sum(S4_MEN)==24 and sum(S4_WOMEN)==30
    assert sum((258,272,189,94))==813 and sum((169,210,259,158))==796
    c=calendar_and_moments()
    assert [round(x,1) for x in c["derived_dead_years_mean_and_sd"]]==c["conference_dead_pet_to_death_years_mean_and_sd"]
    return {
      "S2_vs_S4":{
          "cluster_n":N,"pooled":grouped,"age_mean_min_gap_years":grouped["age"]["pooled_mean_range_from_rounding"][0]-64.05,
          "s4_MSA_P_by_cluster":S4_MSA_P,"s4_MSA_C_by_cluster":S4_MSA_C,
          "s4_sex_total":[sum(S4_MEN),sum(S4_WOMEN)],
          "main_sentence_15_over_19":15/19,
          "S4_cluster_1_MSA_P":S4_MSA_P[0]/N[0],
          "S4_cluster_3_MSA_P":S4_MSA_P[2]/N[2],
          "S4_combined_clusters_1_3_MSA_P":(S4_MSA_P[0]+S4_MSA_P[2])/(N[0]+N[2]),
          "S4_combined_clusters_1_3_MSA_P_exact":"33/40"
      },
      "wald_checks_conditional":condwald,"followup_clock_conditional":c,
      "comparative_public_cohort_roles":{
          "suh_2020":{"unlabeled":813,"labeled":94,"both_enter_PCA_hierarchical_cluster":907,
                      "unlabeled_cluster_counts":[258,272,189,94],"unlabeled_male_female":[357,456],
                      "labeled_MSA_P_separate":17},
          "shin_2023_congress":{"autoencoder_training":813,"MSA_survival":54,"death":28,
                                "global_logrank_p":0.002,"median_OS_years":6.6},
          "kang_2024":{"autoencoder_training":796,"MSA_survival":54,"training_male_female":[350,446],
                       "training_cluster_counts":[169,210,259,158],"global_logrank_p":0.002,
                       "median_OS_years":6.6},
          "difference_suh_unlabeled_minus_kang_training":{"n":17,"male":7,"female":10},
          "lee_2021_previous_association_cohort":{"n":65,"MSA_P":42,"MSA_C":23},
      },
    }

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,sort_keys=True,indent=2))
