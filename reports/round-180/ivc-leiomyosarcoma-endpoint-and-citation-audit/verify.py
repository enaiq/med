#!/usr/bin/env python3
"""Offline reproduction from published study-level counts only."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod, sqrt
import json

def fits(x, printed, digits):
    margin = F(1, 2*10**digits)
    return -margin <= x - F(printed) < margin

def rate(k,n):
    return F(100*k,n)

def candidates(n, printed, digits):
    return [k for k in range(n+1) if fits(rate(k,n), printed, digits)]

def fisher_probability_ordered(denominators, counts):
    d = sum(counts)
    pcut = prod(comb(n,k) for n,k in zip(denominators,counts))
    mass = sum(prod(comb(n,k) for n,k in zip(denominators,draw))
               for draw in product(*(range(n+1) for n in denominators)) if sum(draw)==d
               and prod(comb(n,k) for n,k in zip(denominators,draw))<=pcut)
    return F(mass,comb(sum(denominators),d))

def check_counts(n, rows):
    vals = {}
    for key,k,shown,d in rows:
        assert fits(rate(k,n),shown,d), (key,k,shown)
        vals[key] = dict(count=k,denominator=n,shown=float(shown),recomputed=float(rate(k,n)))
    return vals

xu_n=21
xu_ct_controls=check_counts(21,[
   ("progressive_enhancement",13,"61.9",1),
   ("persistent_enhancement",6,"28.6",1),
   ("wash_in_wash_out",2,"9.5",1),
   ("no_metastasis",18,"85.7",1),
   ("hepatic_metastasis_row",2,"9.5",1),
   ("local_invasion",18,"85.7",1),
   ("extensive_collateral",16,"76",0),
   ("obscured_lumen",19,"90.5",1),
   ("necrosis",17,"81",0),
   ("calcification",2,"9.5",1),
   ("irregular_contour",6,"28.6",1)
])
xu_us_controls=check_counts(12,[("obstruction",8,"66.7",1),
                               ("local_invasion",12,"100",0),
                               ("high_flow",4,"33.3",1)])
n_met = xu_n-xu_ct_controls["no_metastasis"]["count"]
assert n_met == 3 and candidates(xu_n,"9.5",1)==[2]
assert candidates(xu_n,"95",0)==[20]
a=18; b=12
intersections = range(max(0,a+b-xu_n), min(a,b)+1)
union = sorted((a+b-i,i,b-i) for i in intersections)
assert [u for u,i,d in union]==[18,19,20,21]
assert [dict(union=u,intersection=i,us_but_not_ct=d) for u,i,d in union if u==20][0]["us_but_not_ct"]==2
xu={
    "ct_n":xu_n,"us_n":12,"mri_n":3,
    "ct_nondiseased_comparator_n":0,
    "ct_rates_that_close":xu_ct_controls,
    "us_rates_that_close":xu_us_controls,
    "all_metastasis_count_from_complement":n_met,
    "all_metastasis_percent":float(rate(n_met,xu_n)),
    "prose_all_metastasis_printed_percent":9.5,
    "count_matching_printed_9_5_percent_with_n21":candidates(xu_n,"9.5",1),
    "discussion_local_invasion_pct":95,
    "count_matching_printed_95_percent_with_n21":candidates(xu_n,"95",0),
    "possible_ct_or_us_local_invasion_aggregate_reading":[
         dict(union=u,intersection=i,us_but_not_ct=d) for u,i,d in union],
    "all_shape_adjectives_joint_upper_bound_if_irregular_same_label":6
}

rows = [("rcc_ivc_tumor_thrombus",32,27,3,2,"84.4","57.0","10.4"),
        ("ivc_lms",11,7,1,3,"63.6","37.2","6.6"),
        ("ivc_leiomyomatosis",8,8,0,0,"100.0","40.3","6.6")]
n=[r[1] for r in rows]
alive=[r[2] for r in rows]
deaths=[r[3]+r[4] for r in rows]
assert sum(n)==51 and sum(alive)==42 and sum(deaths)==9
changhai=[]
for k,tot,s,e1,e2,pc,mu,sd in rows:
    assert s+e1+e2==tot and fits(rate(s,tot),pc,1)
    changhai.append(dict(group=k,N=tot,alive=s,deaths_total=e1+e2,
                        printed_survival=float(pc),recomputed_percent=float(rate(s,tot))))
w_sum=sum(n)
mean_age = sum(c*F(r[-2]) for c,r in zip(n,rows))/w_sum
ss_within=sum((c-1)*F(r[-1])**2 for c,r in zip(n,rows))
ss_between=sum(c*(F(r[-2])-mean_age)**2 for c,r in zip(n,rows))
sd_age=sqrt((ss_within+ss_between)/(w_sum-1))
assert fits(mean_age,"50.1",1) and round(sd_age,1)==12.8
p_status=fisher_probability_ordered(n,deaths)
assert p_status==fisher_probability_ordered(n,alive)

# Webb et al. published 4 source-confirmed IVC LMS and 14 alternate diagnoses.
webb_n=[4,14]
webb_obscurity=fisher_probability_ordered(webb_n,[3,0])
webb_intraluminal=fisher_probability_ordered(webb_n,[1,2])
webb_negative_embedded=fisher_probability_ordered(webb_n,[0,11])
assert webb_obscurity==F(1,204) and webb_intraluminal==1
assert round(float(webb_negative_embedded),2)==.01

out=dict(
    xu_2025=xu,
    song_2021=dict(
        groups=changhai,total_n=51,total_alive=42,total_dead=9,
        pooled_age_mean_years=float(mean_age),pooled_age_sample_sd_years=sd_age,
        follow_up_all_groups_months={"median":17,"maximum":36,"minimum":1},
        raw_2x3_mortality_table_exact_p_sensitivity_only=float(p_status),
        preoperative_exact_diagnosis_reported_by_histology=[
             dict(n=32,count=32),dict(n=11,count=10),dict(n=8,count=8)]),
    webb_ajr_2013=dict(
        study_n=18,lms_n=4,alternate_n=14,
        obscurity_lms=3,obscurity_alternate=0,
        finite_sample_sensitivity=.75,finite_sample_specificity=1.0,
        exact_p_obscurity=float(webb_obscurity),
        exact_p_intraluminal=float(webb_intraluminal),
        exact_p_negative_embedded=float(webb_negative_embedded)),
    reference_endpoints=dict(
        joung_original_2020={"n":8,"endpoint":"disease-free survival","one_year_pct":85.7,
                             "three_year_pct":64.3,"disease_specific_deaths_reported":0},
        song_ref16_reported={"one_year_pct":85.7,"three_year_pct":64.3,
                             "endpoint_label":"survival rate"},
        song_ref17_separate_published_review={"five_year_pct":55.0,"separate_reference_from_ref16":True},
        mingoli_1996={"pmid":8920790,"world_registry_n":218,
                      "journal_citation":"Anticancer Res. 1996;16(5B):3201-3205"},
        mingoli_1997={"pmid":9427796,"world_registry_n":218,
                      "explicit_selected_registry_subset":120},
        erroneous_doi={"printed_in_xu_ref15_2025_and_frontiers_ref14_2023":"10.1006/ijhc.1996.0010",
                       "published_title_at_that_doi":"Structure-preserving specification languages for knowledge-based systems"}
    )
)
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
