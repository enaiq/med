#!/usr/bin/env python3
"""Verify group-level published myasthenia crisis numbers with no network or records."""
from fractions import Fraction as Q
from math import comb, erfc, sqrt
import json

def nearest(r,k,places):
    s=10**places
    return Q(2*k-1,2*s)<=r<Q(2*k+1,2*s)

def truncate(r,k,places):
    s=10**places
    return Q(k,s)<=r<Q(k+1,s)

def hits(n,k,method=nearest,places=3):
    return [a for a in range(n+1) if method(Q(a,n),k,places)]

def se_sp(n,ese,esp,cap):
    values=[]
    for yes in range(1,min(n-1,cap)+1):
        no=n-yes
        for tp in hits(yes,ese):
            for tn in hits(no,esp):values.append([yes,no,tp,tn])
    return values

train_nearest=se_sp(308,760,717,61)
test_nearest=se_sp(77,600,952,61)
assert train_nearest==[[25,283,19,203],[50,258,38,185]]
assert test_nearest==[[15,62,9,59],[35,42,21,40]]
possible_totals=sorted({a[0]+b[0] for a in train_nearest for b in test_nearest})
assert possible_totals==[40,60,65,85]
assert not hits(46,760) and not hits(262,717)
assert hits(46,760,truncate)==[35] and hits(262,717,truncate)==[188]
assert hits(15,600)==[9] and hits(62,952)==[59] and not hits(62,952,truncate)
nonzero_train_pos=[n for n in range(1,47) if hits(n,760)]
nonzero_train_neg=[n for n in range(1,263) if hits(n,717)]
assert max(nonzero_train_pos)==25 and max(nonzero_train_neg)==258

# The two Table 2 age groups exhaust the Table 1 training group.
def pooled_age(m1,s1,m2,s2):
    n1,n2=46,262
    n=n1+n2
    mean=(n1*m1+n2*m2)/n
    sd=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2+n1*n2/n*(m1-m2)**2)/(n-1))
    return dict(mean=mean,sd=sd,sem=sd/sqrt(n))

ages=pooled_age(56.63,16.70,54.89,15.92)
lo_age=pooled_age(56.625,16.695,54.895,15.915)
hi_age=pooled_age(56.635,16.705,54.885,15.925)
assert hi_age["sem"]<1.015<lo_age["sd"]
assert nearest(Q(ages["mean"]),5515,2)

# Table 2 BMI rows plus margins and Table 3 displayed odds ratio.
def oratio(a,b,c,d):
    return Q(a*d,b*c)

def contingency_pearson(a,b,c,d):
    return (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))

bmi_or=oratio(27,167,19,95)
bmi_x=contingency_pearson(27,167,19,95)
assert nearest(bmi_or,808,3) and nearest(Q(bmi_x),427,3)
assert 27+167==194 and 19+95==114

# Only the oxygenation-index positive margin, crisis margin, and unadjusted OR.
oi=[]
for a in range(1,46):
    b=76-a; c=46-a; d=262-b
    if min(a,b,c,d)>0 and nearest(oratio(a,b,c,d),3943,3):
        oi.append([a,b,c,d])
assert oi==[[23,53,23,209]]
oi_or=oratio(*oi[0])
mgfa_or=oratio(29,108,17,154)
mgfa_rr=Q(29,137)/Q(17,171)
assert nearest(mgfa_or,2432,3)

# Independent Beijing abstract: proportions printed to 0.01 percentage points.
def pairs(k,cap):
    return [[hits(n,k,places=4)[0],n] for n in range(1,cap+1) if hits(n,k,places=4)]

pang1=pairs(2652,305);pang2=pairs(3115,132)
assert pang1==[[35,132],[48,181],[61,230],[70,264],[74,279]]
assert pang2==[[19,61],[38,122]]
assert not hits(305,2652,places=4) and not hits(132,3115,places=4)
def fisher_two(a,b,c,d):
    r=a+b; m=a+c; n=a+b+c+d
    masses=[comb(m,x)*comb(n-m,r-x) for x in range(max(0,r-(n-m)),min(r,m)+1)]
    v=comb(m,a)*comb(n-m,r-a)
    return sum(w for w in masses if w<=v)/comb(n,r)

pang_test=[]
for a,n1 in pang1:
    for b,n2 in pang2:
        n=n1+n2
        c,d=n1-a,n2-b
        diff=max(0,abs(a*d-c*b)-n/2)
        chisq=contingency_pearson(a,c,b,d)
        corrected=n*diff*diff/(n1*n2*(a+b)*(c+d))
        vals=[erfc(sqrt(chisq/2)),erfc(sqrt(corrected/2)),fisher_two(a,c,b,d)]
        pang_test.append(dict(train=[a,n1],validation=[b,n2],
            p_pearson_yates_fisher=vals,matching_reported_p=[
            name for name,x in zip(["Pearson","Yates","Fisher"],vals) if nearest(Q(x),331,3)]))
assert len(pang_test)==10 and all(not x['matching_reported_p'] for x in pang_test)
pang_closest=contingency_pearson(81,224,41,91)

# First original, previously open publication issue abstract.
ou_den=[n for n in range(94,128) if nearest(Q(94,n),8545,4)]
assert ou_den==[110]
assert nearest(Q(121,127),9528,4) and nearest(Q(99,127),7795,4) and nearest(Q(107,127),8425,4)

result=dict(
 dong=dict(whole_crises=61,train=[46,262],later_group_by_subtraction=[15,62],
           train_possible_nearest_unfixed=train_nearest,validation_possible_nearest_unfixed=test_nearest,
           possible_combined_event_totals=possible_totals,
           fixed_count_candidate_train=[35,46,188,262], fixed_count_candidate_validation=[9,15,59,62],
           fixed_candidate_values=list(map(float,[Q(35,46),Q(188,262),Q(9,15),Q(59,62)])),
           minimal_deletions_needed_for_nearest_under_table2_margins=[46-max(nonzero_train_pos),262-max(nonzero_train_neg)],
           age=ages, age_rounding_sensitivity_sd=[lo_age["sd"],hi_age["sd"]],
           age_rounding_sensitivity_sem=[lo_age["sem"],hi_age["sem"]],
           bmi_label_within_table2_cells=[27,167,19,95], bmi_pearson=bmi_x, bmi_or=bmi_or,
           low_oi_compatible_table=oi,low_oi_or=oi_or,reverse_oi_or=1/oi_or,
           mgfa_unadjusted_or=mgfa_or, mgfa_unadjusted_risk_ratio=mgfa_rr),
 pang=dict(reported_cohort_sizes=[305,132],training_candidates=pang1,validation_candidates=pang2,
           smallest_combined_difference=437-max(n for _,n in pang1)-max(n for _,n in pang2),
           eligible_fraction_pair_tests=pang_test,
           closest_full_n_fractions=[float(Q(81,305)),float(Q(41,132))],
           closest_full_n_pearson_p=erfc(sqrt(pang_closest/2))),
 ou=dict(people=93, episodes=127, repeated_people=25, one_episode_people=93-25,
         episodes_contributed_by_repeaters=127-(93-25),
         high_co2_implied_denominators=ou_den,high_co2_if_entire_episode_denominator=float(Q(94,127))))
print(json.dumps(result,default=float,indent=2,sort_keys=True))
