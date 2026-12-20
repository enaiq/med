#!/usr/bin/env python3
"""Offline checks of published aggregate vestibular-study tables."""
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, exp, lgamma, log, prod, sqrt
import json

def rounds(x, v, places=3):
    r = F(1,2*10**places)
    return -r <= x-F(v) < r

def ratio_hits(d,printed,unit=1,places=2):
    return [k for k in range(d+1) if rounds(F(k*unit,d),printed,places)]

def pct(x,d):
    return F(x*100,d)

def chi_tail(x,k):
    if k%2:
        y=erfc(sqrt(x/2))
        a=.5
    else:
        y=exp(-x/2)
        a=1.
    while a<k/2:
        y+=exp(a*log(x/2)-x/2-lgamma(a+1))
        a+=1.
    return y

def table_calc(first,second):
    sizes=[a+b for a,b in zip(first,second)]
    N=sum(sizes); p=sum(first)
    weights=prod(comb(c,x) for c,x in zip(sizes,first))
    mass=0
    for a in product(*(range(c+1) for c in sizes)):
        if sum(a)!=p: continue
        w=prod(comb(c,x) for c,x in zip(sizes,a))
        if w<=weights: mass+=w
    expected=[F(c*p,N) for c in sizes]
    chi=sum((a-e)**2*(1/e+1/(c-e)) for a,c,e in zip(first,sizes,expected) if c)
    df=sum(x>0 for x in sizes)-1
    return dict(count_rows=[first,second],pearson=float(chi),pearson_p=chi_tail(float(chi),df),
                probability_ordered_exact_p=float(F(mass,comb(N,p))))

def moment_bound_subset(n,k,mean_upper,threshold):
    gap=threshold-mean_upper
    # Fix the total. The sum of squared deviations is minimal when the high k
    # equal the lower boundary and all remaining values are equal.
    return sqrt(float(F(k*n,(n-k)*(n-1))*gap**2))

def standard_t_bounds(a,b,m1,m2,d1,d2):
    # All four input moments displayed to two decimal places.
    d=abs(F(m1)-F(m2)); h=F(1,200)
    s=(F(d1),F(d2))
    def se(sa,sb,pooled):
        if not pooled: return sqrt(float(F(1,a)*sa**2+F(1,b)*sb**2))
        pooled_variance=((a-1)*sa**2+(b-1)*sb**2)/(a+b-2)
        return sqrt(float(pooled_variance*(F(1,a)+F(1,b))))
    return {k:dict(center=float(d)/se(*s,po),lower=float(d-2*h)/se(s[0]+h,s[1]+h,po),
                  upper=float(d+2*h)/se(s[0]-h,s[1]-h,po))
            for k,po in (("pooled",True),("welch",False))}

gy_tests={
  "table2_pure_tone":table_calc([19,3],[0,23]),
  "table2_caloric":table_calc([13,9],[11,12]),
  "table3_vhit":table_calc([18,1,2,1],[11,2,10,0]),
  "table4_hst_eye_movement_type":table_calc([19,3],[23,0]),
  "table4_decrease_yes_no":table_calc([17,5],[23,0]),
  "table4_tsi_ge60_yes_no_in_subtable":table_calc([4,13],[21,2]),
}
assert round(gy_tests["table2_pure_tone"]["pearson"],3)==34.379
assert round(gy_tests["table4_hst_eye_movement_type"]["probability_ordered_exact_p"],3)==.109
assert round(gy_tests["table3_vhit"]["probability_ordered_exact_p"],3)==.017

gy_roc={}
for group,p,n in [("MD",23,22),("VM",22,23)]:
    gy_roc[group]=dict(positive_n=p,negative_n=n,
                       se_90=ratio_hits(p,".90"),sp_95=ratio_hits(n,".95"))
assert all(not x["se_90"] for x in gy_roc.values())
whole_hypothetical={group:dict(se_90=ratio_hits(p,".90"),sp_95=ratio_hits(n,".95"))
                    for group,p,n in [("MD",45,50),("VM",50,45)]}
auc_pair_den=2*22*23
auc_hits=ratio_hits(auc_pair_den,".962",1,3)
assert len(auc_hits)==1 and auc_hits[0]==974

gy_sd=[dict(n=n,sd_lower=moment_bound_subset(n,4,F("25.415"),F("60"))) for n in range(17,23)]
assert min(r["sd_lower"] for r in gy_sd)>12.155
gy_t=standard_t_bounds(22,23,"6.45","6.34","2.63","2.61")
assert min(x["lower"] for x in gy_t.values()) > .0365

sets=[
    ("Attack frequency",["70.9","85.5","78.2","83","74.6"]),
    ("Phonophobia",["86.4","77.3","81.8","79.2","85"]),
    ("ECochG",["80.9","87.3","84.1","86.4","82.1"]),
    ("HST",["58.2","85.5","71.8","80","67.1"]),
    ("o-VEMP",["89.1","50.9","70.0","64.5","82.4"]),
    ("Horizontal gain",["92.7","87.3","90","87.9","92.3"]),
]
single=[]
for label,r in sets:
    tp,=ratio_hits(110,r[0],100,1)
    tn,=ratio_hits(110,r[1],100,1)
    fp,fn=110-tn,110-tp
    rr=[pct(tp,110),pct(tn,110),pct(tp+tn,220),pct(tp,tp+fp),pct(tn,tn+fn)]
    assert all(rounds(v,printv,1) for v,printv in zip(rr,r))
    single.append(dict(feature=label,tp=tp,fn=fn,fp=fp,tn=tn,
                       printed_percents=list(map(float,r)),recomputed_percents=list(map(float,rr))))
# Convex-combination identity for one unweighted confusion matrix.
model=dict(printed_sensitivity=93.3,printed_specificity=94.5,printed_accuracy=95.9,
           min_accuracy=95.85,max_operating_rate=94.55,gap_pp=float(F("95.85")-F("94.55")),
           se_candidates_n110=ratio_hits(110,"93.3",100,1),
           sp_candidates_n110=ratio_hits(110,"94.5",100,1),
           se_candidates_n28=ratio_hits(28,"93.3",100,1),
           sp_candidates_n28=ratio_hits(28,"94.5",100,1))
assert model["gap_pp"]==1.3

b=3.949
se=1.317
upper_range=[exp(b+d_b+1.96*(se+d_se)) for d_b,d_se in [(-.0005,-.0005),(.0005,.0005)]]
wald=dict(B=b,SE=se,calculated_chi_square=(b/se)**2,
          printed_chi_square=8.986,printed_p=.03,chi_square1_p=chi_tail(8.986,1),
          ordinary_display_se_wald_95_ci=[exp(b-1.96*se),exp(b+1.96*se)],
          published_ci=[3.923,68.531],ordinary_wald_upper_limit_range=upper_range,
          printed_upper_multiplied_by_ten=685.31)
assert upper_range[0] <= wald["printed_upper_multiplied_by_ten"] <= upper_range[1]

hl=[]
for name,stat,p,d in [("model development",4.562,.727,7),("same-center temporal",5.534,.372,5)]:
    gaps=dict(lower_df_p_max=chi_tail(stat-.0005,d),upper_df_p_min=chi_tail(stat+.0005,d+1))
    assert gaps["lower_df_p_max"] < p-.0005 < p+.0005 < gaps["upper_df_p_min"]
    hl.append(dict(group=name,chi_square=stat,printed_p=p,bracket_df=[d,d+1],
                   lower_df_p=chi_tail(stat,d),upper_df_p=chi_tail(stat,d+1),**gaps))

durs=["7.1","17.9","32.1","42.9"]
dur_hits=[]
for n in range(1,111):
    groups=list(product(*(ratio_hits(n,x,100,1) for x in durs)))
    for counts in groups:
        if sum(counts)==n: dur_hits.append(dict(n=n,counts=list(counts)))
assert [h["n"] for h in dur_hits]==[28,56,84]
assert not any(h["n"]==110 for h in dur_hits)

res=dict(
    guiyang=dict(overall_n_vm_md=[50,45],hst_positive_n_vm_md=[22,23],
                table_tests=gy_tests,print_hst_type_chi=34.379,print_hst_type_p=.109,
                printed_vm_tsi_mean_pct=25.41,printed_vm_tsi_sd_pct=12.15,
                vm_tsi_count_ge60=4,vm_tsi_cutpoint_fraction_published=4/17,
                minimum_sample_sds_if_same_vm_moments_and_ge60_count=gy_sd,
                vestibular_disease_duration_t_printed=.036,vestibular_disease_duration_t_ranges=gy_t,
                printed_roc_auc=.962,auc_twice_win_counts_at_hst_positive_n=auc_hits,
                printed_roc_thresh=.66,hst_positive_rate_lattice=gy_roc,
                overall_pool_lattice_distinct_hypothesis=whole_hypothetical),
    wuhan=dict(development_classes=[110,110],same_center_temporal_classes=[28,28],
               auc_development=.982,auc_same_center_temporal=.880,
               table4_six_single_features=single,table4_model_single_matrix=model,
               table3_hst=wald,hosmer_lemeshow=hl,table2_vm_illness_duration_denominator_hits=dur_hits,
               table2_attack_frequency_md_percent_sum=float(F("71.5")+F("29.5")),
               table2_gender=table_calc([44,66],[65,45]))
)
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
