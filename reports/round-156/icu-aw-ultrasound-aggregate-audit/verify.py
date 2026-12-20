#!/usr/bin/env python3
"""Recompute only published group moments and thresholds; no cases or network."""
from fractions import Fraction as Q
from math import erfc, exp, hypot, sqrt
import json

def q(x):
    return Q(str(x))
def fits(value, printed):
    d=len(printed.partition(".")[2])
    half=Q(1,2*10**d)
    return q(printed)-half <= value < q(printed)+half
def as_float(seq):
    return [float(x) for x in seq]
def rounding(value, half):
    return q(value)-q(half), q(value)+q(half)
def probable_rows(sample_size, percent):
    return [k for k in range(sample_size+1)
            if fits(Q(100*k,sample_size),percent)]

case=("1.51",".37","2.16",".42","19.27","3.26")
health=("2.52",".41","2.97",".46","25.83","3.74")

def moment_intervals(row, n=100, conservative_sd=False):
    x,sx,y,sy,percent,s_percent=row
    xl,xh=rounding(x,".005")
    yl,yh=rounding(y,".005")
    _,xs=rounding(sx,".005")
    _,ys=rounding(sy,".005")
    fl,fh=[x/100 for x in rounding(percent,".005")]
    _,fs=rounding(s_percent,".005")
    fs/=100
    factor=Q(1) if conservative_sd else Q(n-1,n)
    lower_x=xl*fl-factor*xs*fs
    upper_x=xh*fh+factor*xs*fs
    upper_y=yh*fh+factor*ys*fs
    observed=[yl-xh,yh-xl]
    widened=[lower_x,upper_y]
    return {
      "group_delta_center_mm":float(q(y)-q(x)),
      "observed_group_delta_rounding_interval_mm":as_float(observed),
      "standard_expiratory_denom_moment_interval_mm":as_float([lower_x,upper_x]),
      "any_positive_denominator_between_same_pair_moment_interval_mm":as_float(widened),
      "necessary_common_positive_scale_interval_if_denom_widened":as_float([observed[0]/widened[1],observed[1]/widened[0]]),
      "sample_or_unit_sd_covariance_factor":float(factor)
    }

mom={label:{"n":100,"printed_Xmean_Xsd_Ymean_Ysd_Fpercent_mean_sd":row,
            "sample_SD":moment_intervals(row),"allowing_population_SD":moment_intervals(row,conservative_sd=True)}
     for label,row in [("ICU_AW",case),("healthy",health)]}
for key in ["sample_SD","allowing_population_SD"]:
    a,b=mom["ICU_AW"][key],mom["healthy"][key]
    assert a["observed_group_delta_rounding_interval_mm"][0]>a["any_positive_denominator_between_same_pair_moment_interval_mm"][1]
    assert b["observed_group_delta_rounding_interval_mm"][1]<b["any_positive_denominator_between_same_pair_moment_interval_mm"][0]
    assert a["necessary_common_positive_scale_interval_if_denom_widened"][0]>b["necessary_common_positive_scale_interval_if_denom_widened"][1]

def between_groups_t(x,sx,y,sy,printed):
    d=q(y)-q(x)
    central=float(d)*10/hypot(float(sx),float(sy))
    a=float(d-Q(1,100))*10/hypot(float(q(sx)+Q(1,200)),float(q(sy)+Q(1,200)))
    b=float(d+Q(1,100))*10/hypot(float(q(sx)-Q(1,200)),float(q(sy)-Q(1,200)))
    return {"center":central,"rounding_bounds":[a,b],"printed":printed,
            "possible":a <= float(q(printed)+Q(1,2000)) and b >= float(q(printed)-Q(1,2000))}
ts={label:between_groups_t(case[i],case[i+1],health[i],health[i+1],shown)
    for (label,i,shown) in [("DTee",0,"17.109"),("DTei",2,"13.004"),("DTF",4,"13.222")]}
assert not ts["DTee"]["possible"]
assert all(fits(ts[label]["center"],ts[label]["printed"]) for label in ["DTei","DTF"])

logit={}
for tag,B,S,X,O in [
    ("DTee",-5.677,1.391,16.651,".003"),
    ("DTei",-3.433,1.089,9.943,".032"),
    ("DTF",-0.499,.141,12.478,".607"),
    ("constant",30.985,6.075,26.015,".003")]:
    logit[tag]={"published":[B,S,X,O],"exp_B":exp(B),"b_rounding_OR_bounds":[exp(B-.0005),exp(B+.0005)],
                "Wald_at_printed_center":(B/S)**2,"Wald_P_from_published_statistic":erfc(sqrt(X/2)),
                "OR_matches_rounded_center":fits(exp(B),O)}
assert logit["constant"]["exp_B"]>2.8e13 and not logit["constant"]["OR_matches_rounded_center"]
assert all(logit[k]["OR_matches_rounded_center"] for k in ["DTee","DTei","DTF"])

ons={tag:{"printed_SEN_SPE_percent":[a,b],"on_100_success_candidates":[probable_rows(100,a),probable_rows(100,b)]}
     for tag,a,b in [("DTee","91.00","94.00"),("DTei","85.00","82.00"),("DTF_Table3","86.02","80.00"),("DTF_text","86.0","80.0")]}
dtf_equiv=[(k,n) for n in range(1,101) for k in probable_rows(n,"86.02")]
assert dtf_equiv==[(80,93)]
assert ons["DTF_Table3"]["on_100_success_candidates"]==[[],[80]]
assert ons["DTF_text"]["on_100_success_candidates"]==[[86],[80]]

def empirical_auc_constraints(P,N,printed):
    den=P*N
    twice_wins=[k for k in range(2*den+1) if fits(Q(k,2*den),printed)]
    zmax=sqrt(den*(P+N+1)/12)
    return {"printed_auc":printed,"pairs":den,"twice_half_credit_wins":twice_wins,
            "u_equivalents":[float(Q(k,2)) for k in twice_wins],
            "untied_uncorrected_abs_Z":[abs(k-den)/2/zmax for k in twice_wins],
            "minimum_abs_Z_if_continuity_correction_and_ties":[max(0,abs(k-den)/2-.5)/zmax for k in twice_wins]}

zhou={}
for tag,auc,se,sp in [("D7_RF_MLT",".743","75.0","77.8"),("D7_VI_MLT",".828","80.0","77.8"),
                       ("D7_QF_MLT",".835","60.0","88.9"),("D7_DE",".818","75.0","85.2"),
                       ("D7_DTF",".889","80.0","85.2"),("D7_combined",".976","80.0","100.0")]:
    zhou[tag]={"table4":empirical_auc_constraints(20,27,auc),
               "conditionally_one_per_patient":[probable_rows(20,se),probable_rows(27,sp)]}
assert zhou["D7_DTF"]["table4"]["u_equivalents"]==[480.]
assert zhou["D7_DTF"]["table4"]["minimum_abs_Z_if_continuity_correction_and_ties"][0]>4.5
assert zhou["D7_DTF"]["conditionally_one_per_patient"]==[[16],[23]]
assert all(len(x)==1 for r in zhou.values() for x in r["conditionally_one_per_patient"])
assert fits(zhou["D7_RF_MLT"]["table4"]["untied_uncorrected_abs_Z"][0],"2.819")
wrongDTF=erfc(.52/sqrt(2))
assert wrongDTF>.6
q25,med,q75=32.71,-22.63,-6.61
assert not q25<=med<=q75

xia=[]
for p in range(1,71):
    n=71-p
    pairs=[ [k for k in range(d+1) if fits(Q(k,d),a)]
            for d,a in [(p,".86"),(n,".80"),(p,".71"),(n,".74")] ]
    if all(pairs):
        xia.append({"reference_positive":p,"reference_negative":n,"DTF_TP_TN":pairs[:2],"TEE_TP_TN":pairs[2:]})
assert xia==[{"reference_positive":21,"reference_negative":50,"DTF_TP_TN":[[18],[40]],"TEE_TP_TN":[[15],[37]]}]

print(json.dumps({
   "Wang_Table1_DTF_moment_identities":mom,
   "Wang_Table1_two_independent_groups_t":ts,
   "Wang_Table2_logistic_OR":logit,
   "Wang_Table3_single_threshold_integer_grid":ons,
   "Wang_Table3_only_86_02_percent_solution_with_n_up_to_100":dtf_equiv,
   "Zhou_Table2_DTF_D7_Z_minus_point_52_normal_two_sided_P":wrongDTF,
   "Zhou_Table3_day7_VI_MLT_printed_Q25_median_Q75":[q25,med,q75],
   "Zhou_Table4_D7_ROC_and_operating_points":zhou,
   "Xia_author_abstract_71_only_if_all_used_at_one_endpoint":xia
},ensure_ascii=False,indent=2,sort_keys=True))
