#!/usr/bin/env python3
"""Reproduce R124 using printed aggregates and one published ROC centerline."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import accumulate
from statistics import NormalDist
import json
import math

# Gut Table 1: LRT chi-square, signed column "Loss in chi-square", AIC, printed change
GUT = {
    "Full": ("765.4", None, "33413.2", None),
    "Milan": ("759.9", "-5.5", "33416.6", "3.4"),
    "Valencia": ("765.4", "5.5", "33411.2", "-5.4"),
    "UCSF": ("764.7", "-0.7", "33411.8", "0.6"),
    "CUN": ("761.3", "-3.4", "33415.3", "3.5"),
    "Hangzhou": ("303.6", "-154.7", "33570.0", "154.7"),
}
TOL = F(1,20)

def can_round(value, printed, scale=1):
    half=F(1,2*10**len(printed.partition(".")[2]))
    return abs(value*scale-F(printed))<=half

def gut():
    full_chi,full_aic=map(F,(GUT["Full"][0],GUT["Full"][2]))
    rows={}
    all_ordinary=[full_chi+full_aic-2*TOL, full_chi+full_aic+2*TOL]
    for k,(t,pt,a,pa) in list(GUT.items())[1:]:
        t,a=F(t),F(a)
        cd,ad=t-full_chi,a-full_aic
        df=(-cd-ad)/2
        lo,hi=df-2*TOL,df+2*TOL  # four inputs rounded to 0.1
        integer_df=list(range(math.ceil(lo),math.floor(hi)+1))
        w=(t+a+2-2*TOL,t+a+2+2*TOL)
        if k!="Hangzhou":
            all_ordinary=[max(all_ordinary[0],w[0]),min(all_ordinary[1],w[1])]
        rows[k]=dict(row_as_printed=GUT[k],calculated_signed_delta=[float(cd),float(ad)],
          rounded_printed_signed_delta_feasible=[abs(cd-F(pt))<=3*TOL,abs(ad-F(pa))<=3*TOL],
          expected_AIC_delta_if_one_parameter=float(-cd-2),df_implied_by_absolute_columns=float(df),
          df_rounding_interval=[float(lo),float(hi)],integer_df_candidates=integer_df,
          chi_square_if_AIC_columns_and_one_parameter_used=float(full_chi-2-ad))
    assert all_ordinary[0]<=all_ordinary[1] and [r["integer_df_candidates"] for r in rows.values()]==[[1]]*4+[[]]
    assert rows["Hangzhou"]["calculated_signed_delta"]==[-461.8,156.8]
    assert sum(all(v["rounded_printed_signed_delta_feasible"]) for v in rows.values())==1
    # Cohort-flow, expansion and label comparisons use the printed aggregate counts.
    assert 6554-542==6012 and 2626+3386==6012 and 1352+2034==3386 and 3827+151==3978
    return dict(full_row_as_printed=GUT["Full"],nested_deletion_rows=rows,
      full_LRT_plus_AIC_common_window_four_control_rows=[float(q) for q in all_ordinary],
      split_as_printed=dict(milan=2626,beyond_milan=3386,hangzhou_extra=1352,hangzhou_A=3827,hangzhou_B=151),
      expansion_percent=float(F(100*1352,2626)),afp_100_ng_dL_as_ng_mL=1)
    
NORM=NormalDist()
Z=NORM.inv_cdf(.975)
# Cutoffs from Zhang table 3: AFP or NLR each +1.5; Ki-67 +1.0.
# Table 1 margins order AFP, NLR, Ki-67 high
MARGINS = [(53,31,28,35),(64,14,8,18)]
AXES = (171.5,995.7,866.5,41.5)  # x0,x100,y0,y100 on normalized 1059 x 1000 raster
CENTERLINE = [[183,805.5],[194,744.5],[205,698.5],[216,652],[227,601],[238,550],[249,499],[260,449],[271,398],[282,347],[293,314.5],[304,298.5],[315,282.5],[326,267],[337,251],[348,235],[359,219],[370,203],[381,187],[392,171],[403,155],[414,139],[425,133],[436,129],[447,125],[458,121],[469,117],[480,113],[491,109],[502,105],[513,101],[524,97.5],[535,93.5],[546,89.5],[557,88.5],[568,87],[579,86],[590,85],[601,84],[612,82.5],[623,81],[634,80],[645,79],[656,78],[667,77],[678,75.5],[689,74.5],[700,73],[711,72],[722,71],[733,70],[744,68.5],[755,67.5],[766,66],[777,65],[788,64],[799,63],[810,61.5],[821,60.5],[832,59],[843,58],[854,57],[865,56],[876,55],[887,53.5],[898,52.5],[909,51],[920,50],[931,49],[942,47.5],[953,46.5],[964,45],[975,44]]
SCORES=[0,1,1.5,2.5,3,4]

def possible_bins(n, a, b, ki, nhigh):
    both=a+b-nhigh
    assert max(0,a+b-n)<=both<=min(a,b)
    base=(n-nhigh,nhigh-both,both)
    allbins=[]
    for i in range(base[0]+1):
        for j in range(base[1]+1):
            k=ki-i-j
            if 0<=k<=base[2]:
                allbins.append((base[0]-i,i,base[1]-j,j,both-k,k))
    return both,allbins

def roc(p,n):
    return [(0,0)]+list(zip(accumulate(n[::-1]),accumulate(p[::-1])))

def pairauc(p,n):
    ctr=0
    num=0
    for a,b in zip(p,n):
        num+=a*(2*ctr+b)
        ctr+=b
    return F(num,2*sum(p)*sum(n))

def fit(pts):
    x0,x1,y0,y1=AXES
    xs=[x/64 for x,_ in pts]; ys=[y/53 for _,y in pts]
    err=[]
    for px,py in CENTERLINE:
        x=(px-x0)/(x1-x0)
        i=bisect_right(xs,x)-1
        h=ys[i]+(x-xs[i])/(xs[i+1]-xs[i])*(ys[i+1]-ys[i])
        err.append(y0-(y0-y1)*h-py)
    return math.sqrt(sum(v*v for v in err)/len(err)),max(map(abs,err))

def wald(hr,low,high):
    se=(math.log(high)-math.log(low))/(2*Z)
    return math.erfc(abs(math.log(hr))/se/math.sqrt(2))

def wald_window(hr,low,high,t=.0005):
    # Monotonic bound, allowing each printed field to vary across its rounding interval.
    mx=max(abs(math.log(hr-t)),abs(math.log(hr+t)))
    mn=min(abs(math.log(hr-t)),abs(math.log(hr+t)))
    sl=(math.log(high-t)-math.log(low+t))/(2*Z)
    sh=(math.log(high+t)-math.log(low-t))/(2*Z)
    return [math.erfc(mx/sl/math.sqrt(2)),math.erfc(mn/sh/math.sqrt(2))]

def zhang():
    pos=[p for p in range(54) if can_round(F(p,53),"88.7",100)]
    neg=[tn for tn in range(65) if can_round(F(tn,64),"70.3",100)]
    assert pos==[47] and neg==[45]
    positives,negatives=pos[0],64-neg[0]
    i,A=possible_bins(*MARGINS[0],positives)
    j,B=possible_bins(*MARGINS[1],negatives)
    vals=[(a,b,pairauc(a,b),fit(roc(a,b))) for a in A for b in B]
    vals.sort(key=lambda x:x[3])
    a,b,ar,(rmse,dev)=vals[0]
    p=roc(a,b)
    J=[F(t,53)-F(f,64) for f,t in p]
    assert len(vals)==6097 and sum(can_round(v[2],".843") for v in vals)==91
    assert [(f,t) for (f,t),v in zip(p,J) if v==max(J)]==[(19,47)]
    assert a==(3,3,12,23,3,9) and b==(35,10,10,6,1,2) and ar==F(1429,1696)
    collapse=lambda x: [x[k]+x[k+1] for k in range(0,6,2)]
    p1=(.707,.360,1.389); p0=(2.107,1.214,3.659)
    w=wald_window(*p1); v=wald_window(*p0)
    assert w[1]<.9305 and v[0]<=.0085 and v[1]>=.0075
    return dict(available_sets=[len(A),len(B)],candidates=len(vals),
      candidates_matching_rounded_auc=sum(can_round(v[2],".843") for v in vals),
      points_used=len(CENTERLINE),pixel_size=[1059,1000],pixel_axes=AXES,
      best_fit_score_counts=[a,b],score_values=SCORES,fit_RMSE_per_column=rmse,
      fit_max_abs_per_column=dev,next_best_RMSE=vals[1][3][0],ROC_count_path=p,
      auc_fraction=str(ar),auc=float(ar),auc_without_Ki67_from_same_bins=float(pairauc(collapse(a),collapse(b))),
      high_term_intersection_by_outcome=[i,j],classification_at_score_ge_1_5=dict(tp=47,fn=6,tn=45,fp=19,
      sensitivity=float(F(47,53)),specificity=float(F(45,64)),youden=float(max(J))),
      portal_vein_tumor_thrombus=dict(adjusted=dict(hr_ci=p1,p_printed=.931,p_wald=wald(*p1),p_wald_bounds=w),
        unadjusted=dict(hr_ci=p0,p_printed=.008,p_wald=wald(*p0),p_wald_bounds=v)))

if __name__=="__main__":
    print(json.dumps(dict(gut_2016=gut(),zhang_2022=zhang()),ensure_ascii=False,indent=2,sort_keys=True))
