#!/usr/bin/env python3
"""R129: arithmetic from printed aggregate tables and a published ROC geometry. Python 3 stdlib."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import atan, comb, cos, pi, sqrt
import json

# October: disease order in patient tables is AT/RT, MB.
CAP = (15, 20)
PRINTED_T2_N = (15, 16)
ADC = [
    ("mean", "121", "0.260"), ("variance", "115", "0.397"),
    ("skewness", "149", "0.013"), ("kurtosis", "121", "0.260"),
    ("p01", "160", "0.002"), ("p10", "140.5", "0.037"),
    ("p50", "117", "0.347"), ("p90", "118", "0.324")]
CE = [("variance", "107", "0.049"), ("skewness", "84", "0.522"),
      ("kurtosis", "67", "0.803"), ("p01", "63.5", "0.637")]
CE_MOM = [
    ("mean", "689.10", "808.84", "377.58", "185.03", "-0.89", "0.392"),
    ("p10", "533.00", "557.44", "285.68", "176.18", "-0.27", "0.793"),
    ("p50", "686.78", "796.44", "377.28", "227.78", "-0.91", "0.371"),
    ("p90", "842.89", "1081.56", "478.072", "236.30", "-1.40", "0.190"),
    ("p99", "955.22", "1240.75", "526.03", "263.27", "-1.53", "0.160")]
TABLE3 = [
    ("ADC_skewness", "56.3", "88.9", ".701"),
    ("ADC_p01", "87.5", "66.7", ".778"),
    ("ADC_p10", "87.5", "55.6", ".642"),
    ("CE_variance", "68.8", "77.8", ".743"),
    ("combined", "68.8", "88.9", ".854")]
TABLE1 = [
    ("sex_male", 9, 12, ".635"), ("fourth_ventricle", 10, 15, ".433"),
    ("intratumor_cyst", 8, 8, ".330"), ("intratumor_hemorrhage", 8, 3, ".020"),
    ("strong_solid_enhancement", 12, 15, ".527")]

def rounding(q, s):
    """Ordinary decimal half-up, for a nonnegative quantity."""
    v = F(s)
    unit = F(1, 10**len(s.split(".")[-1])) if "." in s else F(1)
    return v-unit/2 <= q < v+unit/2

@lru_cache(None)
def rank_counts(a, b):
    if a == 0 or b == 0:
        return (1,)
    c = [0] * (a*b+1)
    # Appending A to a prefix adds b pair wins; appending B adds none.
    for i, x in enumerate(rank_counts(a-1, b)):
        c[i+b] += x
    for i, x in enumerate(rank_counts(a, b-1)):
        c[i] += x
    return tuple(c)

def rank_tail(u, a, b):
    if not 0 <= u <= a*b:
        return None
    cutoff = int(min(u, a*b-u))
    c = rank_counts(a, b)
    assert sum(c) == comb(a+b, a)
    return min(F(1), F(2*sum(c[:cutoff+1]), comb(a+b, a)))

def rank_block(block):
    def pvals(a, b):
        return [rank_tail(F(u), a, b) for _,u,_ in block]
    combos = []
    for a,b in product(range(1,CAP[0]+1), range(1,CAP[1]+1)):
        if all(p is not None and rounding(p, s) for p, (_,_,s) in zip(pvals(a,b),block)):
            combos.append((a,b))
    assert len(combos) == 1
    hit = combos[0]
    rows = []
    for (name,u,printed),p,p0 in zip(block,pvals(*hit),pvals(*PRINTED_T2_N)):
        rows.append({"feature":name, "U":u, "printed_p":printed,
                     "matched_p":float(p), "printed_header_p":float(p0),
                     "printed_header_match":rounding(p0,printed)})
    return {"compatible_ATRT_MB":combos,"rows":rows}

def rate_winners(s,k):
    return [a for a in range(k+1) if rounding(F(100*a,k), s)]

def common_rates(col, cap):
    out = {}
    for n in range(1, cap+1):
        c=[rate_winners(row[col], n) for row in TABLE3]
        if all(c):
            out[n]=c
    return out

def auc_winners(s,a,b):
    return [k for k in range(2*a*b+1) if rounding(F(k,2*a*b),s)]

def table_thresholds():
    pos = common_rates(1, 20)
    neg = common_rates(2, 20)
    counts={}
    for a,b in product(pos,neg):
        hits=[auc_winners(row[3],a,b) for row in TABLE3]
        if all(hits):
            counts[f"{a}x{b}"]={"matches_half_wins_twice":hits,
                 "histology_label_assignments":[[x,y] for x,y,k1,k2 in
                  [("AT/RT","MB",15,20),("MB","AT/RT",20,15)] if a<=k1 and b<=k2]}
    assert list(pos)==[16] and list(neg)==[9,18]
    assert counts["16x9"]["histology_label_assignments"]==[["MB","AT/RT"]]
    assert not counts["16x18"]["histology_label_assignments"]
    rows=[{"feature":w[0],"Se":w[1],"Sp":w[2],"AUC":w[3],
           "true_positives":a[0], "true_negatives":b[0],
           "auc_half_wins_twice":k[0], "auc_reconstructed":float(F(k[0],288))}
          for w,a,b,k in zip(TABLE3,pos[16],neg[9],counts["16x9"]["matches_half_wins_twice"])]
    return {"joint_Se_compatible_n_le_20":pos, "joint_Sp_compatible_n_le_20":neg,
            "joint_rates_and_auc":counts,"rows_n16_and_n9":rows}

def ttail(t, df):
    # Substitute t = sqrt(df)*tan(theta) in the Student density.
    def integrate(a,b):
        n=512
        h=(b-a)/n
        return h/3*(cos(a)**(df-1)+cos(b)**(df-1)+sum(
            (4 if i%2 else 2)*cos(a+i*h)**(df-1) for i in range(1,n)))
    return integrate(atan(abs(t)/sqrt(df)), pi/2)/integrate(0, pi/2)

def moment_tests(m1,m2,s1,s2,n1,n2,sem=False):
    if sem:
        s1,s2=s1*sqrt(n1),s2*sqrt(n2)
    v1,v2=s1*s1/n1,s2*s2/n2
    v=v1+v2
    df=v*v/(v1*v1/(n1-1)+v2*v2/(n2-1))
    t=(m1-m2)/sqrt(v)
    e=n1+n2-2
    se=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/e*(1/n1+1/n2))
    u=(m1-m2)/se
    return {"Welch":{"t":t,"df":df,"p":ttail(t,df)},
            "pooled":{"t":u,"df":e,"p":ttail(u,e)}}

def ce_moments():
    controls=[]
    for name,*cols,ts,ps in CE_MOM:
        z=list(map(float,cols))
        def opts(n1,n2):
            return moment_tests(*z,n1,n2)
        def matches(o):
            return abs(o["t"]-float(ts))<.005 and abs(o["p"]-float(ps))<.0005
        options=[]
        for n1,n2 in product(range(2,CAP[0]+1),range(2,CAP[1]+1)):
            for model,o in opts(n1,n2).items():
                if matches(o):
                    options.append((n1,n2,model))
        controls.append({"feature":name,"printed_means_and_spreads":cols,
                         "printed_t":ts,"printed_p":ps,"n9_n16":opts(9,16),
                         "n15_n16":opts(*PRINTED_T2_N),"central_moment_matches":options})
    hit = set.intersection(*[set(x[:2] for x in r["central_moment_matches"])
                             for r in controls[:4]])
    assert hit=={(9,16)}
    return {"four_row_intersection":sorted(hit),"rows":controls}

def fisher(x,y, n1=15, n2=20):
    k=x+y
    c=list(range(max(0,k-n2),min(k,n1)+1))
    a={j:comb(n1,j)*comb(n2,k-j) for j in c}
    d=comb(n1+n2,k)
    l=F(sum(a[j] for j in c if j<=x),d)
    h=F(sum(a[j] for j in c if j>=x),d)
    tw=F(sum(v for v in a.values() if v<=a[x]),d)
    return min(l,h),tw,l,h

def fisher_rows():
    ans=[]
    for name,x,y,z in TABLE1:
        lo,tw,left,right=fisher(x,y)
        assert rounding(lo,z) and not rounding(tw,z)
        ans.append({"feature":name,"ATRT_yes":x,"MB_yes":y,"printed":z,
                    "left":float(left),"right":float(right),"min_one_sided":float(lo),
                    "fisher_probability_ordered_two_sided":float(tw)})
    return ans

def roc():
    # Fig. 3B only. Native aggregate chart screenshot center coordinates, zero-based.
    # Geometric y=0 at the curve's diagonal origin; not the axeline drawn below ticks.
    x=[F(z) for z in ("579","601","644.5","667","688","754","930")]
    y=[F(z) for z in ("373.5","217.5","178.5","139.5","100","61.5","22.5")]
    def fits(v,n):
        start,end=v[0],v[-1]
        k=[round(n*(t-start)/(end-start)) for t in v]
        err=[abs(t-(start+(end-start)*F(j,n))) for t,j in zip(v,k)]
        return k, max(err)
    x_compat=[n for n in range(1,21) if fits(x,n)[1]<=2]
    y_compat=[n for n in range(1,21) if fits(y,n)[1]<=2]
    assert x_compat==[16] and y_compat==[9,18]
    xs,dx=fits(x,16)
    ys,dy=fits(y,9)
    assert xs==[0,1,3,4,5,8,16] and ys==[0,4,5,6,7,8,9]
    path=[(0,0),(0,4),(1,4),(1,5),(3,5),(3,6),(4,6),(4,7),
          (5,7),(5,8),(8,8),(8,9),(16,9)]
    assert sorted(set(u for u,v in path))==xs and sorted(set(v for u,v in path))==ys
    auc=sum(F((b[0]-a[0])*(a[1]+b[1]),288) for a,b in zip(path,path[1:]))
    best=sorted(((F(v,9)-F(u,16),u,v) for u,v in path),reverse=True)
    j,u,v=best[0]
    assert j>best[1][0] and (u,v)==(5,8) and auc==F(123,144)
    r=F(v,9); s=1-F(u,16)
    assert rounding(100*s,TABLE3[-1][1]) and rounding(100*r,TABLE3[-1][2])
    return {"image_px":[957,467],"plot_x_center_px":list(map(float,x)),
            "plot_y_center_px":list(map(float,y)),"pixel_tolerance":2,
            "joint_x_n_le_20":x_compat,"joint_y_n_le_20":y_compat,
            "fitted_max_error_px":[float(dx),float(dy)],
            "curve_x16_y9_vertices":path,"curve_AUC_fraction":str(auc),"curve_AUC":float(auc),
            "Youden_max":{"FP_over16":u,"TP_over9":v,"J":float(j),
                        "fig_sensitivity":float(r),"fig_specificity":float(s),
                        "table_FPR_if_both_labels_reversed_fraction":str(1-r),
                        "table_TPR_if_both_labels_reversed_fraction":str(s)}}

def conditional_delta(r):
    k=[(name,F(u)) for name,u,_ in ADC if name in ("skewness","p01","p10")]
    rev={row["feature"]:row for row in r["rows_n16_and_n9"]}
    vals=[]
    for name,u in k:
        q=F(rev["ADC_"+name]["auc_half_wins_twice"],2)
        vals.append({"feature":name,"full_oriented_U":str(u),"ROC_U":str(q),
                 "difference":str(u-q),"ADC_pool_AUC_same_direction":float(u/192),
                 "ROC_pool_AUC":float(q/144)})
    assert all(F(row["difference"])==48 for row in vals)
    return {"all_cross_pairs_if_3_negatives_removed":48, "rows":vals}

def combine(m1,m2,s1,s2,n1,n2,sem=False):
    if sem:
        s1,s2=s1*sqrt(n1),s2*sqrt(n2)
    n=n1+n2
    m=(m1*n1+m2*n2)/n
    sd=sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2+n1*(m1-m)**2+n2*(m2-m)**2)/(n-1))
    return {"mean":m,"sd":sd,"sem":sd/sqrt(n)}

def june():
    n1,n2=6,5
    d=(38.29,35.63,4.13,3.13,n1,n2)
    a=(.58,.83,.06,.01,n1,n2)
    # Rounding-compatible aggregate means keeping the weighted mean fixed.
    equal_at_centers=moment_tests(*d,sem=True)["pooled"]["t"]
    shift=(d[0]-d[1])*(.497/equal_at_centers-1)
    dw=(d[0]+n2/(n1+n2)*shift,d[1]-n1/(n1+n2)*shift,*d[2:])
    aw=(.83-4.114*sqrt(.06**2+.01**2),.83,*a[2:])
    assert all(abs(x-y)<.005 for x,y in zip(d,dw))
    assert all(abs(x-y)<.005 for x,y in zip(a,aw))
    se1=sqrt(.065**2/6+.015**2/5)
    se2=sqrt(((5*.065**2+4*.015**2)/9)*(1/6+1/5))
    assert .24/se1>8 and .24/se2>8
    return {"n_Ki67_high_low":[n1,n2],
            "diameter_printed_all_mean_spread":[37.08,2.57],
            "diameter_if_group_spreads_are_sd":combine(*d),
            "diameter_if_group_spreads_are_sem":combine(*d,sem=True),
            "diameter_group_t_if_sd":moment_tests(*d),
            "diameter_group_t_if_sem":moment_tests(*d,sem=True),
            "diameter_rounding_witness_abs_t":abs(moment_tests(*dw,sem=True)["pooled"]["t"]),
            "diameter_rounding_witness_p":moment_tests(*dw,sem=True)["pooled"]["p"],
            "ADC_group_t_if_sd":moment_tests(*a),
            "ADC_group_t_if_sem":moment_tests(*a,sem=True),
            "ADC_rounding_witness_t":moment_tests(*aw,sem=True)["Welch"]["t"],
            "ADC_rounding_witness_p":moment_tests(*aw,sem=True)["Welch"]["p"],
            "ADC_min_abs_t_allowing_all_summary_rounding_if_sd":
                {"Welch":.24/se1,"pooled":.24/se2}}

tab=table_thresholds()
out={"October_declared_enrollment_ATRT_MB":CAP,
     "October_Table2_printed_ATRT_MB":PRINTED_T2_N,
     "October_ADC_rank_signature":rank_block(ADC),"October_CE_rank_signature":rank_block(CE),
     "October_CE_mean_SD_checks":ce_moments(),
     "October_Table3":tab,"October_Fig3B":roc(),
     "October_ADC_paired_win_delta_conditional":conditional_delta(tab),
     "October_Table1_Fisher_checks":fisher_rows(),
     "June_ADC_and_diameter_dispersion_check":june()}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
