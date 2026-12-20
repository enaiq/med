#!/usr/bin/env python3
"""Offline replay of published aggregates. Optional checks take local publisher/atlas files."""
from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import erfc, exp, lgamma, log, log1p, sqrt
from pathlib import Path
from struct import unpack_from
from unicodedata import normalize

WUXI_MEANS = json.loads('''{"linear":[[87.63,82.66,89.66],[83,70.36,90.38],[89.73,82.65,95.72]],"rbf":[[88.08,79.45,95.38],[80.13,73.55,92.47],[90.18,82.05,92.05]],"sigmoid":[[87.73,78.78,95.3],[83.29,72.77,84.21],[89.75,81.18,92.03]],"RF":[[87.79,80.82,93.69],[75.21,64.45,92.77],[88.25,80.09,93.31]]}''')
WUXI_SDS = json.loads('''{"linear":[[4.99,6.38,5.4],[4.08,7.59,3.45],[5.89,10.15,3.44]],"rbf":[[5.27,10.9,3.84],[3.13,9.96,3.37],[5.23,8.1,2.53]],"sigmoid":[[5.04,9.35,3.19],[4.72,7.97,4.21],[4.95,10.05,3.54]],"RF":[[4.69,9.1,4.58],[5.04,7.76,1.48],[5.37,11.24,3.28]]}''')
ROC_ROWS = json.loads('''[{"blue":[238,180,137,74,68,51,35,35,35,26,26,26,26,14,14,14,14,14,14,14,14,14,9,9,3,3,3,4,4,4,4,4,null,null,null,null,null,null,null],"red":[344,221,147,142,120,72,72,67,62,56,46,40,40,35,36,36,36,30,30,30,30,30,30,30,14,14,14,0,0,0,0,0,0,0,0,0,0,0,0],"green":[636,599,541,540,514,498,486,482,477,472,471,439,417,407,355,333,312,307,296,285,264,248,243,205,200,189,179,141,123,100,67,67,67,62,51,47,46,29,19]},{"blue":[61,61,61,30,null,null,null,0,0,0,0,0,0,0,0,null,null,null,null,null,null,null,479,479,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null],"red":[94,94,93,62,30,30,30,30,30,30,30,30,30,30,30,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],"green":[475,445,445,445,445,445,415,353,354,354,322,322,322,322,322,322,322,322,291,291,291,291,291,291,261,261,229,228,166,166,135,135,135,135,135,135,135,135,135]},{"blue":[93,93,29,29,29,29,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,null,null,null,null,null,null,null,null,null,null,null,null],"red":[156,156,93,93,93,93,60,31,31,31,31,31,31,31,31,31,31,31,31,31,31,31,31,31,31,null,null,31,31,31,31,31,31,31,31,31,31,31,31],"green":[441,409,346,346,313,313,282,250,250,218,218,218,155,155,124,124,124,124,124,124,124,124,93,93,60,31,31,0,0,0,0,0,0,0,0,0,0,0,0]},{"blue":[380,349,349,286,227,null,null,null,222,197,null,null,null,95,33,33,null,null,33,33,33,null,473,473,null,null,null,null,null,null,null,null,null,null,null,null,null,null,null],"red":[539,381,381,222,222,222,222,222,191,160,160,128,128,128,65,65,33,33,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1],"green":[666,666,666,634,508,508,508,508,412,412,412,412,412,412,381,381,318,318,318,254,254,254,254,254,254,254,222,222,222,222,222,160,160,127,127,127,97,97,64]},{"blue":[null,522,522,378,336,336,261,261,192,171,171,129,129,69,69,69,54,54,54,38,38,null,479,22,16,16,6,6,6,null,null,null,null,null,null,null,null,null,null],"red":[724,393,393,351,351,351,325,325,303,234,234,202,202,192,139,139,59,59,59,49,49,38,38,28,22,22,22,22,22,5,5,5,5,5,5,5,null,null,1],"green":[632,632,632,622,553,554,505,505,505,398,399,346,346,346,288,288,276,276,182,164,165,148,148,138,133,133,117,117,117,102,102,48,48,42,11,11,5,5,6]},{"blue":[609,342,342,173,173,173,99,99,82,71,71,50,50,39,29,29,29,29,29,29,29,14,14,475,475,null,null,null,8,7,null,null,null,null,null,null,null,null,null],"red":[598,465,465,413,316,316,231,231,110,87,87,19,18,13,13,13,13,13,7,7,7,7,7,7,7,7,7,7,3,2,3,3,3,3,3,3,3,3,3],"green":[604,570,540,540,540,508,508,477,415,414,414,382,382,318,286,286,286,286,286,286,286,286,286,255,222,222,192,192,161,160,160,160,160,97,97,65,65,34,34]}]''')

# Sun 2022, table 2; ordered source rows. A/B refer to MNI points, not patient records.
P = [(-14,18,-22),(12,-90,-8)]
REGION = [
    (0,"Frontal_Sup","L"), (1,"Occipital_Mid","R"),
    (1,"Caudate","L"), (1,"Caudate","L"), (0,"Putamen","L"),
    (1,"Thalamus","R"), (1,"Thalamus","R"),
    (1,"Temporal_Inf","L"), (1,"Temporal_Inf","R"), (1,"Temporal_Inf","R"),
    (1,"Cerebellum","L"), (1,"Cerebellum","L"),
    (1,"Cerebellum","R"), (1,"Cerebellum","R"), (1,"Cerebellum","R")
]
# Wu 2019, table 3: ordered cluster points and printed sizes. Label membership ignores hemisphere.
WU_COORDS = [(P[0],94164),(P[1],26585),((-30,40,-4),29),((-40,20,12),104),
             ((-54,10,42),33),((-36,-4,68),83),((-36,-32,74),42),
             ((36,-40,74),30),((4,-52,76),20)]
CLUSTER = [
    "Frontal_Mid Frontal_Sup Temporal_Inf Cingulum_Mid Postcentral Frontal_Sup_Medial Supp_Motor_Area Precentral Insula Fusiform Putamen Cerebellum Frontal_Inf_Orb Thalamus Pallidum".split(),
    "Occipital_Mid Calcarine Thalamus Temporal_Mid Lingual Calcarine Occipital_Sup Cuneus Occipital_Inf Caudate".split()
]
ATLAS_POINTS = [
    [(-14,18,-22),2111,"Frontal_Sup_Orb_L"], [(12,-90,-8),5022,"Lingual_R"],
    [(14,18,-22),2112,"Frontal_Sup_Orb_R"], [(-12,-90,-8),5021,"Lingual_L"],
    [(-12,12,6),7001,"Caudate_L"], [(14,0,16),7002,"Caudate_R"]
]

# Content derived from the printed aggregation, not image files.
SUN_PDF_SHA = "b7d82d0633200a7a05140e497fc790e29f42e24d9884c007bf0b09bae188c755"
ROC_IMG_SHA = "0555af5aba54fb8d3fa13ccf5eee354cc579e40a0be6d44967b73d388793ae58"
ATLAS_NII_SHA = "91e8ec62a293c2a28c8e7343f37abb978ab941c5e26fbc496945c66d073a2cd8"
ATLAS_TXT_SHA = "fc3aa3001131895e74898b1034a915a93d5dbc644167f02110e895c913f3860e"
# Order: top row then bottom row; x0,x1,y0,y1 in the 3969 by 1971 publisher figure object.
AXES = [(245,1309,72,835), (1539,2604,72,835), (2826,3891,72,835),
        (245,1309,1071,1836), (1539,2604,1071,1836), (2826,3891,1071,1836)]
PANELS = ["NC–PD","NC–MSA","NC–PSP","PSP–PD","PSP–MSA","MSA–PD"]

# Table 1: sizes, means, sample SDs, printed F and P.
ANOVA = [
    ("train_age",[24]*4,[61.3,65.6,64.1,66.6],[10.7,4.5,8.2,7.5],3.45,".098"),
    ("test_age",[16,16,10,16],[58.6,61.9,67.3,62.5],[10.7,8.1,10.7,4.3],3.07,".137"),
    ("train_UPDRS",[24]*3,[33.7,24.1,15.0],[16.7,16.2,10.6],5.60,".008"),
    ("test_UPDRS",[16,10,16],[38.5,26.0,17.0],[15.2,13.9,13.6],4.83,".012"),
    ("train_HY",[24]*3,[3.6,3.3,2.0],[.9,1.1,1.1],17.95,"<.001"),
    ("test_HY",[16,10,16],[2.9,3.3,1.7],[.7,.8,.5],13.06,".009")
]
SEX = [[[15,9],[15,9],[13,11],[10,14]],[[8,8],[5,11],[6,4],[10,6]]]
ABSTRACT_AGE = [("NC",60.2,10.5),("PSP",64.1,5.9),("MSA",65.0,9.2),("PD",64.7,6.3)]


def rnd(x, digits=8):
    return round(float(x), digits)


def h(x):
    return sha256(x).hexdigest()


def coords_result():
    n = Counter(k for k, _, _ in REGION)
    hits = [i+1 for i, (k, brain, _) in enumerate(REGION) if brain in CLUSTER[k]]
    alt = [i+1 for i, (k, brain, _) in enumerate(REGION)
           if brain not in CLUSTER[k] and brain in CLUSTER[1-k]]
    return {"published_points": [list(x) for x in P],
            "counts_per_point": [n.get(i,0) for i in range(len(P))],
            "row_numbers_per_point": [[i+1 for i,x in enumerate(REGION) if x[0]==k] for k in range(2)],
            "exact_older_cluster_rows": [i+1 for i,(xyz,_) in enumerate(WU_COORDS) if xyz in P],
            "older_cluster_sizes_of_matched_rows": [z for cz,z in WU_COORDS if cz in P],
            "older_other_cluster_rows_with_grid_hits": sum(xyz in P for xyz,_ in WU_COORDS[2:]),
            "same_point_cluster_label_compatible_rows_ignoring_side": hits,
            "correspondence_only_with_other_cluster_rows_ignoring_side": alt,
            "positive_x_labeled_left_rows": [i+1 for i,(k,_,s) in enumerate(REGION) if P[k][0]>0 and s=="L"],
            "fieldtrip_atlas_v4_local_snapshot": ATLAS_POINTS}


def num(x):
    return Q(Decimal(str(x)))


def count_options(frac, n):
    # Inclusive nearest-printing windows are conservative at the exact half-unit.
    half_width=Q(1,200)
    return [k for k in range(n+1) if abs(100*Q(k,n)-frac)<=half_width]


def wuxi():
    w = Q(22,48)
    rounded_tol = Q(1,100)
    hunit = rounded_tol/2
    table=[]
    for kind in WUXI_MEANS:
        for i,(M,S) in enumerate(zip(WUXI_MEANS[kind],WUXI_SDS[kind]), 1):
            a,e,p=map(num,M)
            sa,se,sp=map(num,S)
            weighted=w*e+(1-w)*p
            reverse=(1-w)*e+w*p
            diff=a-weighted
            lo=max(Q(0),(p-a-rounded_tol)/(p-e))
            hi=min(Q(1),(p-a+rounded_tol)/(p-e))
            sd_hi_given_w=w*(se+hunit)+(1-w)*(sp+hunit)
            sd_hi_any_w=max(z*(se+hunit)+(1-z)*(sp+hunit) for z in (lo,hi))
            optsA,optsE,optsP=[count_options(x,n) for x,n in [
                (a,48*500),(e,22*500),(p,26*500)]]
            assert all((optsA,optsE,optsP))
            feasible=[(u,v,u+v) for u,v in product(optsE,optsP) if u+v in optsA]
            table.append({"model":f"{kind}-{i}","public_mean_percent":M,"public_sd_pp":S,
                          "mean_acc_from_sp_and_se":rnd(weighted),"public_minus_implied_acc_pp":rnd(diff),
                          "joint_print_windows_fixed_weights":abs(diff)<=rounded_tol,
                          "joint_print_windows_reversed_labels":abs(a-reverse)<=rounded_tol,
                          "joint_print_windows_balanced_accuracy":abs(a-(e+p)/2)<=rounded_tol,
                          "integer_aggregate_grid_solutions_500_equal_repeats":len(feasible),
                          "mean_implied_alternative_fixed_weight_interval":[rnd(lo),rnd(hi)],
                          "printed_acc_sd_min":rnd(sa-hunit),
                          "acc_sd_max_within_sp_se_rounding_22_26":rnd(sd_hi_given_w),
                          "acc_sd_max_within_sp_se_rounding_any_mean_compatible_fixed_weight":rnd(sd_hi_any_w),
                          "sd_compatible_with_upper_bound_fixed_weight":sa-hunit<=sd_hi_given_w,
                          "sd_compatible_with_upper_bound_any_mean_compatible_fixed_weight":sa-hunit<=sd_hi_any_w})
    diff={}
    for kind in WUXI_MEANS:
        x,y=[next(e for e in table if e["model"]==f"{kind}-{k}") for k in (1,3)]
        diff[kind]=[rnd(y["public_mean_percent"][0]-x["public_mean_percent"][0]),
                    rnd(y["mean_acc_from_sp_and_se"]-x["mean_acc_from_sp_and_se"])]
    return {"positive":22,"negative":26,"equal_repetitions":500,
            "n_mean_closure":sum(r["joint_print_windows_fixed_weights"] for r in table),
            "n_reverse_closure":sum(r["joint_print_windows_reversed_labels"] for r in table),
            "n_balanced_closure":sum(r["joint_print_windows_balanced_accuracy"] for r in table),
            "n_integer_grid_closure":sum(r["integer_aggregate_grid_solutions_500_equal_repeats"]>0 for r in table),
            "combined_minus_radiomics_print_and_conditional_pp":diff,"rows":table}


def candidate_reads(seq, w, hh):
    chosen=[]
    previous=hh
    for i,v in enumerate(seq,1):
        if v is None or v>previous+18:
            continue
        previous=min(previous,v)
        chosen.append((Q(round(w*i/40),w),v))
    return chosen


def integrate(seq,w,hh):
    s=candidate_reads(seq,w,hh)
    horizontal,vertical=Q(5,w),Q(12,hh)
    # For each observed x,y, a monotonic ROC must be >= its lower reading to
    # the right of x+horizontal and <= its upper reading left of x-horizontal.
    low=hi=xlo=xhi=yl=Q(0)
    for x,k in s:
        near_right=min(Q(1),x+horizontal)
        near_left=max(Q(0),x-horizontal)
        low+=(near_right-xlo)*yl
        yl=max(yl,1-Q(k,hh)-vertical)
        hi+=(near_left-xhi)*min(Q(1),1-Q(k,hh)+vertical)
        xlo,xhi=near_right,near_left
    low+=(1-xlo)*yl
    hi+=1-xhi
    assert 0<=low<=hi<=1
    return (low,hi,len(s))


def roc():
    out=[]
    for ii,(p0,rect,raw) in enumerate(zip(PANELS,AXES,ROC_ROWS),1):
        x0,x1,y0,y1=rect
        vals={k:integrate(v,x1-x0,y1-y0) for k,v in raw.items()}
        sep=min(vals["red"][0],vals["blue"][0])-vals["green"][1]
        assert sep>0
        out.append({"plot":ii,"label":p0,"axes_xy":rect,"minimum_gap_to_green_upper":rnd(sep),
                    **{k:{"area_display_bound":[rnd(a),rnd(b)],"retained_columns":n}
                       for k,(a,b,n) in vals.items()}})
    return {"assigned_color_in_print":{"blue":"clinical","red":"radiomics","green":"combined"},
            "n_panels_green_display_area_below_both":len(out),"plots":out}


def beta_cf(a,b,x):
    # Continued fraction evaluated with modified Lentz, for incomplete beta.
    small=1e-300
    c=1.0
    d=1-(a+b)*x/(a+1)
    d=1/(d if abs(d)>small else small)
    f=d
    for m in range(1,300):
        for v in (m*(b-m)*x/((a+2*m-1)*(a+2*m)),
                  -(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))):
            d=1+v*d
            d=1/(d if abs(d)>small else small)
            c=1+v/c
            c=c if abs(c)>small else small
            factor=c*d
            f*=factor
        if abs(factor-1)<2e-14:
            return f
    raise ArithmeticError("incomplete beta did not converge")


def beta_inc(a,b,x):
    if x<=0: return 0.0
    if x>=1: return 1.0
    if x>(a+1)/(a+b+2):
        return 1-beta_inc(b,a,1-x)
    m=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    return m*beta_cf(a,b,x)/a


def f_tail(f,dfs):
    a,b=dfs
    return beta_inc(b/2,a/2,b/(b+a*f))


def anova():
    out={}
    for key,n,mu,s,f,p in ANOVA:
        N=sum(n)
        df=(len(n)-1,N-len(n))
        n_pairs=[(n[i]*n[j],abs(mu[i]-mu[j])) for i,j in combinations(range(len(n)),2)]
        b=sum(k*z*z for k,z in n_pairs)/N
        blo=sum(k*max(0,z-.1)**2 for k,z in n_pairs)/N
        bhi=sum(k*(z+.1)**2 for k,z in n_pairs)/N
        w=sum((k-1)*z*z for k,z in zip(n,s))
        wlo=sum((k-1)*(z-.05)**2 for k,z in zip(n,s))
        whi=sum((k-1)*(z+.05)**2 for k,z in zip(n,s))
        implied=b*df[1]/(w*df[0])
        flo,fhi=blo*df[1]/(whi*df[0]),bhi*df[1]/(wlo*df[0])
        out[key]={"df":df,"public_F_P":[f,p],"replayed_F_P":[rnd(implied),rnd(f_tail(implied,df),12)],
                  "conservative_F_range_from_rounded_group_moments":[rnd(flo),rnd(fhi)],
                  "published_F_P_transform_with_rounding":[rnd(f_tail(f+.005,df),12),rnd(f_tail(f-.005,df),12)],
                  "F_print_in_moment_interval":flo<=f+.005 and f-.005<=fhi}
    a,b=ANOVA[:2]
    pooled=[]
    for k,(label,mean,S) in enumerate(ABSTRACT_AGE):
        n,N=a[1][k],b[1][k]
        v,V=a[2][k],b[2][k]
        s,T=a[3][k],b[3][k]
        m=(n*v+N*V)/(n+N)
        s=sqrt(((n-1)*s*s+(N-1)*T*T+n*(v-m)**2+N*(V-m)**2)/(n+N-1))
        pooled.append({"group":label,"pub_abstract":[mean,S],"from_table":[rnd(m),rnd(s)],
                       "mean_rounding_overlap":abs(m-mean)<=.100000001})
    sex=[]
    for rows in SEX:
        N=sum(sum(row) for row in rows)
        sums=list(map(sum,zip(*rows)))
        value=sum((datum-sum(row)*sums[j]/N)**2/(sum(row)*sums[j]/N)
                  for row in rows for j,datum in enumerate(row))
        # Closed-form chi-square survival function for three degrees of freedom.
        P=erfc(sqrt(value/2))+2*sqrt(value/2)*exp(-value/2)/sqrt(3.141592653589793)
        sex.append([rnd(value),rnd(P)])
    return {"groups_comparisons":out,"pooled_age":pooled,"pearson_chi_square_sex":sex}


def z_rows():
    out=[]
    for paper,left,right in [("Sun2022",1.71,2.85),("Sun2022_non_significant_control",.59,.83),
                             ("Li2024_radiomics",1.31,2.96),("Li2024_SUVR",1.22,3.23)]:
        p=lambda val: erfc(val/sqrt(2))
        out.append({"scope":paper,"z_printed":[left,right],"two_sided_p_at_lower_z":rnd(p(left)),
                    "one_sided_p_at_lower_z":rnd(p(left)/2),
                    "lower_z_rounded_two_sided_range":[rnd(p(left+.005)),rnd(p(left-.005))],
                    "upper_z_two_sided_p":rnd(p(right))})
    return out


def verify_pdf(path):
    from io import BytesIO
    import fitz
    import numpy as np
    from PIL import Image
    raw=Path(path).read_bytes()
    assert h(raw)==SUN_PDF_SHA
    with fitz.open(stream=raw, filetype="pdf") as d:
        t=normalize("NFKC",d[3].get_text())
        t=t[t.index("表2"):t.index("表3")].replace("−","-")
        nums=[int(a.strip()) for a in t.splitlines() if a.strip().removeprefix("-").isdigit()]
        assert len(nums)==45
        assert list(zip(nums[0::3],nums[1::3],nums[2::3]))==[P[k] for k,_,_ in REGION]
        figs=[d.extract_image(z[0])["image"] for z in d[3].get_images()]
        raw,=[f for f in figs if h(f)==ROC_IMG_SHA]
    a=np.asarray(Image.open(BytesIO(raw)).convert("RGB"),dtype=np.int16)
    assert a.shape==(1971,3969,3)
    for rect,ref in zip(AXES,ROC_ROWS):
        x0,x1,y0,y1=rect
        b=a[y0:y1+1,x0:x1+1]
        for name,ch,other in [("blue",2,[0,1]),("red",0,[1,2]),("green",1,[0,2])]:
            mask=(b[:,:,ch]-b[:,:,other].max(axis=2))>14
            obs=[]
            for f in np.linspace(.025,.975,39):
                x=int(round((x1-x0)*f))
                ys=np.where(mask[:,max(0,x-3):x+4].sum(axis=1)>=3)[0]
                obs.append(int(ys[0]) if len(ys) else None)
            assert obs==ref[name],(rect,name)


def verify_atlas(nifti, labels):
    b=Path(nifti).read_bytes()
    t=Path(labels).read_bytes()
    assert h(b)==ATLAS_NII_SHA and h(t)==ATLAS_TXT_SHA
    lookup={int(end):middle for _,middle,end in [v.split() for v in t.decode().splitlines() if v.strip()]}
    end="<" if unpack_from("<i",b)[0]==348 else ">"
    assert unpack_from(end+"i",b)[0]==348
    assert unpack_from(end+"h",b,70)[0]==4
    assert unpack_from(end+"f",b,108)[0]==352.0
    assert unpack_from(end+"12f",b,280)==(-2.0,0.0,0.0,90.0,0.0,2.0,0.0,-126.0,0.0,0.0,2.0,-72.0)
    for (x,y,z),nn,label in ATLAS_POINTS:
        i,j,k=(90-x)//2,(y+126)//2,(z+72)//2
        v=unpack_from(end+"h",b,352+2*(i+91*(j+109*k)))[0]
        assert v==nn and lookup[v]==label


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--sun-pdf")
    p.add_argument("--aal-nifti")
    p.add_argument("--aal-labels")
    a=p.parse_args()
    if a.sun_pdf: verify_pdf(a.sun_pdf)
    if a.aal_nifti or a.aal_labels:
        if not (a.aal_nifti and a.aal_labels): p.error("both atlas files are required")
        verify_atlas(a.aal_nifti,a.aal_labels)
    out={"sun_2022_coordinate_lineage":coords_result(),"sun_2022_figure2":roc(),
         "wu_2019_external_test2":wuxi(),"sun_2022_table1":anova(),"comparison_p_fingerprints":z_rows()}
    assert out["wu_2019_external_test2"]["n_mean_closure"]==4
    assert out["wu_2019_external_test2"]["n_integer_grid_closure"]==4
    assert out["sun_2022_coordinate_lineage"]["counts_per_point"]==[2,13]
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
