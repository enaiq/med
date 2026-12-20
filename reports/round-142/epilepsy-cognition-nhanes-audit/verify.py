#!/usr/bin/env python3
"""R142: offline aggregate reproduction for Ge 2026 and Han 2026.
No source datasets, individual rows, images, downloads, or network dependencies.
"""
from fractions import Fraction as F
from math import erfc, exp, factorial, pi, sqrt
from itertools import product
import json

# Ge, print pp. 96–97, Table 1. Integer counts inferred from the displayed
# percentage and each printed column total, not from a participant file.
CATEGORY = {
  "sex": [
    [
      106,
      84
    ],
    [
      50,
      42
    ],
    0.052,
    0.819
  ],
  "race": [
    [
      21,
      15,
      88,
      41,
      25
    ],
    [
      11,
      12,
      33,
      30,
      6
    ],
    8.816,
    0.066
  ],
  "marriage": [
    [
      111,
      69,
      10
    ],
    [
      45,
      44,
      3
    ],
    3.601,
    0.165
  ],
  "education": [
    [
      27,
      51,
      66,
      46
    ],
    [
      38,
      28,
      17,
      9
    ],
    32.21,
    0.0005
  ],
  "income": [
    [
      46,
      144
    ],
    [
      29,
      63
    ],
    1.697,
    0.193
  ],
  "job": [
    [
      37,
      5,
      148
    ],
    [
      9,
      3,
      80
    ],
    4.285,
    0.117
  ],
  "smoking": [
    [
      21,
      169
    ],
    [
      12,
      80
    ],
    0.238,
    0.626
  ],
  "drinking": [
    [
      131,
      59
    ],
    [
      53,
      39
    ],
    3.515,
    0.061
  ],
  "hypertension": [
    [
      118,
      72
    ],
    [
      65,
      27
    ],
    1.988,
    0.159
  ],
  "diabetes": [
    [
      46,
      144
    ],
    [
      26,
      66
    ],
    0.535,
    0.465
  ],
  "chd": [
    [
      20,
      170
    ],
    [
      14,
      78
    ],
    1.286,
    0.257
  ],
  "cvd_history": [
    [
      84,
      106
    ],
    [
      45,
      47
    ],
    0.552,
    0.457
  ],
  "sleep": [
    [
      69,
      121
    ],
    [
      20,
      72
    ],
    6.098,
    0.014
  ]
}
N_H, N_L = 92,190
POS_SIG = {"education":0.0005,"exercise":0.030,"sleep":0.014,
           "vitamin_D":0.032,"uric_acid":0.0005,"NfL":0.013,"race":0.066,"drinking":0.061}
FIG_ONE_FEATURES=set(POS_SIG)
TEXT_RETAINED={"uric_acid","NfL","vitamin_D","exercise","education","drinking"}

def sf(x,df):
    q=x/2
    if df%2==0: return exp(-q)*sum(q**i/factorial(i) for i in range(df//2))
    s=erfc(sqrt(q));tmp=2*sqrt(q/pi)*exp(-q)
    for i in range((df-1)//2):
        s+=tmp;tmp*=q/(i+1.5)
    return s

def rounded(x,text):
    s=str(text)
    half=F(1,2*10**len(s.partition(".")[2]))
    return F(s)-half <= x < F(s)+half

def all_matches(n, p):
    return [k for k in range(n+1) if rounded(F(k,n),p)]

def catrows():
    out={}
    for name,(lo,hi,printed,p) in CATEGORY.items():
        assert sum(lo)==N_L and sum(hi)==N_H
        X=0.0
        for a,b in zip(lo,hi):
            e1=(a+b)*N_L/(N_H+N_L);e2=(a+b)*N_H/(N_H+N_L)
            X+=(a-e1)**2/e1+(b-e2)**2/e2
        pv=sf(X,len(lo)-1)
        out[name]={"pearson_chisq":X,"df":len(lo)-1,"pearson_p":pv,
          "printed_chisq":f"{printed:.3f}","printed_p":"<0.001" if p<0.001 else f"{p:.3f}",
          "chi_matches":rounded(F(X),f"{printed:.3f}"),
          "p_matches":pv<.001 if p<.001 else rounded(F(pv),f"{p:.3f}")}
    return out

def age_bounds():
    cases=[("overall",282,71.19,6.61),("normal",190,70.87,6.56),("impaired",92,71.86,6.71)]
    minw,maxw=14793.649452,384147.9949
    B={}
    for label,n,m,s in cases:
        a=m-.005
        pop=(75-a)*(a-60)
        # For positive weights bounded by m_w,M_w:
        # sum(w_i^2) <= (m_w+M_w)*sum(w_i)-n*m_w*M_w.
        # Maximizing the right side divided by sum(w_i)^2 over the weight sum gives B.
        K=(maxw+minw)**2/(4*n*maxw*minw)
        B[label]={"n":n,"printed_mean_sd":[m,s],"SD_rounded_lower":s-.005,
          "aggregate_age_upper_range":[60,75],"unweighted_sample_SD_upper":sqrt(pop*n/(n-1)),
          "positive_weighted_population_SD_upper":sqrt(pop),
          "weight_ratio_normalized_squares_upper":K,
          "WTSSNH2Y_reliability_denominator_SD_upper":sqrt(pop/(1-K)),
          "unweighted_needed_max_age_lower":a+(n-1)/n*(s-.005)**2/(a-60)}
    mu=(190*70.87 +92*71.86)/282
    var=(189*6.56**2+91*6.71**2 +190*(70.87-mu)**2+92*(71.86-mu)**2)/281
    return {"documented_positive_weight_endpoints":[minw,maxw],"rows":B,
            "unweighted_pooling_of_displayed_group_centers":[mu,sqrt(var)]}

def roc_figure():
    # The fig 4 plot and axes are aggregate only; recorded coordinates are
    # for the indicated viewport of the original p. 99, with origin at top left.
    x0,x1,y0,y1=162,576,479,65
    x,y,e=260,164,3
    fpr_lower=F(x-e-(x0+e),(x1+e)-(x0+e))
    tpr_upper=F(y0+e-(y-e),(y0+e)-(y1+e))
    slots={}
    for key,sp,se in (("as_text","0.804","0.781"),("if_swapped","0.781","0.804")):
        U=1-F(sp)+F(1,2000)
        L=F(se)-F(1,2000)
        slots[key]={"fpr_upper":float(U),"tpr_lower":float(L),
                    "right_of_text_and_below_text":fpr_lower>U and tpr_upper<L}
    return {"original_Fig4_viewport_PDF_points":[96,356,280,528],"render_scale":3.5,
        "viewport_px":[644,602],"axis_px":[x0,x1,y0,y1],"monotone_comparison_black_point_px":[x,y],
        "per_position_px_uncertainty":e,"plot_FPR_lower":float(fpr_lower),"plot_TPR_upper":float(tpr_upper),
        "text_candidates":slots,"printed_x_axis":"Specificity (%)", "printed_pAUC_numbers":[80.4,78.1]}

def auc_places(cases,controls,scores):
    m,n=sum(cases),sum(controls)
    P=lambda x,y:F(1) if x>y else F(1,2) if x==y else F(0)
    V=[sum((P(a,b)*c for c,b in zip(controls,scores)),F(0))/n for a in scores]
    W=[sum((P(b,a)*c for c,b in zip(cases,scores)),F(0))/m for a in scores]
    return sum((b*c for b,c in zip(V,cases)),F(0))/m,V,W

def delong(c,n,a,b):
    A,V,W=auc_places(c,n,a);B,X,Y=auc_places(c,n,b);delta=A-B
    def var(counts,u,v):
        m=sum(counts)
        return sum((k*(x-y-delta)**2 for k,x,y in zip(counts,u,v)),F(0))/(m*(m-1))
    se=sqrt(var(c,V,X)+var(n,W,Y))
    z=float(delta)/se
    return {"z":z,"two_sided_p":erfc(abs(z)/sqrt(2))}

def lin_solve(A,B):
    M=[list(row)+[rhs] for row,rhs in zip(A,B)]
    for k in range(3):
        j=max(range(k,3),key=lambda j:abs(M[j][k]))
        M[k],M[j]=M[j],M[k]
        d=M[k][k]
        M[k]=[x/d for x in M[k]]
        for j in range(3):
            if j!=k:
                a=M[j][k]
                M[j]=[x-a*y for x,y in zip(M[j],M[k])]
    return [row[-1] for row in M]

def logit(c,n):
    X=[(1,0,0),(1,1,0),(1,0,1),(1,1,1)]
    b=[0.0]*3
    for k in range(20):
        mean=[1/(1+exp(-sum(a*b0 for a,b0 in zip(row,b)))) for row in X]
        w=[p*(1-p)*(h+l) for p,h,l in zip(mean,c,n)]
        u=[h-p*(h+l) for p,h,l in zip(mean,c,n)]
        I=[[sum(w0*z[i]*z[j] for w0,z in zip(w,X)) for j in range(3)] for i in range(3)]
        g=[sum(e*z[i] for e,z in zip(u,X)) for i in range(3)]
        b=[a+c1 for a,c1 in zip(b,lin_solve(I,g))]
    out=[]
    for i in (1,2):
        se=sqrt(lin_solve(I,[float(i==j) for j in range(3)])[i])
        q=1.959963984540054
        out.append({"OR":exp(b[i]),"wald_CI":[exp(b[i]-q*se),exp(b[i]+q*se)],
                    "wald_p":erfc(abs(b[i])/se/sqrt(2))})
    return out

def han():
    m,n=42,16
    trunc_one=lambda v,d:F((1000*v)//d,10)
    univariate=[("education","71.40","68.70"),("medication","47.60","87.50")]
    data={}
    for name,se,sp in univariate:
        # One decimal downward display (then add a trailing zero) recovers all six printed rates.
        T=[k for k in range(m+1) if trunc_one(k,m)==F(se)]
        FP=[n-k for k in range(n+1) if trunc_one(k,n)==F(sp)]
        assert len(T)==len(FP)==1
        data[name]=(T[0],FP[0])
    solutions=[]
    e,f=data["education"];a,b=data["medication"]
    for i,j in product(range(max(0,e+a-m),min(e,a)+1),range(max(0,f+b-n),min(f,b)+1)):
        c=(m-e-a+i,e-i,a-i,i); d=(n-f-b+j,f-j,b-j,j)
        # Strictly positive printed effects, medication coefficient > education coefficient.
        for thresh in range(5):
            tp,tn=sum(c[thresh:]),sum(d[:thresh])
            if trunc_one(tp,m)==F("83.30") and trunc_one(tn,n)==F("62.50"):
                solutions.append((c,d))
    assert len(solutions)==1
    c,d=solutions[0]; joint=(0,1,2,3);Edu=(0,1,0,1);Med=(0,0,1,1)
    # Only derived aggregate statistics are released; no reconstructed cross-table is returned.
    return {"printed_sample_sizes":[m,n],"solutions_by_anonymous_count_enumeration":len(solutions),
            "AUC_education_medication_joint":[float(auc_places(c,d,s)[0]) for s in (Edu,Med,joint)],
            "DeLong_joint_versus_education":delong(c,d,joint,Edu),
            "DeLong_joint_versus_medication":delong(c,d,joint,Med),
            "two_factor_plain_logistic":logit(c,d),
            "display_rule":"truncate to one decimal percentage, pad a trailing zero"}
G={"first_screened":547,"excluded":[144,13,52,56],"retained":282}
C=catrows()
B=age_bounds()
R={"Ge": {
    "participant_flow":G,"case_counts":[N_H,N_L],"prevalence":N_H/(N_H+N_L),
    "ordinary_Pearson_from_displayed_counts":C,
    "candidate_ordinary_threshold_counts_as_printed": {"TP":all_matches(N_H,"0.781"),"TN":all_matches(N_L,"0.804")},
    "candidate_ordinary_threshold_counts_swapped": {"TP":all_matches(N_H,"0.804"),"TN":all_matches(N_L,"0.781")},
    "age_screening_bounds":B,"ROC_geometry":roc_figure(),
    "p_lt_0_05_Table1":sorted(x for x,p in POS_SIG.items() if p<.05),
    "p_lt_0_10_Table1":sorted(x for x,p in POS_SIG.items() if p<.10),
    "figure1_labels":sorted(FIG_ONE_FEATURES),"listed_six_retained":sorted(TEXT_RETAINED),
    "ordinary_HL_chisq_P_if_df8":sf(7.781,8)
    },"Han_positive_control":han()}
assert all(a["chi_matches"] and a["p_matches"] for a in C.values())
assert B["rows"]["impaired"]["WTSSNH2Y_reliability_denominator_SD_upper"]<6.705
assert B["rows"]["overall"]["unweighted_sample_SD_upper"]<6.605
assert R["Ge"]["ROC_geometry"]["text_candidates"]["as_text"]["right_of_text_and_below_text"]
assert R["Ge"]["ROC_geometry"]["text_candidates"]["if_swapped"]["right_of_text_and_below_text"]
assert R["Ge"]["p_lt_0_10_Table1"]==R["Ge"]["figure1_labels"]
assert G["first_screened"]-sum(G["excluded"])==G["retained"]
assert [round(x,3) for x in R["Han_positive_control"]["AUC_education_medication_joint"]]==[.701,.676,.774]
assert [round(x["OR"],3) for x in R["Han_positive_control"]["two_factor_plain_logistic"]]==[4.788,5.421]
assert round(R["Han_positive_control"]["DeLong_joint_versus_medication"]["z"],3)==2.426
print(json.dumps(R,ensure_ascii=False,sort_keys=True,indent=2))
