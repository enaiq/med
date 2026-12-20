#!/usr/bin/env python3
"""Offline reproduction from printed aggregates; Python 3 and SciPy."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, comb, erfc, sqrt
from statistics import median
import json
from scipy.stats import chi2, t as student

def rounded(v,s,d): 
    h=F(1,2*10**d); a=F(s)
    return a-h<=v<a+h

def roc_area(vertices):
    return sum((x1-x0)*(y1+y0)/2 for (x0,y0),(x1,y1) in zip(vertices,vertices[1:]))

def roc():
    P,N=22,26
    observed=[
      ("EI",".981",".962",".909"),("FHVD",".904",".962",".864"),
      ("CMW",".985",".962",".909"),("CVD",".914",".885",".818"),
      ("CCD",".900",".923",".864"),("THW",".946",".923",".818"),
      ("ZEI",".917",".885",".818"),("CH",".886",".923",".818")]
    out=[]
    for name,ar,se,sp in observed:
        def fit(d,s): return [k for k in range(d+1) if rounded(F(k,d),s,3)]
        assert not fit(P,se) and not fit(N,sp)
        assert len(fit(N,se))==len(fit(P,sp))==1
        tn=fit(N,se)[0];tp=fit(P,sp)[0]
        v=[d for d in range(2*P*N+1) if rounded(F(d,2*P*N),ar,3)]
        assert v
        out.append({"marker":name,"printed_AUC_Se_Sp":[ar,se,sp],
              "candidates_printed_Se_with_iNPH22":fit(P,se),
              "candidates_printed_Sp_with_HC26":fit(N,sp),
              "disease_positive_TP_FN_TN_FP":[tp,P-tp,tn,N-tn],
              "disease_positive_Se_Sp":[float(F(tp,P)),float(F(tn,N))],
              "twice_win_count_compatible_with_AUC_including_ties":v})
    q=[(F(x,P),F(y,N)) for x,y in [(0,0),(0,22),(4,22),(4,24),(11,24),(12,26),(22,26)]]
    a=roc_area(q)
    flip=[(1-y,1-x) for x,y in reversed(q)]
    assert a==roc_area(flip)==F(541,572)
    assert rounded(a,".946",3)
    # Original Fig. 3 aggregate line centers already transcribed; no image input.
    # For diagonals: known abscissa u=4/22 is vertical at red y=111.
    # The last red rising segment uses linear interpolation between y=24/26 and 1.
    # These segments remain readily identifiable under one-pixel axis perturbations.
    axes=(170.5,1037.5,892.5,25.5) # x0,x100,y0,y100, on 1102×1014 image
    sample=[
        {"color":"blue_EI","axis":"x","fixed":111,"pixel":210.187,"ratio":F(1,22)},
        {"color":"blue_EI","axis":"y","fixed":182,"pixel":192.563,"ratio":F(21,26)},
        {"color":"blue_EI","axis":"y","fixed":230,"pixel":92.827,"ratio":F(24,26)},
        {"color":"blue_EI","axis":"y","fixed":260,"pixel":58.559,"ratio":F(25,26)},
        {"color":"red_THW","axis":"x","fixed":111,"pixel":327.839,"ratio":F(4,22)},
        {"color":"red_THW","axis":"y","fixed":192,"pixel":158.995,"ratio":F(22,26)},
        {"color":"red_THW","axis":"y","fixed":452,"pixel":92.041,"ratio":F(24,26)}]
    corners=[tuple(a+b for a,b in zip(axes,x)) for x in product((-1,1),repeat=4)]
    def expected(z,ax):
        x0,x1,y0,y1=ax;k=float(z["ratio"])
        return x0+k*(x1-x0) if z["axis"]=="x" else y0-k*(y0-y1)
    chart=[]
    for z in sample:
        exact=expected(z,axes); dy=abs(exact-z["pixel"])
        worst=max(abs(expected(z,ax)-z["pixel"]) for ax in corners)
        wrong=[abs(expected(dict(z,ratio=F(k,26 if z["axis"]=="x" else 22)),ax)-z["pixel"])
                for ax in corners for k in range(27 if z["axis"]=="x" else 23)]
        chart.append(dict(z,ratio=str(z["ratio"]),predicted=exact,abs_error_px=dy,
                          max_error_under_1px_axis_corners=worst,
                          nearest_swapped_grid_min_abs_error_px_at_corners=min(wrong)))
    x0,x1,y0,y1=axes
    diag=[]
    for y,x in [(70,616.806),(50,628.615),(40,634.693)]:
        yy=(y0-y)/(y0-y1)
        ff=(yy-24/26)/(1-24/26)
        e=x0+(11+ff)*(x1-x0)/22
        diag.append({"y":y,"observed_x":x,"predicted_x_THW":e,"abs_error_px":abs(e-x)})
    assert max(s["abs_error_px"] for s in chart)<1
    return {"n_cases_iNPH_and_healthy_controls":[P,N],"table3":out,
        "THW_Figure3_healthy_positive_vertices":[[str(x),str(y)] for x,y in q],
        "THW_vertices_with_disease_positive":[[str(x),str(y)] for x,y in flip],
        "THW_Figure3_auc_exact":str(a),"THW_Figure3_auc_float":float(a),
        "Figure3_original_dimensions":[1102,1014],"axis_endpoints":axes,
        "native_curve_checkpoints":chart,"THW_right_diagonal_checkpoints":diag}

def moments(n,m,s,L,scale=1):
    """Compatible integer sums and sum of squares on a unit or half-unit scale."""
    m=F(m)*scale;s=F(s)*scale;h=F(scale,200);b=F(scale,2000)
    for S in range(ceil(n*(m-h)),ceil(n*(m+h))):
        center=F(S*S,n)
        for Q in range(ceil(center+(n-1)*max(s-b,0)**2),ceil(center+(n-1)*(s+b)**2)):
            if Q%2==S%2 and 0<=S<=L*n and S<=Q<=L*S:
                yield S,Q

def hist(n,S,Q,L):
    """Enumerate anonymous frequency tables with these moments, not patient records."""
    if L==0:
        if S==0 and Q==0: yield (n,)
        return
    for k in range(min(n,S//L,Q//(L*L))+1):
        nn,s,q=n-k,S-L*k,Q-L*L*k
        if q<s or s>nn*(L-1) or q>(L-1)*s or (nn and q*nn<s*s):
            continue
        for y in hist(nn,s,q,L-1):
            yield (*y,k)

@lru_cache(maxsize=None)
def hist_exists(n,S,Q,L):
    if not n or not L:
        return S==Q==0
    if S<0 or Q<S or S>L*n or Q>L*S:
        return False
    if S==0:
        return Q==0
    low,r=divmod(S,n)
    high,h=divmod(S,L)
    if Q<n*low**2+r*(2*low+1) or Q>high*L**2+h**2:
        return False
    return any(hist_exists(n-j,S-j*L,Q-j*L*L,L-1)
               for j in range(min(n,S//L,Q//(L*L))+1))

def p_mw(a,b):
    n,m=sum(a),sum(b);cs=[x+y for x,y in zip(a,b)];N=n+m
    u2=sum(ai*(2*sum(b[:i])+b[i]) for i,ai in enumerate(a))
    var=n*m/12*(N+1-sum(x**3-x for x in cs)/(N*(N-1)))
    z=max(0,(abs(u2-n*m)/2-.5))/sqrt(var)
    dp={(0,0):1}; prefix=0
    for k in cs:
        rr=2*prefix+k+1;prefix+=k;tmp={}
        for (used,rank),ways in dp.items():
            for j in range(min(k,n-used)+1):
                ind=(used+j,rank+j*rr)
                tmp[ind]=tmp.get(ind,0)+ways*comb(k,j)
        dp=tmp
    D=comb(N,n)
    H=[(rs-n*(n+1),w) for (nn,rs),w in dp.items() if nn==n]
    assert sum(w for u,w in H)==D
    exact=sum(w for u,w in H if abs(u-n*m)>=abs(u2-n*m))/D
    doubled=min(1,2*min(sum(w for u,w in H if u<=u2),sum(w for u,w in H if u>=u2))/D)
    return (u2/2,erfc(z/sqrt(2)),exact,doubled)

def moment_checks():
    rows=[("gait","2.61",".608","3.77",".430",4,".044"),
          ("cognition","2.61",".778","3.81",".402",4,".001"),
          ("urinary","2.56",".922","4.00",".000",4,"<.001"),
          ("total","7.78","1.665","11.58",".643",12,"<.001"),
          ("MMSE","16.89","6.370","28.31","1.517",30,"<.001")]
    ds={}
    for scale in (1,2):
        out=[]; nA=[];nB=[]
        for name,u,s,v,w,L,p0 in rows:
            A={n:list(moments(n,u,s,L*scale,scale)) for n in range(2,23)}
            B={n:list(moments(n,v,w,L*scale,scale)) for n in range(2,27)}
            pa={n for n,k in A.items() if k};pb={n for n,k in B.items() if k}
            z={"item":name,"case_mean_sd":[u,s],"control_mean_sd":[v,w],"printed_table_1_p":p0,
               "case_n_from_moments":sorted(pa),"HC_n_from_moments":sorted(pb),
               "case_n18_sum_and_sumsq_pairs_scaled":A[18],
               "HC_n26_sum_and_sumsq_pairs_scaled":B[26]}
            assert any(hist_exists(18,S,Q,L*scale) for S,Q in A[18])
            assert any(hist_exists(26,S,Q,L*scale) for S,Q in B[26])
            if L==4 or (L==12 and scale==1):
                hs=[h for S,Q in A[18] for h in hist(18,S,Q,L*scale)]
                cs=[h for S,Q in B[26] for h in hist(26,S,Q,L*scale)]
                vals=[p_mw(h,c) for h,c in product(hs,cs)]
                z.update({"frequencies_feasible_counts_for_n18_and_n26":[len(hs),len(cs)],
                   "Mann_Whitney_ranges":{k:[min(v),max(v)] for k,v in zip(
                    ["U","tied_normal_with_continuity_P",
                     "permutation_absolute_two_sided_P","permutation_double_min_tail_P"],zip(*vals))}})
            out.append(z);nA.append(pa);nB.append(pb)
        common=[sorted(set.intersection(*nA)),sorted(set.intersection(*nB))]
        assert common==[[18],[26]]
        ds["integer_step" if scale==1 else "half_point_step"]={"common_n_by_group":common,"rows":out}
    return ds

def correlation_checks():
    p=[("ZEI—urinary",.50,.034),("FHVD—urinary",.51,.029),
       ("CH—urinary",.55,.018),("CH—total",.48,.042),("CCD—total",.48,.044),
       ("CCD—MMSE",.49,.039)]
    def f(r,df):return float(2*student.sf(r*sqrt(df/(1-r*r)),df))
    out=[]
    for lab,r,pv in p:
        can=[n for n in range(3,23) if f(r+.005,n-2)<pv+.0005 and f(r-.005,n-2)>=pv-.0005]
        assert can==[18]
        out.append({"pair":lab,"published_abs_r_and_p":[r,pv],"possible_n_t_approximation":can,
                    "P_at_center_n18":f(r,16),"P_at_center_n22":f(r,20)})
    return out

def age_alternative_t_reference():
    def pv(z,df):return float(2*student.sf(z,df))
    out=[]
    for n1,n2 in [(22,26),(18,26)]:
        m=(75.86,70.31);s=(7.85,5.87)
        vd0=((s[0]-.005)**2/n1,(s[1]-.005)**2/n2)
        vd1=((s[0]+.005)**2/n1,(s[1]+.005)**2/n2)
        df_min=sum(vd0)**2/(vd1[0]**2/(n1-1)+vd1[1]**2/(n2-1))
        df_max=sum(vd1)**2/(vd0[0]**2/(n1-1)+vd0[1]**2/(n2-1))
        d=m[0]-m[1]
        t0=(d-.01)/sqrt(sum(vd1));t1=(d+.01)/sqrt(sum(vd0))
        out.append({"n":[n1,n2],"Welch_p_safely_enclosed_for_rounding":[pv(t1,df_max),pv(t0,df_min)],
                    "df_enclosure_for_Welch":[df_min,df_max]})
    return out

def xu_controls():
    # 62 cases, four terms and intercept leave 57 residual degrees of freedom.
    b,se,L,H=-19.857,5.908,-31.688,-8.026
    lim=((H-L-.001)/(2*se+.001),(H-L+.001)/(2*se-.001))
    match=[df for df in range(1,101) if lim[0]<=student.ppf(.975,df)<=lim[1]]
    assert match==[57]
    q=student.ppf(.975,57)
    t=b/se
    r=-.407
    tr=r*sqrt(57/(1-r*r))
    n=62
    def means_possible(s):
        m=F(s);h=F(1,200)
        return list(range(ceil(n*(m-h)),ceil(n*(m+h))))
    sm=[means_possible(s) for s in ("2.45","2.37","1.53","6.35","19.58")]
    assert sum(p[0] for p in sm[:3])==sm[3][0]
    xx=98*(42*19-20*17)**2/(62*36*59*39)
    return {"reported_n_iNPH_and_HC":[62,36],"ordinary_df_95CI_compatible":match,
            "regression_gBOLD_t_from_B_SE":float(t),
            "regression_gBOLD_CI95_using_df57":[float(b-q*se),float(b+q*se)],
            "regression_gBOLD_P_from_B_SE":float(2*student.sf(abs(t),57)),
            "partial_r_MMSE_P_from_printed_abs_r_and_df57":float(2*student.sf(abs(tr),57)),
            "candidate_iNPH_integer_score_sums":sm,"control_iNPHGS_tabulated_all_domains":0,
            "case_control_sex_Pearson_chi2":xx,"case_control_sex_Pearson_p":float(chi2.sf(xx,1))}

results={"huang_table3_and_ROC":roc(),"huang_table1_moments_and_rank_tests":moment_checks(),
         "huang_Spearman_sample_size_fingerprint":correlation_checks(),
         "huang_age_parametric_scenario_only":age_alternative_t_reference(),
         "xu_2026_public_controls":xu_controls()}
print(json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True))
