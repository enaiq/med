#!/usr/bin/env python3
"""Offline checks of published aggregate tables only; Python 3 standard library."""
from fractions import Fraction as F
from itertools import product,combinations
from math import comb,sqrt,erfc,exp,log,pi
from statistics import NormalDist

def pz(z): return erfc(abs(z)/sqrt(2))
def chi(df, x):
    if df==1:return pz(sqrt(x))
    if df==2:return exp(-x/2)
    if df==3:return pz(sqrt(x))+sqrt(2*x/pi)*exp(-x/2)
    return None

def allocation(cols,n,prefix=()):
    if len(cols)==1:
        if 0<=n<=cols[0]:yield prefix+(n,)
    else:
        for a in range(max(0,n-sum(cols[1:])),min(cols[0],n)+1):
            yield from allocation(cols[1:],n-a,prefix+(a,))

def matrix2(x,y):
    cols=[a+b for a,b in zip(x,y)]
    n=sum(x);m=sum(y); N=n+m
    ex=[c*n/N for c in cols]
    ey=[c*m/N for c in cols]
    v=sum((a-e)**2/e for a,e in zip(x,ex))+sum((a-e)**2/e for a,e in zip(y,ey))
    case=[comb(c,i) for c,i in zip(cols,x)]
    from math import prod
    obs=prod(case); den=comb(N,n)
    f=sum(w for xx in allocation(cols,n) if (w:=prod(comb(c,a) for c,a in zip(cols,xx)))<=obs)/den
    out={'pearson':v,'pearson_p':chi(len(cols)-1,v),'fisher_p':f}
    if len(cols)==2:
        v=sum(max(0,abs(a-e)-.5)**2/e for a,e in zip(x,ex))+sum(max(0,abs(a-e)-.5)**2/e for a,e in zip(y,ey))
        out.update(yates=v,yates_p=chi(1,v))
    return out

STATES=sorted(product((0,1),repeat=3),key=lambda x:sum(a*b for a,b in zip(x,(587,818,1071))))
def solve_basis(basis, marginals):
    a=[[F(1 if i==0 else STATES[j][i-1]) for j in basis]+[F(marginals[i])]for i in range(4)]
    for j in range(4):
        pivot=next((i for i in range(j,4) if a[i][j]),None)
        if pivot is None:return None
        a[j],a[pivot]=a[pivot],a[j]
        coeff=a[j][j];a[j]=[z/coeff for z in a[j]]
        for i in range(4):
            if i!=j:
                mult=a[i][j];a[i]=[x-mult*y for x,y in zip(a[i],a[j])]
    x=[F(0)]*8
    for j,i in enumerate(basis):x[i]=a[j][-1]
    if any(z<0 for z in x):return None
    return tuple(x)

def vertices(marginals):
    return {v for b in combinations(range(8),4) if (v:=solve_basis(b,marginals)) is not None}

def you_auc():
    pos=vertices((131,96,79,30)); neg=vertices((196,118,87,20))
    def area(p,q):return sum(p[i]*(2*sum(q[:i])+q[i]) for i in range(8))/F(2*131*196)
    arr=[(area(p,q),all(x.denominator==1 for x in p+q)) for p in pos for q in neg]
    lo=min(a for a,b in arr);hi=max(a for a,b in arr)
    return dict(extreme_counts=[len(pos),len(neg)],sorted_binary_scores=[sum(a*b for a,b in zip(x,(587,818,1071)))/1000 for x in STATES],auc_lower=float(lo),auc_upper=float(hi),exact_rat=[str(lo),str(hi)],attained_integer=[any(a==lo and b for a,b in arr),any(a==hi and b for a,b in arr)],image_only=dict(sens=30/131,spec=176/196,binary_auc=(30/131+176/196)/2))

ROWS={
    "sex":([30,60],[28,40],.715,.398),"preoperative_drainage":([43,47],[45,23],4.594,.003),
    "portal_invasion":([35,55],[17,51],2.784,.095),"arterial_invasion":([17,73],[11,57],.053,.817),
    "neural_invasion":([52,38],[45,23],.825,.364),"satellite":([15,75],[3,65],4.621,.032),
    "lymph_metastasis":([35,55],[30,38],.248,.618),"tstage":([23,67],[35,33],10.109,.001),
    "nstage":([36,41,13],[38,20,10],4.722,.094),"differentiation":([39,36,15],[36,22,10],1.464,.481),
    "margin":([72,18],[58,10],.425,.514),"resection_four":([42,23,10,15],[39,23,4,2],10.681,.013),
    "pancreatoduodenectomy":([3,87],[2,66],.019,.946),"caudate_resection":([67,23],[57,11],2.017,.186),
    "portal_resection":([29,61],[11,57],5.274,.024),"arterial_resection":([13,77],[6,62],.529,.628),
    "transfusion":([32,58],[22,46],.176,.748),"complications":([39,51],[21,47],2.549,.141),
    "surgical_death":([4,86],[2,66],.239,.724)}

def t_tail(t, df, n=2000):
    from math import lgamma, log1p
    def density(x):
        return exp(lgamma((df+1)/2)-lgamma(df/2)-.5*log(df*pi)-((df+1)/2)*log1p(x*x/df))
    h=abs(t)/n
    area=h*(density(0)+density(abs(t))+4*sum(density((2*j-1)*h) for j in range(1,n//2+1))+2*sum(density(2*j*h) for j in range(1,n//2)))/3
    return 1-2*area

def lv(alb_print=(41.,4.,37.,6.), n=90, m=68):
    def tt(d, s, t):
        v1=s*s/n; v2=t*t/m
        vt=((n-1)*s*s+(m-1)*t*t)/(n+m-2)*(1/n+1/m)
        df=(v1+v2)**2/(v1*v1/(n-1)+v2*v2/(m-1))
        return dict(welch=d/sqrt(v1+v2),pooled=d/sqrt(vt),welch_df=df,pooled_df=n+m-2)
    a,sa,b,sb=alb_print
    rr=tt(a-b,sa,sb)
    ll=tt((a-.5)-(b+.5),sa+.5,sb+.5)
    rr['welch_p']=t_tail(rr['welch'],rr['welch_df'])
    rr['pooled_p']=t_tail(rr['pooled'],rr['pooled_df'])
    return dict(printed_centers=rr,rounding_infima=ll,printed_t_null_p=t_tail(1.127,n+m-2))

def wald_ctr(est, lo, hi, dp):
    se=(log(hi)-log(lo))/(2*1.96)
    r=.5*10**(-dp)
    se_lo=(log(hi-r)-log(lo+r))/(2*1.96)
    se_hi=(log(hi+r)-log(lo-r))/(2*1.96)
    zs=[log(a)/s for a in [est-r,est+r] for s in [se_lo,se_hi]]
    return dict(z=log(est)/se,p=pz(log(est)/se),log_wald_outer_p_range=[pz(max(map(abs,zs))),pz(min(map(abs,zs)))],se=se,ci_geometric_center=sqrt(lo*hi))

def zhan_grid(n=21,m=29):
    v=[]
    for report in ['.706','.768','.803']:
        target=F(report); eps=F(1,2000)
        v.append([i for i in range(2*n*m+1) if target-eps<=F(i,2*n*m)<target+eps])
    match=[(a,b) for a in range(n+1) for b in range(m+1) if a*m+b*n in v[0]]
    assert match==[(13,23)]
    a,b=match[0]; se=a/n; sp=b/m; au=(se+sp)/2
    sd=sqrt((se*(1-se)/(n-1)+sp*(1-sp)/(m-1))/4)
    return dict(n_lnm_positive=n,n_lnm_negative=m,half_win_grid_denominator=2*n*m,half_win_numerators=v,binary_score_compatible_group_counts=[a,b],binary_score_auc=au,normal_delong_95ci=[au-1.96*sd,au+1.96*sd],two_comparison_nominal_p=[pz(z) for z in (2.01,2.21)])

def calc():
    rankdata={'CA19_9':(2.712,.022),'CEA':(3.089,.917),'TB':(2.549,.045),'diameter':(-2.457,.014),'blood_loss':(3.431,.189),'length_of_stay':(-2.652,.004)}
    yy={k:dict(z=z,printed_p=p,standard_two_sided_p=pz(z),abs_tail_chebyshev_upper=1/(abs(z)-.0005)**2,twice_one_tail_cantelli_upper=2/(1+(abs(z)-.0005)**2)) for k,(z,p) in rankdata.items()}
    out={'yang':dict(ALB=lv(),TB_printed_q1_median_q3=[427,117,191],rank=yy,OS_logrank_printed=[8.324,.004],OS_logrank_asymptotic_p=chi(1,8.324),
        binary_and_categorical_table_rows={k:dict(printed_chi2=x,printed_p=p,**matrix2(a,b)) for k,(a,b,x,p) in ROWS.items()})}
    y_covars=[('age_at_least_65',35,78,5.939,.015),('CA19_9_at_least_200',79,87,7.960,.005),('suspected_on_imaging',30,20,9.773,.002)]
    out['you']=dict(stage_III_IV_in_path_positive=129,positive_total=131,stage_count_gap=131-129,stage_table=matrix2([129,2],[110,86]),three_score_auc_outer=you_auc(),
        pearson_controls={name:dict(printed_chi2=c,printed_p=p,**matrix2([a,131-a],[b,196-b])) for name,a,b,c,p in y_covars},
        symmetric_published_interval_labels=[dict(printed_median=m,printed_lower=l,printed_upper=u,center_exact=(F(str(l))+F(str(u)))/2==F(str(m))) for m,l,u in [(16,11.98,20.02),(42,29.27,54.73),(12,6.24,17.76),(32,16.33,47.67)]])
    extrows={'age':[45,49,74,120],'sex':[141,147],'grade':[17,95,86,90],'T':[47,39,107,21,74],'N':[151,83,10,44],'M':[202,86],'surgery':[160,128],'chemotherapy':[156,132]}
    out['hu']=dict(abstract_external=228,table_total=[1441,960,288],external_table_checksums={k:sum(v) for k,v in extrows.items()},
           discussion_total=2689,table_sum=sum([1441,960,288]),cohort_delta=288-228,brain_metastasis_table_p=.030,brain_metastasis_prose_p=.30)
    out['zhan_domestic_external_control']=zhan_grid()
    out['li']=dict(T2_versus_T1=wald_ctr(1.43,.61,3.35,2),T3_versus_T1=wald_ctr(2.57,1.03,6.41,2),R0_rate=329/510)
    assert yy['CEA']['twice_one_tail_cantelli_upper'] < .917 and yy['blood_loss']['twice_one_tail_cantelli_upper'] < .189
    assert out['yang']['ALB']['rounding_infima']['welch'] > 1.1275
    assert out['yang']['ALB']['rounding_infima']['pooled'] > 1.1275
    assert all(x['center_exact'] for x in out['you']['symmetric_published_interval_labels'])
    assert out['you']['three_score_auc_outer']['exact_rat']==['3688/6419','11789/14672']
    assert set(out['hu']['external_table_checksums'].values())=={288}
    assert out['hu']['table_sum']==out['hu']['discussion_total']==2689
    assert out['li']['T3_versus_T1']['log_wald_outer_p_range'][0]>.0105
    return out

if __name__ == '__main__':
    import json
    print(json.dumps(calc(),ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))
