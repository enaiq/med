#!/usr/bin/env python3
"""Reproduce published-source PCA checks. Requires Python 3.10+ and SciPy."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil, sqrt
from pathlib import Path
import json
from scipy.stats import chi2_contingency, f, fisher_exact, t

HERE=Path(__file__).resolve().parent
D=json.loads((HERE/'inputs.json').read_text())
N=D['huashan_group_sizes']

def r(x):
    return round(float(x),9)

def rounded(v, x):
    q=Decimal(x)
    return Decimal(str(v)).quantize(q, rounding=ROUND_HALF_UP)==q

def pcts(s,maximum, fixed=None):
    return [[a,n] for n in ([fixed] if fixed else range(1,maximum+1)) for a in range(n+1)
            if rounded(Q(100*a,n).numerator/Q(100*a,n).denominator,s)]

def f_interval(max_score, m, sd, n):
    # Complete-case ordinary one-way ANOVA, conservative closed rounding bounds.
    il=[(max(0,x-.05),min(max_score,x+.05)) for x in m]
    pair=[(i,j) for i in range(3) for j in range(i+1,3)]
    lo=sum(n[i]*n[j]*max(0,il[i][0]-il[j][1],il[j][0]-il[i][1])**2 for i,j in pair)/sum(n)
    ss=lambda row: sum(n[i]*n[j]*(row[i]-row[j])**2 for i,j in pair)/sum(n)
    hi=max(ss(x) for x in product(*il))  # convex, max at a corner
    within_lo=sum((ni-1)*max(0,s-.05)**2 for ni,s in zip(n,sd))
    within_hi=sum((ni-1)*(s+.05)**2 for ni,s in zip(n,sd))
    df=(sum(n)-3)/2
    return lo*df/within_hi,hi*df/within_lo

def f_ok(m,s,y,n,max_score):
    a,b=f_interval(max_score,m,s,n)
    return a <= y+.0005 and b >= y-.0005

def missing_bound(m,s,y,max_score):
    settings=[]
    for n in product(*(range(2,i+1) for i in N)):
        if f_ok(m,s,y,n,max_score):
            settings.append((sum(N)-sum(n),list(n)))
    k=min(row[0] for row in settings)
    return {"min_removed_in_conservative_model":k,
            "candidate_group_sizes_at_min":[n for k2,n in settings if k2==k]}

def moments(v,scale):
    n=len(v)
    s=sum(v)
    q=sum(x*x for x in v)
    return r(s/n/scale),r(sqrt((q-s*s/n)/(n-1))/scale)

def moment_feasible(v,scale,mean,sd):
    n=len(v); m=Q(mean); z=Q(sd); eps=Q(1,20)
    s=sum(v); q=sum(x*x for x in v)
    mu=Q(s,n*scale); var=(Q(q)-Q(s*s,n))/((n-1)*scale**2)
    return m-eps<=mu<m+eps and max(0,z-eps)**2<=var<(z+eps)**2

def tad_support(scale):
    hist=[]
    for los in combinations_with_replacement(range(7*scale+1),3):
        for his in combinations_with_replacement(range(7*scale+1,8*scale+1),17):
            x=los+his
            if moment_feasible(x,scale,'7.7','0.7'):
                hist.append(x)
    return hist

def candidate_pca(scale,tad,targets):
    mx=7*scale
    weights=[sum((2 if a<b else 1 if a==b else 0) for b in tad) for a in range(8*scale+1)]
    for u,h in product(targets,range(mx+1,8*scale+1)):
        @lru_cache(maxsize=None)
        def choose(k, m, s, q, w):
            if k==0:
                return () if s==q==w==0 else None
            if not (k*m<=s<=k*mx and q*k>=s*s and 0<=q<=mx*s
                    and k*weights[m]>=w>=k*weights[mx]):
                return None
            for i in range(m,mx+1):
                a=choose(k-1,i,s-i,q-i*i,w-weights[i])
                if a is not None:
                    return (i,)+a
            return None
        eps=Q(1,20)
        for s in range(ceil((Q('4.8')-eps)*15*scale),ceil((Q('4.8')+eps)*15*scale)):
            lo=Q(s*s,15)+(Q('1.4')-eps)**2*14*scale**2
            hi=Q(s*s,15)+(Q('1.4')+eps)**2*14*scale**2
            for ss in range(ceil(lo),ceil(hi)):
                lows=choose(14,0,s-h,ss-h*h,u-weights[h])
                if lows is not None:
                    return lows+(h,)
    return None

def h(v,scale):
    return [[r(a/scale), v.count(a)] for a in sorted(set(v))]

def main():
    out={}
    out['huashan_table3']=[]
    for name,max_score,mu,sd,val in D['huashan_table3']:
        n=N
        li,hi=f_interval(max_score,mu,sd,n)
        f_b=sum(n[i]*n[j]*(mu[i]-mu[j])**2 for i in range(3) for j in range(i+1,3))/sum(n)
        f_w=sum((ni-1)*s*s for ni,s in zip(n,sd))
        d={'test':name,'reported_F':val,'from_printed_centers':r(f_b*(sum(n)-3)/2/f_w),
           'conservative_F_bounds':[r(li),r(hi)],'overlap':f_ok(mu,sd,val,n,max_score)}
        if not d['overlap']:
            d.update(missing_bound(mu,sd,val,max_score))
        out['huashan_table3'].append(d)
    # F is twice the omnibus mean square divided by the shared residual variance
    printed=next(row[-1] for row in D['huashan_table3'] if row[0]=='书写')
    df=sum(N)-3
    tmax=sqrt(2*(printed+.0005))
    out['huashan_writing']={"omnibus_p_display_centers":r(f.sf(printed,2,df)),
                           "largest_LSD_abs_t":r(tmax),
                           "smallest_LSD_two_sided_p":r(2*t.sf(tmax,df))}
    out['huashan_roc']={}
    for label in ('part_whole','figure_copy'):
        row=D['huashan_pca_vs_tad_auc_section2_4'][label]
        out['huashan_roc'][label]={
            'true_positive_fractions':pcts(row['sens_percent'],N[0],N[0]),
            'true_negative_fractions':pcts(row['spec_percent'],N[1],N[1]),
            'two_U_numerators': [u for u in range(2*N[0]*N[1]+1)
                                  if rounded(u/(2*N[0]*N[1]),row['auc'])]
        }
    tads=tad_support(1)
    targets=out['huashan_roc']['part_whole']['two_U_numerators']
    assert set(tads)=={(6,)*3+(8,)*17} and targets==[566]
    k_possible=range(0,29)
    relaxed_nums=[493+3*k for k in k_possible]
    exact_nums=[u for u in relaxed_nums if candidate_pca(1,tads[0],[u]) is not None]
    dh=next((tad,pca) for tad in tad_support(2) if sum(tad) != 306 and (pca:=candidate_pca(2,tad,targets)) is not None)
    out['huashan_roc']['part_whole'].update({
        'integer_tad_histograms':[h(x,1) for x in tads],
        'integer_feasible_two_U_ignoring_pca_moments':relaxed_nums,
        'integer_feasible_two_U_with_both_moments':exact_nums,
        'nearest_report_precision_exact_with_both_moments':sorted(
            [r(u/600) for u in exact_nums],key=lambda a:abs(a-.943))[:2],
        'half_point_example_synthetic':
            {'tAD':h(dh[0],2),'PCA':h(dh[1],2),
             'tAD_moments':moments(dh[0],2),'PCA_moments':moments(dh[1],2),
             'AUC':r(sum(2 if a<b else 1 if a==b else 0 for a in dh[1] for b in dh[0])/600)}
    })
    # NC integer scores have 2 or 3 deficits from the printed mean; minimum
    # sample variance for a given deficit uses one-point deficits on distinct scores.
    out['huashan_nc_part_whole']={"integer_total_score_deficit":[2,3],
       "minimum_integer_sample_sd_by_deficit":[r(sqrt((v-v*v/25)/24)) for v in (2,3)],
       "half_point_example_synthetic":h((15,)*3+(16,)*22,2),
       "half_point_example_mean_and_sd":moments((15,)*3+(16,)*22,2)}
    zz=[]
    n1,n2,n3=D['zhejiang_n_groups']
    for name,s1,s2,v in D['zhejiang_table2']:
        def count(s,n):
            options=[a for a in range(n+1) if abs(100*a/n-float(s)) < .11]
            assert len(options)==1,(s,n,options)
            return options[0]
        a,b=count(s1,n1),count(s2,n2)
        row=[[a,n1-a],[b,n2-b]]
        p=[chi2_contingency(row,correction=False).pvalue,chi2_contingency(row,correction=True).pvalue,
           fisher_exact(row).pvalue]
        matches=[i for i,x in enumerate(p) if rounded(x,v)]
        tr=[c for c in range(n3+1) if rounded(chi2_contingency(row+[[c,n3-c]],correction=False).pvalue,v)]
        zz.append({'test':name.removesuffix('-%'),'pca_cases':a,'tad_cases':b,'printed_p':v,
                   'p_pearson_yates_fisher_two_sided':list(map(r,p)),'matching_test_indices':matches,
                   'pearson_three_groups_matching_hypothetical_controls_cases':tr})
    out['zhejiang_table2']=zz
    b=D['beijing_n_pca']
    pos=D['beijing_table2_totals']
    out['beijing_table2']={'source_table_row_counts':pos,
                           'counts_gerstmann_any_all':D['beijing_gerstmann_any_and_all_counts'],
                           'percent_17_of_18':r(1700/b),
                           'body_84_percent_fractions_within_n18':pcts('84',b),
                           'body_89_percent_fixed_n18':pcts('89',b,b)}
    an,ap,ad,ac=D['asia_n_groups']
    out['asia']={'earlier_onset_fixed_n':pcts('80.95',an,an),
       'results_sentence_no_matching_fraction':{k:pcts(v,ad) for k,v in D['asia_results_sentence'].items()},
       'fig_integer_candidates':{k:pcts(v,ap if k.endswith('pure') else ad if k.endswith('dlb') else an)
                                 for k,v in D['asia_native_figures'].items()}}
    out['chapleau_primary_non_ad_aggregate']=D['chapleau_primary_non_ad_aggregate']
    return out

if __name__=='__main__':
    print(json.dumps(main(),ensure_ascii=False,sort_keys=True,indent=2))
