#!/usr/bin/env python3
"""Reproduce the published arm-level checks. Uses Python standard library only."""
import json
import math
from decimal import Decimal as D
from pathlib import Path

A=json.loads((Path(__file__).parent/'inputs.json').read_text())
III=A['li_table_III_mean_SE']
IV=A['li_table_IV_mean_label_SD']
keys=list(III)

def edges(x):
    d=D(x); h=D(".5").scaleb(d.as_tuple().exponent)
    return (d-h,d+h)

def sums(x,n):
    lo,hi=edges(x)
    return list(range(math.ceil(lo*n),math.floor(hi*n)+1))

def arm(data,j,max_n):
    compatible=[n for n in range(1,max_n+1) if all(sums(data[k][j][0],n) for k in keys)]
    return {'common_n_up_to_42':compatible, 'sum_at_compatible_n':{
        str(n):{k:sums(data[k][j][0],n) for k in keys} for n in compatible}}

def states(x):
    s1=dict()
    for n,tab in x['sum_at_compatible_n'].items():
        if all(len(v)==1 for v in tab.values()):
            s1[n]=[sum(v[0] for k,v in tab.items() if k!='Total scores'),tab['Total scores'][0]]
    return s1

def ranges(m1,m2,s1,s2,n1,n2,se):
    n=n1+n2
    dmin=max(D(0),m1[0]-m2[1],m2[0]-m1[1])
    dmax=max(abs(m1[0]-m2[1]),abs(m2[0]-m1[1]))
    f1,f2=(n1,n2) if se else (1,1)
    g=lambda a,b,d: math.sqrt(((n1-1)*f1*float(a)**2+(n2-1)*f2*float(b)**2+n1*n2/n*float(d)**2)/(n*(n-1)))
    return [g(s1[0],s2[0],dmin),g(s1[1],s2[1],dmax)]

def checksd(j, trailing_zero_sensitivity=False):
    results={}
    for k in keys:
        m1,s1=map(edges,IV[k][j]);m2,s2=map(edges,IV[k][j+2])
        printed=III[k][j][1]
        if trailing_zero_sensitivity and printed.count('.') and len(printed.split('.')[1])==3 and printed.endswith('0'):
            printed=printed[:-1]
        o=edges(printed); results[k]={'displayed_combined_SE':III[k][j][1]}
        for label,se in [('subrows_as_printed_SD',False),('subrows_as_SE',True)]:
            lo,hi=ranges(m1,m2,s1,s2,20,21,se)
            results[k][label]={'possible_SE_range':[round(lo,7),round(hi,7)],
                'intersects_printed_combined_SE':float(o[0])<=hi and float(o[1])>=lo}
    return results

def pearson(r):
    cols=[sum(x) for x in zip(*r)]; totals=list(map(sum,r));n=sum(totals)
    xx=0;g=0
    for i,row in enumerate(r):
        for j,x in enumerate(row):
            e=totals[i]*cols[j]/n
            xx+=(x-e)**2/e;g+=2*x*math.log(x/e)
    return [xx,math.exp(-xx/2),g,math.exp(-g/2)]

def fisher_2x3(r):
    c=[sum(x) for x in zip(*r)];n=sum(r[0]);den=math.comb(sum(c),n)
    prob=lambda row: math.prod(math.comb(x,y) for x,y in zip(c,row))
    threshold=prob(r[0])
    return sum(prob([i,j,n-i-j]) for i in range(c[0]+1) for j in range(c[1]+1)
        if 0<=n-i-j<=c[2] and prob([i,j,n-i-j])<=threshold)/den

def attrition_fisher():
    n=31; exposed=15; d=5
    p=lambda i:math.comb(exposed,i)*math.comb(n-exposed,d-i)
    den=math.comb(n,d)
    return sum(p(i) for i in range(d+1) if p(i)<=p(d))/den

def wilcoxon_possible_n26():
    # Conditional on ranks 1..26, and all 26 comparisons having nonzero and untied absolute ranks.
    n=26;r=8;total=n*(n+1)//2
    all_ranks=[0]*(total+1);all_ranks[0]=1
    selective=[set() for _ in range(r+1)];selective[0].add(0)
    for k in range(1,n+1):
        for i in range(total,k-1,-1):all_ranks[i]+=all_ranks[i-k]
        for j in range(r,0,-1):selective[j]|={x+k for x in selective[j-1]}
    def p_of(w):return min(1,2*sum(all_ranks[:min(w,total-w)+1])/2**n)
    return {str(w):p_of(w) for w in (min(selective[r]), min(selective[r],key=lambda x:abs(x-total/2)))}

out={}
for label,data,j in [('combined_baseline',III,0),('combined_month6',III,1),('mild_baseline',IV,0),
                     ('mild_month6',IV,1),('moderate_baseline',IV,2),('moderate_month6',IV,3)]:
    x=arm(data,j,42)
    x['component_total_vs_printed_total']=states(x)
    out[label]=x
out['group_sums_match_combined_all_cells_each_visit']=[]
for label in ('baseline','month6'):
    sources=[out[n+'_'+label]['sum_at_compatible_n'][str(p)] for n,p in [('mild',20),('moderate',21),('combined',41)]]
    checks={k:sources[0][k][0]+sources[1][k][0]==sources[2][k][0] for k in keys}
    out['group_sums_match_combined_all_cells_each_visit'].append(checks)
out['dispersion_by_visit']=[checksd(0),checksd(1)]
out['dispersion_compatible_cells']={
  m:[sum(r[m]['intersects_printed_combined_SE'] for r in v.values()) for v in out['dispersion_by_visit']]
  for m in ('subrows_as_printed_SD','subrows_as_SE')}
out['dispersion_baseline_treat_trailing_zero_as_2dp']={m:sum(r[m]['intersects_printed_combined_SE'] for r in checksd(0,True).values())
  for m in ('subrows_as_printed_SD','subrows_as_SE')}
out['apathy_as_cited_NPI_Q_single_item_cap']={
 'range':[0,3],
 'examples':[{'group':g,'mean':IV['Apathy'][j][0],'min_above_cap':str(edges(IV['Apathy'][j][0])[0]-3)}
             for g,j in [('mild_month6',1),('moderate_baseline',2)]]}
out['ADL_totals']=[{'total_minus_two_components':str(D(t)-D(b)-D(i)),
    'minimum_gap_after_all_rounding':str(max(D(0),abs(D(t)-D(b)-D(i))-D(".015")))}
    for t,b,i in A['li_table_II_ADL_total_BADL_IADL_mean_by_time']]
r=A['li_table_V_mild_moderate_status']
out['Table_V']={'printed':A['li_table_V_printed_chi_square_P'],'row_n':[sum(v) for v in r],
    'pearson_stat_P_then_likelihood_stat_P':pearson(r),'fisher_Freeman_Halton_P':fisher_2x3(r),
    'assign_1_more_moderate_to_each_category_sensitivity':{
      k:pearson([r[0],[x+int(i==j) for i,x in enumerate(r[1])]])
      for j,k in enumerate(('improved','unchanged','worsened'))}}
t=A['lebert']; nA,nP=t['completion_activefirst_placebofirst'];mA,mP=t['period_npi_by_randomized_order']
smin=min(sums(mA[0],nA))+min(sums(mP[0],nP));smax=max(sums(mA[0],nA))+max(sums(mP[0],nP))
baseline_all=sums(t['pre_randomization_all_mean_NPI'],31)
arr=min(t['paired_direction_active_better_vs_placebo_better'])
out['Lebert']={'enrolled_or_randomized':sum(t['randomized_activefirst_placebofirst']),
   'evaluable_both':sum(t['completion_activefirst_placebofirst']),
   'withdrawal_fisher_two_sided':attrition_fisher(),'pre_randomization_dropouts_mean_NPI_possible_bounds':
       [(min(baseline_all)-smax)/5,(max(baseline_all)-smin)/5],
   'complete_case_baseline_mean_from_printed_stratum_means':(nA*float(mA[0])+nP*float(mP[0]))/(nA+nP),
   'direction_count_sign_test_two_sided_different_estimand':2*sum(math.comb(26,j) for j in range(arr+1))/2**26,
   'illustrative_exact_signed_rank_P_by_sum_of_8_adverse_ranks_same_direction_counts':wilcoxon_possible_n26(),
   'post_treatment_period_means_active_placebo':[sum([nA*float(mA[1]),nP*float(mP[2])])/26,
       sum([nA*float(mA[2]),nP*float(mP[1])])/26],
   'within_trial_responder_fraction':10/26,'unadjusted_item_P_below_0_05':
       [x for x in t['rank_item_treatment_P'] if x<.05],
   'illustrative_bonferroni_for_12_item_P_below_0_05':
       [x for x in t['rank_item_treatment_P'] if x<.05/12]}
out['language_contrast']=A['language_comparators']
assert out['combined_month6']['component_total_vs_printed_total']['41']==[488,490]
assert out['moderate_month6']['component_total_vs_printed_total']['21']==[174,176]
assert all(all(z.values()) for z in out['group_sums_match_combined_all_cells_each_visit'])
assert out['combined_baseline']['component_total_vs_printed_total']['41']==[646,646]
print(json.dumps(out,ensure_ascii=False,indent=2))
