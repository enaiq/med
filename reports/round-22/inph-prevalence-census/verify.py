#!/usr/bin/env python3
"""Reproduce the published-cell fingerprints, order checks and conditional recalibrations."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from math import comb, erfc, sqrt
from pathlib import Path

D = Decimal
P = Path(__file__).resolve().parent
DATA = json.loads((P/'inputs.json').read_text(encoding='utf-8'))
SEX = ('male','female')
ENDPOINTS = ('DESH','Radscale')

def rd(x, digits=0):
    if isinstance(x,Fraction):
        x = D(x.numerator)/D(x.denominator)
    return x.quantize(D(1).scaleb(-digits),rounding=ROUND_HALF_UP)

def pct(k,n):
    return Fraction(100*k,n)

def ratio(k,n):
    return str(rd(pct(k,n),2)) if n else '0.00'

def mat_p(count1,n1,count2,n2):
    a,b,c,d = count1,n1-count1,count2,n2-count2
    n,p,s = n1+n2,a+c,b+d
    lo,hi=max(0,p-n2),min(n1,p)
    f=lambda i: comb(p,i)*comb(s,n1-i)
    f0=f(a)
    fish=sum(f(i) for i in range(lo,hi+1) if f(i)<=f0)/comb(n,n1)
    if p and s:
        chi=(n*(a*d-b*c)**2)/(n1*n2*p*s)
        chi_y=n*max(abs(Fraction(a*d-b*c))-Fraction(n,2),0)**2/(n1*n2*p*s)
        pe,y=erfc(sqrt(chi/2)),erfc(sqrt(chi_y/2))
    else:
        pe,y=None,None
    return {'male':[count1,n1], 'female':[count2,n2], 'Pearson':pe,'Yates':y,'Fisher_2s':fish}

def disjoint(sample,city,boundaries):
    both=list(zip(sample,city))
    def get(bound):
        if bound is None:
            null={'age_min':None,**{g:{'n':0,**{e:{'k':0} for e in ENDPOINTS}} for g in SEX}}
            return null,null
        return next(s for s in both if s[0]['age_min']==bound)
    rows=[]
    n0=get(boundaries[0])[1]['total']['n']
    estimates={e:Fraction(0) for e in ENDPOINTS}
    for low,high in zip(boundaries,boundaries[1:]+[None]):
        for sex in SEX:
            s,c=get(low)
            h,hc=get(high)
            n=s[sex]['n']-h[sex]['n']
            w=c[sex]['n']-hc[sex]['n']
            assert n>0 and w>0
            row={'age': f'{low}–{high-1}' if high else f'≥{low}', 'sex':sex,'n_sample':n,'n_city':w}
            for e in ENDPOINTS:
                k=s[sex][e]['k']-h[sex][e]['k']
                assert 0<=k<=n
                estimates[e]+=Fraction(k*w,n)
                row[e]={'k':k,'rate_pct':str(rd(pct(k,n),6)),
                        'city_contribution':str(rd(Fraction(k*w,n),6))}
            rows.append(row)
    assert sum(r['n_city'] for r in rows)==n0
    return {'rows':rows, 'n_city':n0,'city':{e:{'expected':str(rd(v,6)),
           'prevalence_pct':str(rd(100*v/n0,7))} for e,v in estimates.items()}}

def cum_fingerprint(sample,city):
    out={}
    pooled_rounding=[]
    for a,b in zip(sample,city):
        age=a['age_min']
        assert age==b['age_min']
        assert sum(b[g]['n'] for g in SEX)==b['total']['n']
        for e in ENDPOINTS:
            assert sum(a[g][e]['k'] for g in SEX)==a['total'][e]['k']
            assert sum(b[g][e]['k'] for g in SEX)==b['total'][e]['k']
            printed_p=b['total'][e]['pct']; p0=ratio(b['total'][e]['k'],b['total']['n'])
            if D(printed_p)!=D(p0):
                pooled_rounding.append({'endpoint':e,'age':age,'k':b['total'][e]['k'],
                       'n': b['total']['n'],'printed_pct':printed_p,'recomputed_pct':p0})
        for g in SEX:
            for e in ENDPOINTS:
                p=D(a[g][e]['pct'])
                k=a[g][e]['k']; n=a[g]['n']; w=b[g]['n']
                recon=rd(p*w/100)
                exact=rd(Fraction(k*w,n))
                out[f'{age}/{g}/{e}']={'printed':b[g][e]['k'],'from_printed_pct':int(recon),
                      'from_exact_sample_ratio':int(exact),'sample_k_n':[k,n],'sample_pct':str(p),'city_n':w}
    return {'current':out,'matching_printed':sum(e['printed']==e['from_printed_pct'] for e in out.values()),
            'matching_exact':sum(e['printed']==e['from_exact_sample_ratio'] for e in out.values()),
            'total':len(out),'aggregate_pct_rounding_mismatches':pooled_rounding}

def age_inversions(city):
    out=[]
    for younger,older in zip(city,city[1:]):
        for sex in ('male','female','total'):
            for e in ENDPOINTS:
                cur=younger[sex][e]['k']; nxt=older[sex][e]['k']
                if cur<nxt:
                    out.append({'sex':sex,'endpoint':e,'younger_age':younger['age_min'],'younger_n':cur,
                           'older_age':older['age_min'],'older_n':nxt,'implied_disjoint_cases':cur-nxt})
    return out

def age_pct_audit(rows,endpoint_order):
    out=[]
    for row in rows:
        for e,cell in zip(endpoint_order,row['endpoints']):
            r=ratio(cell['k'],row['n'])
            if D(r)!=D(cell['pct']):
                out.append({'sex':row['sex'],'age':row['age'],'endpoint':e,'observed_n':row['n'],
                            'observed_k':cell['k'],'printed_pct':cell['pct'],'recomputed_pct':r})
    return {'mismatches':out,'n_tested':sum(len(row['endpoints']) for row in rows)}

def compare_missing(rows):
    printed_n={kind:sum(rows[g][kind]['k'] for g in ('Male','Female'))
               for kind in ('not_imaged',*ENDPOINTS)}
    out=[]
    for age,d in rows.items():
        for e in ENDPOINTS:
            count=d[e]['k']
            expect=ratio(count,printed_n[e])
            same=ratio(count,d['not_imaged']['k']+count)
            allm=ratio(count,printed_n['not_imaged']+printed_n[e])
            cand=[i for i in range(1,1839) if D(ratio(count,i))==D(d[e]['pct'])] if count else []
            out.append({'stratum':age,'endpoint':e,'k':count,'printed':d[e]['pct'],'group_denominator':printed_n[e],
                 'by_printed_group_n':expect,'by_row_pool':same,'by_all_pool':allm,
                 'full_matching_range_for_nonzero_k':(min(cand),max(cand)) if cand else None,
                 'count_of_integer_candidates_for_nonzero_k':len(cand)})
    return out

def get():
    t4=DATA['table4_sample_cumulative']; t5=DATA['table5_city_cumulative']
    s4=DATA['supplement_S4_sample_cumulative']; s5=DATA['supplement_S5_city_cumulative']
    t3=DATA['table3_sample_age_matrix']; s3=DATA['supplement_S3_sample_age_matrix']
    assert [{g:row[g]['n'] for g in (*SEX,'total')} for row in t5]==[{g:row[g]['n'] for g in (*SEX,'total')} for row in s5]
    elig={g:s4[0][g]['n']-t4[0][g]['n'] for g in (*SEX,'total')}
    assert elig=={'male':170,'female':177,'total':347}
    for a,b in zip(t4,s4):
        for sex in (*SEX,'total'):
            for e in ENDPOINTS:
                assert a[sex][e]['k']==b[sex][e]['k']
    eay=DATA['table1_ei_male_female']; m,f=eay['male'],eay['female']; p='EI_gt_0_3_no_secondary'
    m0=next(r for r in t3 if (r['sex'],r['age'])==('male','Total'))
    f0=next(r for r in t3 if (r['sex'],r['age'])==('female','Total'))
    pooled={e:mat_p(m1['k'],m0['n'],f1['k'],f0['n']) for e,m1,f1 in
                 zip(DATA['t3_s3_endpoint_order'],m0['endpoints'],f0['endpoints'])}
    over_age={f"{a['age_min']}/{e}":mat_p(a['male'][e]['k'],a['male']['n'],a['female'][e]['k'],a['female']['n'])
              for a in t4 for e in ENDPOINTS}
    age_dist={'complete_sample_age_90_pct':str(rd(pct(t4[-1]['total']['n'],t4[0]['total']['n']),7)),
              'target_age_90_pct':str(rd(pct(t5[-1]['total']['n'],t5[0]['total']['n']),7)),
              'one_stage_sample_n':t4[0]['total']['n'],'target_n':t5[0]['total']['n']}
    out={
       'primary_published_rounded_rate_fingerprint':cum_fingerprint(t4,t5),
       'all_missing_as_unlikely_published_rounded_rate_fingerprint':cum_fingerprint(s4,s5),
       'primary_age_inversions':age_inversions(t5),
       'sensitivity_age_inversions':age_inversions(s5),
       'complete_imaging_5yr_sex_cell_model':disjoint(t4,t5,list(range(60,95,5))),
       'complete_imaging_10yr_sex_cell_model':disjoint(t4,t5,[60,70,80,90]),
       'all_347_missing_as_unlikely_5yr_sex_cell_model':disjoint(s4,s5,list(range(60,95,5))),
       'all_347_missing_as_unlikely_10yr_sex_cell_model':disjoint(s4,s5,[60,70,80,90]),
       'age_mix':age_dist,
       's2_mixed_denominator':compare_missing(DATA['supplement_S2_not_imaged_comparison']),
       't3_sample_percentages':age_pct_audit(t3,DATA['t3_s3_endpoint_order']),
       's3_sample_percentages':age_pct_audit(s3,DATA['t3_s3_endpoint_order']),
       't1_EI_no_secondary_sex':{'printed':eay['recorded_p'],
          'all_imaged':mat_p(m[p],m['n'],f[p],f['n']),
          'only_EI_gt_0_3':mat_p(m[p],m['EI_gt_0_3'],f[p],f['EI_gt_0_3']),
          'drop_EI_positive_with_secondary':mat_p(m[p],m['n']-m['EI_gt_0_3_with_secondary'],
                                                 f[p],f['n']-f['EI_gt_0_3_with_secondary'])},
       't3_pooled_sex_by_endpoint':pooled,'t4_nested_unadjusted_sex_p':over_age,
       'conference_scope_vs_article':{'planned_n':s4[0]['total']['n'],
           'male_pct_1838':str(rd(pct(s4[0]['male']['n'],s4[0]['total']['n']),1)),
           'article_analysis_n':t4[0]['total']['n'],'published_city_n':t5[0]['total']['n'],
           'DESH_at_6_k':[DATA['conference']['DESH_at_6_k'],t4[0]['total']['DESH']['k']],
           'Radscale_at_7_k':[DATA['conference']['Radscale_at_7_k'],t4[0]['total']['Radscale']['k']]},
    }
    assert (out['primary_published_rounded_rate_fingerprint']['matching_printed'],out['all_missing_as_unlikely_published_rounded_rate_fingerprint']['matching_printed']) == (28,28)
    assert [r['implied_disjoint_cases'] for r in out['primary_age_inversions']]==[-1107,-747]
    assert [r['implied_disjoint_cases'] for r in out['sensitivity_age_inversions']]==[-191,-243,-1309,-889]
    assert all(e['Fisher_2s']<.001 for e in pooled.values())
    return out

if __name__=='__main__':
    print(json.dumps(get(),ensure_ascii=False,indent=2))
