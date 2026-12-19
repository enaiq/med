#!/usr/bin/env python3
"""Rebuild diagnostic classifications, order checks and complete-table moment bounds."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
from math import comb, exp, sqrt

HERE=Path(__file__).resolve().parent
I=json.loads((HERE/'inputs.json').read_text(encoding='utf-8'))
D=Decimal

def rd(x,places=6):
    if isinstance(x,Fraction): x=D(x.numerator)/D(x.denominator)
    if not isinstance(x,D): x=D(str(x))
    return str(x.quantize(D(1).scaleb(-places),rounding=ROUND_HALF_UP))

def interval(s):
    x=D(s); half=D('0.5').scaleb(x.as_tuple().exponent)
    return (x-half,x+half)

def div(a,b): return D(a)/D(b)

def pct(k,n,digits=6): return rd(100*div(k,n),digits)

def chi_df4(k,ns):
    n=sum(ns); p=sum(k)/n
    q=sum((v-n1*p)**2/(n1*p*(1-p)) for v,n1 in zip(k,ns)); x=q/2
    return {'chi_squared':rd(q,9),'df':4,'p':rd(exp(-x)*(1+x),9)}

def pooled_mid_means_sd(ne,cells):
    m,s=zip(*[tuple(map(D,row)) for row in cells]); n=sum(ne)
    mu=sum(k*a for k,a in zip(ne,m))/n
    between=sum(k*(a-mu)**2 for k,a in zip(ne,m)); within=sum((k-1)*b*b for k,b in zip(ne,s))
    return mu,((between+within)/(n-1)).sqrt(),between,within

def pooled_safe_bounds(ne,cells):
    n=sum(ne); center=pooled_mid_means_sd(ne,cells)[0]
    lo_m,hi_m=[sum(ni*interval(cell[0])[i] for ni,cell in zip(ne,cells))/n for i in (0,1)]
    dist=[]
    for ni,cell in zip(ne,cells):
        low,high=interval(cell[0]); a=low-hi_m; b=high-lo_m
        dist.append([D(0) if a<=0<=b else min(abs(a),abs(b)),max(abs(a),abs(b))])
    bw=[sum((ni-1)*interval(cell[1])[i]**2+ni*d[i]**2 for ni,cell,d in zip(ne,cells,dist)) for i in (0,1)]
    return [(lo_m,hi_m),tuple((f/(n-1)).sqrt() for f in bw)]

def overlap(a,b): return max(a[0],b[0])<=min(a[1],b[1])

def minimum_missing_for_two_groups(total_mu, ns, cells):
    lo,hi=interval(total_mu); ins=[interval(cell[0]) for cell in cells]
    if lo>=max(i[1] for i in ins) or hi<=min(i[0] for i in ins):
        return {'exists_even_if_some_records_missing':False,'minimum_missing_if_same_observed_groups':None}
    best=None
    for a,b in product(*(range(1,n+1) for n in ns)):
        n=a+b; c=[(a*ins[0][j]+b*ins[1][j])/n for j in (0,1)]
        if overlap((lo,hi),tuple(c)):
            m=sum(ns)-n
            if best is None or m<best[0]: best=(m,(a,b))
    if best is None: return {'exists_even_if_some_records_missing':False,'minimum_missing_if_same_observed_groups':None}
    return {'exists_even_if_some_records_missing':True,'minimum_missing_if_same_observed_groups': best[0],
            'one_feasible_N_split_from_closed_rounding_intervals': list(best[1])}

def get_xiangya():
    x=I['xiangya_2024']; m=x['median_tables']; out=[]; pos=[]; degenerate=[]; impossible_if_integers=[]
    for s,rows in m.items():
        for g,r in zip(x['groups'],rows):
            a,b,c = [D(r[key]) for key in ('median','q1','q3')]
            xi={'group':g,'test':s,**r}
            if b>a or a>c or b>c:
                m_i,l_i,u_i=map(interval,(r['median'],r['q1'],r['q3']))
                assert D(r['median']).as_tuple().exponent==D(r['q1']).as_tuple().exponent==D(r['q3']).as_tuple().exponent
                out.append({**xi,'first_value_position':'above q3' if a>c else 'below q1',
                     'printed_gap':rd(max(b-a,a-c),1),
                     'closed_rounding_resolution_gap':rd(max(l_i[0]-m_i[1],m_i[0]-u_i[1]),2),
                     'common_precision_order_incompatible':True})
            else:
                pos.append(xi)
            if s not in ('Education','Disease'):
                if a*2!=(a*2).to_integral_value(): impossible_if_integers.append(xi)
                if b==c and b!=b.to_integral_value(): degenerate.append(xi)
    f=x['plasma_S1']; c,ftd=f['n'][:2]
    assert sum(f['n'][2:])==ftd and sum(f['female'][2:])==f['female'][1]
    control_m,control_s=map(D,f['age'][0]); ftd_m,ftd_s=map(D,f['age'][1]); ad=control_m-ftd_m
    sp=((control_s**2*(c-1)+ftd_s**2*(ftd-1))/(c+ftd-2)).sqrt()
    assert len(out)==9 and len(impossible_if_integers)==21 and len(degenerate)==5
    assert all(r['test'] not in ('Education','Disease') for r in out)
    nn=x['n']; ak=x['counts_T1']
    assert sum(nn[1:])==nn[0] and all(sum(ar[1:])==ar[0] for ar in ak.values())
    ap,ass,between,within=pooled_mid_means_sd(nn[1:],x['age_at_onset_T1'][1:]); d1=4;d2=nn[0]-5
    F=(between/d1)/(within/d2); xx=float(d2/(D(d2)+d1*F)); b=d2/2
    p=xx**b*(b+1-b*xx) # I_x(b,2), as numerator df=4.
    changes=[]
    for e,dat in x['ROC_text_section3_5'].items():
        h=x['ROC_figure6_A'][e]; changes.append({'endpoint':e,'body':dat,'fig6_A':h,'identical':dat==h})
    assert [v['endpoint'] for v in changes if not v['identical']]==['NfL']
    assert x['ROC_text_section3_5']['NfL'][2]==x['ROC_text_section3_5']['alpha_syn'][2]
    return {'order_incompatibilities':out,
            'rounding_note':'One common nondecreasing rounding function cannot reverse the order; the printed 13.2/13.3 cell just touches under closed interval arithmetic.',
            'non_half_integer_first_values_if_untransformed_integer_scores':impossible_if_integers,
            'equal_noninteger_quartiles_with_count_condition':degenerate,
            'valid_triplets_count_in_four_scales':sum(d['test'] not in ('Education','Disease') for d in pos),
            'valid_education_and_disease_duration_triplets':sum(d['test'] in ('Education','Disease') for d in pos),
            'plasma_subsample':{'ftd_n':ftd,'healthy_n':c,'full_clinical_cases':nn[0], 'wgs_healthy_n':x['wgs_control_n'],
                   'difference_from_guideline_case_denominator':I['cn2026']['plasma_claim_n']-ftd,
                   'full_case_fraction_pct':pct(ftd,nn[0],4),
                   'published_age_group_difference_years':rd(ad,3),'smd_if_parenthetic_age_values_are_SD':rd(ad/sp,6),
                   'female_subgroup_counts_close':True},
            'positive_controls':{'counts_conserve':True,
                 'chi_square_sex':chi_df4(ak['Male'][1:],nn[1:]),'chi_square_family_history':chi_df4(ak['Family history'][1:],nn[1:]),
                 'age_at_onset_rounded_summary_model':{'pooled_mean':rd(ap),'pooled_sd':rd(ass),'F':rd(F),'p':rd(p)}},
            'ROC_comparison':changes, 'only_NfL_disagreement_upper_gap':rd(D(changes[2]['body'][2])-D(changes[2]['fig6_A'][2]),3)}

def get_xuanwu():
    x=I['xuanwu_2024']; names=x['groups']; n=x['counts']['n']; out={}
    for name,allvals in x['moments'].items():
        ret={}
        orig=allvals[0]; n0=n[0]
        for part,ids in [('family_history',(1,2)),('clinical_phenotype',tuple(range(3,8)))]:
            ns=[n[j] for j in ids]; cells=[allvals[j] for j in ids]; assert sum(ns)==n0
            mu,s,*_=pooled_mid_means_sd(ns,cells); bounds=pooled_safe_bounds(ns,cells)
            r={'printed_mean_sd':orig,'part_names':[names[j] for j in ids],'part_n':ns,
                 'pooled_mean':rd(mu),'pooled_sd':rd(s),
                 'conservative_mean_interval':[rd(d,8) for d in bounds[0]],
                 'conservative_sd_interval':[rd(d,8) for d in bounds[1]],
                 'mean_feasible_by_bound':overlap(bounds[0],interval(orig[0])),
                 'sd_feasible_by_bound':overlap(bounds[1],interval(orig[1]))}
            if len(ids)==2: r['unobserved_counts_for_mean_condition']=minimum_missing_for_two_groups(orig[0],ns,cells)
            ret[part]=r
        out[name]=ret
    counts={}
    bad=[]
    for row,cs in x['counts'].items():
        if row=='n': continue
        assert cs[0]['k']==sum(r['k'] for r in cs[1:3])==sum(r['k'] for r in cs[3:])
        for c,den,g in zip(cs,n,names):
            if c['printed_pct'] is None: continue
            digits=-D(c['printed_pct']).as_tuple().exponent
            if D(pct(c['k'],den,digits))!=D(c['printed_pct']):
                bad.append({'row':row,'group':g,'k':c['k'],'n':den,'printed_pct':c['printed_pct'],'recomputed_pct':pct(c['k'],den,digits)})
        counts[row]='counts partition consistently'
    return {'pooled_moments':out,'positive_count_controls':counts,'percent_mismatches':bad}

def exact_paired_range(large,small,n):
    out=[]
    for both in range(max(0,large+small-n),min(large,small)+1):
        b=large-both;c=small-both; k=b+c
        p=min(Fraction(1), Fraction(2*sum(comb(k,i) for i in range(min(b,c)+1)),2**k))
        out.append({'both_correct':both,'large_only':b,'small_only':c,'two_sided_exact_p':rd(p,9)})
    return out

def get_atn():
    a=I['cousins_2021']; out={}
    for name,t in a['table3'].items():
        nd=sum(t['AD']); np=sum(t['FTLD']); assert (nd,np)==(67,27)
        curves=[]
        for sel in product((0,1),repeat=4):
            tp=sum(k*code for k,code in zip(t['FTLD'],sel));fp=sum(k*code for k,code in zip(t['AD'],sel));tn=nd-fp
            sen=div(tp,np);spe=div(tn,nd)
            curves.append({'positive':[c for c,flag in zip(a['model_labels_order'],sel) if flag],
                           'TP':tp,'TN':tn,'FP':fp,'FN':np-tp,
                           'sensitivity':rd(sen),'specificity':rd(spe),'accuracy':rd(div(tp+tn,np+nd)),
                           'round_pair':[rd(sen,2),rd(spe,2)]})
        matches={v:[d['positive'] for d in curves if d['round_pair']==a[v][name]] for v in ('print_abstract','print_body_3_2_2')}
        out[name]={'binary_maps':curves,'matches':matches,
            'AD_with_Aplus_tag':[sum(t['AD'][i] for i in (1,2)),nd],
            'FTLD_with_any_SNAP_tag':[sum(t['FTLD'][i] for i in (2,3)),np]}
    assert not out['nfl']['matches']['print_abstract'] and out['tau']['matches']['print_abstract']==[['pure_SNAP']]
    assert not out['nfl']['matches']['print_body_3_2_2'] and not out['tau']['matches']['print_body_3_2_2']
    return {'from_original_table3':out,'FTLD_any_SNAP_sensitivity_possible_exact_paired_tests':exact_paired_range(25,12,27),
            'AD_Aplus_tag_diagnosis_pct_both':pct(63,67),
            'version_warning':'A mixed assignment can carry both the AD and SNAP labels in a multi-label method.'}

if __name__=='__main__':
    print(json.dumps({'xiangya':get_xiangya(),'xuanwu':get_xuanwu(),'pathology_atn':get_atn()},ensure_ascii=False,indent=2))
