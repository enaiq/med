#!/usr/bin/env python3
"""Rebuild discrete clinical strata and audit integer diagnostic/reporting summaries."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
import json
from math import comb
from pathlib import Path

D = Decimal
HERE = Path(__file__).resolve().parent
I = json.loads((HERE/'inputs.json').read_text(encoding='utf-8'))

def rd(value,digits):
    if isinstance(value,Fraction):
        value=D(value.numerator)/D(value.denominator)
    return value.quantize(D(1).scaleb(-digits),rounding=ROUND_HALF_UP)

def pct(k,n): return Fraction(100*k,n)

def candidates(n,p):
    q=D(p); places=-q.as_tuple().exponent
    return [k for k in range(n+1) if rd(pct(k,n),places)==q]

def range_int(k,p,max_n):
    q=D(p); places=-q.as_tuple().exponent
    return [n for n in range(max(k,1),max_n+1) if rd(pct(k,n),places)==q]

def grid():
    c=I['classification']; versions=c['publications']
    cm=c['core_count_range'][1]; bm=c['indicative_positive_count_range'][1]
    def apply_rules(rule,core,marker):
        return [s for s,conditions in rule.items() if any(cl<=core<=ch and bl<=marker<=bh for cl,ch,bl,bh in conditions)]
    out=[]
    for core,marker in product(range(cm+1),range(bm+1)):
        out.append({'core': core, 'positive_indicative':marker, 'distinct_binary_patterns':comb(cm,core)*comb(bm,marker),
                    'classification':{v: apply_rules(r,core,marker) for v,r in versions.items()}})
    first=list(versions)[0]; pending=[]
    summary={}
    for title in versions:
        diff=[r for r in out if r['classification'][title]!=r['classification'][first]]
        overlapping=[r for r in out if len(r['classification'][title])>1]
        reference_only=[r for r in out if r['classification'][first] and not r['classification'][title]]
        summary[title]={'differing_grid_cells': len(diff),'overlap_cells':len(overlapping),
                        'dropped_grid_cells':len(reference_only),
                        'differing_binary_patterns':sum(r['distinct_binary_patterns'] for r in diff),
                        'overlap_binary_patterns':sum(r['distinct_binary_patterns'] for r in overlapping),
                        'dropped_binary_patterns':sum(r['distinct_binary_patterns'] for r in reference_only)}
    assert summary['2021_chin_j_geriatr_table_2']==summary['2025_chin_j_neurol_p110']=={
       'differing_grid_cells':4,'overlap_cells':3,'dropped_grid_cells':1,
       'differing_binary_patterns':32,'overlap_binary_patterns':28,'dropped_binary_patterns':4}
    assert not any(summary[list(versions)[-1]].values())
    return {'table':out,'summary':summary, 'number_of_binary_patterns':sum(r['distinct_binary_patterns'] for r in out)}

def estimate_from_rounded(np,nn,se,sp):
    return [{'TP':tp, 'FN':np-tp,'TN':tn,'FP':nn-tn, 'trace':tp+tn,'n':np+nn,
            'sensitivity_pct': str(rd(pct(tp,np),6)), 'specificity_pct':str(rd(pct(tn,nn),6)),
            'accuracy_pct':str(rd(pct(tp+tn,np+nn),6))}
            for tp,tn in product(candidates(np,se),candidates(nn,sp))]

def exact_p_on_all_moves(k): return str(rd(Fraction(2,2**k),8)) if k else '1.00000000'

def ferman():
    f=I['ferman_2011']; pa=f['reference_positive']; na=f['reference_negative']; ps,ns=f['rbd_history_by_pathology']
    results={p['name']:estimate_from_rounded(pa,na,p['sensitivity'],p['specificity']) for p in f['published_whole_pct_pairs']}
    early=[v[0] for v in list(results.values())[:3] if len(v)==1]
    assert len(early)==3 and [r['trace'] for r in early]==[182,185,187]
    moves=[]
    for j,k in [(0,1),(0,2),(1,2)]:
        assert early[j]['TN']==early[k]['TN']==99
        n=early[k]['TP']-early[j]['TP']
        moves.append({'from':list(results)[j],'to':list(results)[k], 'new_correct':n,'new_incorrect':0,
                      'accuracy_percentage_point_change':str(rd(pct(n,pa+na),6)),
                      'accuracy_ratio':str(rd(Fraction(early[k]['trace'],early[j]['trace']),6)),
                      'mcnemar_exact_two_sided_p_conditional':exact_p_on_all_moves(n)})
    raw_or=Fraction(ps*(na-ns),(pa-ps)*ns)
    raw_pr=Fraction(ps,ps+ns)/Fraction(pa-ps,(pa+na)-(ps+ns))
    return {'same_autopsy_comparisons':results,'nested_rules_from_same_cases':moves,
            'RBD_by_pathology_percentages':[str(rd(pct(ps,pa),6)),str(rd(pct(ns,na),6))],
            'history_unadjusted_case_probability_ratio':str(rd(raw_pr,8)), 'history_unadjusted_odds_ratio':str(rd(raw_or,8))}

def mccleery():
    out={}
    for r in I['mccleery_2015']['sets']:
        out[r['name']]=estimate_from_rounded(r['reference_positive'],r['n']-r['reference_positive'],r['sensitivity'],r['specificity'])
    assert out['A_selected_clinical_DLB_and_AD_semiquantitative'][0]['TN']==12
    return out

def mckeith():
    m=I['mckeith_2007']; assert sum(m[k] for k in ('probable','possible','non_dlb_dementia','without_panel_diagnosis'))==m['total']
    return {'all_scanned':m['total'],'primary_group_n':[m['probable'],m['non_dlb_dementia']],
            'primary_comparison_n':m['probable']+m['non_dlb_dementia'],
            'round_average_to_whole_pct':[str(rd(D(m[key]),0)) for key in ('published_average_sensitivity_pct','published_average_specificity_pct')]}

def sex():
    y=I['yue_2016_ji_county']; cs=y['chiu_2023_table_1']; ma,fe=cs['dlb_cases']; n=y['total']; known=ma+fe
    valid_k=candidates(n,y['overall_pct']); assert valid_k==[known]
    all_de=range_int(known,y['among_dementia_pct'],n)
    d_pairs=[(m,f) for m,f in product(range_int(ma,cs['sex_specific_dementia_pct'][0],n),range_int(fe,cs['sex_specific_dementia_pct'][1],n)) if m+f in all_de]
    n_pairs=[(m,f) for m,f in product(range_int(ma,cs['sex_specific_all_pct'][0],n),range_int(fe,cs['sex_specific_all_pct'][1],n)) if m+f==n]
    assert d_pairs==[(198,376)] and n_pairs and all_de==[574]
    p_lo,p_hi=sorted(Fraction(ma*f,fe*m) for m,f in n_pairs)[::len(n_pairs)-1]
    male,female=map(D,y['cn2020_component_pct']); p0,p1=map(D,cs['sex_specific_all_pct'])
    return {'unique_case_count':[known], 'unique_overall_dementia_count_if_crude':[574],
            'integer_symptom_counts_by_published_percentage':[candidates(known,v) for v in y['symptom_pct']],
            'underlying_case_count_ratio':str(rd(Fraction(ma,fe),8)),
            'printed_component_ratio':str(rd(male/female,8)),
            'ratio_of_rounded_sex_specific_participant_prevalences':str(rd(p0/p1,8)),
            'feasible_male_female_dementia_denominators_if_crude':d_pairs,
            'feasible_male_female_population_denominator_pairs_if_crude':n_pairs,
            'sex_specific_crude_prevalence_ratio_range_if_cases_and_margins_hold':[str(rd(p_lo,8)),str(rd(p_hi,8))]}

if __name__=='__main__':
    print(json.dumps({'rule_grid':grid(),'ferman_2011':ferman(),'mccleery_2015':mccleery(),
                      'mckeith_2007':mckeith(),'yue_2016_ji_county':sex()},ensure_ascii=False,indent=2))
