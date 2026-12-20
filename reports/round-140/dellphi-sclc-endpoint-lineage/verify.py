#!/usr/bin/env python3
"""Audit published aggregates and labels only. Python 3, standard library."""
from math import comb, ceil
from pathlib import Path
import json, sys

def pct(k,n):
    return 100*k/n

def binomial_upper_tail(k,n,p):
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1))

def invert_tail(k,n,prob):
    lo,hi = 0.,1.
    for _ in range(80):
        mid=(lo+hi)/2
        if binomial_upper_tail(k,n,mid) < prob:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

def exact_ci(k,n):
    return (0 if k==0 else invert_tail(k,n,.025),
            1 if k==n else invert_tail(k+1,n,.975))

def possible_counts(n,display,decimals):
    return [k for k in range(n+1) if round(pct(k,n),decimals)==display]

def fisher_two_sided(k,n,m,total_pos):
    def ways(x):
        return comb(n,x)*comb(m,total_pos-x)
    ref=ways(k)
    return sum(ways(x) for x in range(max(0,total_pos-m),min(n,total_pos)+1)
               if ways(x)<=ref) / comb(n+m,total_pos)

def main(data):
    v=data['trial304']
    assert sum(v['primary_randomised'])==509
    assert sum(v['comparator_treated'].values())==v['as_treated'][1]==244
    assert set(v['randomized_comparators'])==set(v['comparator_treated'])
    alias={"拓扑替康":"topotecan","伊利替康":"irinotecan","芦比替定":"lurbinectedin"}
    stated={alias[x] for x in v['consensus_printed_comparator_examples']}
    assert stated-set(v['randomized_comparators'])=={'irinotecan'}
    assert set(v['randomized_comparators'])-stated=={'amrubicin'}
    print("304: randomized",v['primary_randomised'],"treated",v['as_treated'],"chemotherapy",v['comparator_treated'])
    print("304: separate previously/current, current, and CNS assessable aggregates:",
          sum(v['earlier_brain_previous_or_current']),sum(v['later_current_brain']),sum(v['later_cns_fas']))
    assert [sum(v[k]) for k in ['earlier_brain_previous_or_current','later_current_brain','later_cns_fas']]==[228,197,123]
    for x,n,y,m in zip(v['later_shrinkage_ge30pct'],v['later_measurable_cns'],v['later_cns_cr'],v['later_cns_fas']):
        print("304 CNS shrinkage >=30%%: %d/%d = %.3f%%; CR: %d/%d = %.3f%%"%(x,n,pct(x,n),y,m,pct(y,m)))
    assert v['pfs_consensus_and_author_encore']['median_months'][0]==v['pfs_same_cutoff_fda_review']['medians'][0]
    diff = v['pfs_consensus_and_author_encore']['median_months'][1]-v['pfs_same_cutoff_fda_review']['medians'][1]
    assert round(diff,1)==.5 and sum(v['pfs_same_cutoff_fda_review']['event_counts'])==396
    print("304 PFS: same stated cutoff in consensus cited trial and FDA review, control medians differ by %.1f mo" % diff)
    print("304 positive controls ORR %:",[round(pct(x,n),3) for x,n in zip(v['ORR'],v['primary_randomised'])],
          "grade >=3 TRAEs %:",[round(pct(x,n),3) for x,n in zip(v['grade_ge3_trae'],v['as_treated'])])
    or_l,or_c=v['ORR']; n_l,n_c=v['primary_randomised']
    p_or=fisher_two_sided(or_l,n_l,n_c,or_l+or_c)
    rm=v['pfs_consensus_and_author_encore']['restricted_mean_months_at_12']
    assert round(rm[0]-rm[1],1)==1.0
    print(f'304 ORR descriptive check, crude Fisher two-sided P={p_or:.9f}; 12-month RMST display difference {rm[0]-rm[1]:.1f} mo')
    q=data['trial301']; w=q['oral_8015_slide_9']; s=q['oral_8015_slide_7']; a=q['asia']
    assert sum(w['measurable_by_dose'])==w['all']==17
    assert w['measurable_by_dose'][1]==14
    m=s['dose_10mg_groups'][0]; pub=q['asco_written_abs']
    assert possible_counts(m,s['brain_systemic_ORR_pct'],0)==[12]
    assert possible_counts(pub['dose_10mg_groups'][0],pub['dose_10mg_systemic_ORR_pct_brain'],1)==[12]
    n=w['all']; dcr=w['intracranial_disease_control']
    calc=[round(100*x,1) for x in exact_ci(dcr,n)]
    assert calc==w['intracranial_disease_control_reported_ci_pct']
    print("301 CNS: 30%% cut, %d/%d=%.4f%% at cut; disease control is %d/%d=%.4f%%, 95%% exact CI %s" %
          (w['shrinkage_at_or_above'],n,pct(w['shrinkage_at_or_above'],n),dcr,n,pct(dcr,n),calc))
    x=a['complete_responses']+a['partial_responses']
    assert x==19 and a['parts12_efficacy']+a['part3']==a['parts123_safety']==43
    assert possible_counts(a['parts123_safety'],a['ORR_pct'],1)==[]
    assert possible_counts(a['parts12_efficacy'],a['ORR_pct'],1)==[19]
    assert [round(100*x,1) for x in exact_ci(x,a['parts12_efficacy'])]==a['ORR_ci_pct']
    print("301 Asian sites: ORR %d/41 = %.3f%%; compatible numerators with 43: []" %(x,pct(x,41)))
    p=data['pooled_safety']; total=p['total']; threshold=p['table_all_grade_threshold_pct']
    assert sum(p['by_trial'])==total==473
    k,printed=p['consensus_dyspnea']['any']
    assert round(pct(k,total),1)==printed==11.0
    print("Pooled dyspnea %d/%d=%.3f%%, at least %d cases needed for raw %.0f%% threshold"%
          (k,total,pct(k,total),ceil(total*threshold/100),threshold))
    assert p['consensus_ICANS_any_pct']==p['fda_label_preferred_term_ICANS_pct']==4.7
    assert round(p['fda_label_broad_ICANS_consistent_pct']-p['fda_label_preferred_term_ICANS_pct'],1)==5.3

if __name__=="__main__":
    file=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    main(json.loads(file.read_text(encoding="utf-8")))
