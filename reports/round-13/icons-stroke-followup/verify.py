#!/usr/bin/env python3
"""Audit ICONS published aggregates. Python 3 standard library."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from statistics import NormalDist
import json
import math
import re
import xml.etree.ElementTree as ET

P=Path(__file__).resolve().parent
z=NormalDist().inv_cdf(.975)
normalize=lambda s:' '.join(s.replace('\u00a0',' ').split())

def source(liao,zuo,baseline,trajectory):
    L=ET.parse(liao); Z=ET.parse(zuo); B=ET.parse(baseline); T=ET.parse(trajectory)
    def all_rows(x,tid,section='tbody'):
        return [[normalize(''.join(c.itertext())) for c in row]
            for row in x.findall(f".//table-wrap[@id='{tid}']/table/{section}/tr")]
    def no(s):return int(re.match(r'^([0-9,]+)',s)[1].replace(',',''))
    def trip(s):return [float(r) for r in re.findall(r'\d+\.\d+',s)]
    binary={}; separated={}
    for i in [2,3,4,5,6]:
        raw=all_rows(L,f'Tab{i}')
        if i in [2,5]:
            cols=all_rows(L,f'Tab{i}','thead')[0]
            ds=[int(re.search(r'n\s*=\s*(\d+)',v)[1]) for v in cols[1:3]]
            binary[str(i)]={k:{'outcome':r[0],'n_CI_NCI':ds,'events_CI_NCI':[no(s) for s in r[1:3]],
                    'OR_CI':trip(r[3]),'P':r[4]} for k,r in zip(['mRS','SIS16'],raw)}
        else:
            grouped={}
            key=None
            for r in raw:
                if len(r)<6:
                    key='mRS' if 'mRS' in r[0] else 'SIS16'
                    grouped[key]=[]
                    continue
                a,b=map(int,re.match(r'(\d+)/(\d+)',r[1]).groups())
                grouped[key].append({'label':next(c for c in r[0].split() if c in ['A','B','C','D']),
                               'n':b,'events':a,'OR_CI':trip(r[2]),'P':r[3],
                               'adjusted_OR_CI':trip(r[4]),'adjusted_P':r[5]})
            separated[str(i)]=grouped
    assert list(binary)==['2','5']
    z2=all_rows(Z,'BMJOPEN2016011310TB2')
    z4=all_rows(Z,'BMJOPEN2016011310TB4')
    z1=all_rows(Z,'BMJOPEN2016011310TB1')
    b2=all_rows(B,'T2')
    nihss=next(r for r in b2 if r[0].startswith('Median NIHSS'))
    t2=all_rows(T,'T0002')
    return {'binary_outcomes':binary,'trajectory_outcomes':separated,
      'zuo_CI_and_NCI_reference_n':[int(z1[0][3]),int(z1[0][2])],
      'zuo_roc_uncorrected_table2':z2,'zuo_reference_2x2_table4':[list(map(int,r[1:3])) for r in z4],
      'registry_nihss_table2':nihss,
      'early_ICONS_serial_prevalence_first_two_rows':t2[:2]}

def values(e,n,a,N):
    ab=(e,n-e,a,N-a)
    or_=ab[0]*ab[3]/(ab[1]*ab[2])
    se=math.sqrt(sum(1/x for x in ab))
    return (or_,or_*math.exp(-z*se),or_*math.exp(z*se),math.erfc(abs(math.log(or_)/se)/math.sqrt(2)))

def pair(e,n,a,N):return values(e,n,a,N)[:3]
def rounded(x,p): return abs(x-p)<=.005+1e-12
def compare(t,pr):return all(rounded(x,b) for x,b in zip(t,pr))

def invert(margins,groups,complete_edges=False,known_sub_events=True):
    Nc,Na=margins['n_CI_NCI']
    Ec,Ea=margins['events_CI_NCI']
    ns=[r['n'] for r in groups]
    es=[r['events'] for r in groups]
    A,B,C,D=range(4)
    target={i:groups[i]['OR_CI'][:(3 if complete_edges else 1)] for i in range(1,4)}
    solved=[]
    for a_n in range(ns[A],Na-ns[C]+1):
        c_n=Na-a_n
        for a_e in range(es[A] if known_sub_events else 1,Ea-(es[C] if known_sub_events else 1)+1):
            c_e=Ea-a_e
            if not 0<a_e<a_n or not 0<c_e<c_n: continue
            if known_sub_events and (a_n-a_e<ns[A]-es[A] or c_n-c_e<ns[C]-es[C]): continue
            if not compare(pair(c_e,c_n,a_e,a_n),target[C]):continue
            odds=a_e/(a_n-a_e); lo,hi=[odds*(target[B][0]+d) for d in [-.005,.005]]
            for b_n in range(ns[B],Nc-ns[D]+1):
                d_n=Nc-b_n
                for b_e in range(max(es[B] if known_sub_events else 1,math.ceil(b_n*lo/(1+lo)-1e-10)),
                                  min(Ec-(es[D] if known_sub_events else 1),math.floor(b_n*hi/(1+hi)+1e-10))+1):
                    d_e=Ec-b_e
                    if not 0<b_e<b_n or not 0<d_e<d_n: continue
                    if known_sub_events and (b_n-b_e<ns[B]-es[B] or d_n-d_e<ns[D]-es[D]):continue
                    if compare(pair(b_e,b_n,a_e,a_n),target[B]) and compare(pair(d_e,d_n,a_e,a_n),target[D]):
                        solved.append({'n':[a_n,b_n,c_n,d_n],'events':[a_e,b_e,c_e,d_e]})
    return solved

def fisher(a,b,c,d):
    @lru_cache(None)
    def lc(n,k):return math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
    nn=a+b+c+d; r1=a+b; c1=a+c; c2=b+d
    lp=lambda x:lc(c1,x)+lc(c2,r1-x)-lc(nn,r1)
    obs=lp(a)
    return min(1.,math.fsum(math.exp(q) for i in range(max(0,r1-c2),min(r1,c1)+1)
                 if (q:=lp(i))<=obs+1e-10))

def three_ways(e,n,a,N):
    r=values(e,n,a,N)
    return {'OR':r[0],'CI':r[1:3],'p_wald':r[3],'p_fisher':fisher(e,n-e,a,N-a)}

def roc(c):
    np,nn=c['zuo_CI_and_NCI_reference_n']
    (a,b),(d,e)=c['zuo_reference_2x2_table4']
    assert a+b==np and d+e==nn
    def rates(tp,tn):
        fn,fp=np-tp,nn-tn
        return [tp/np,tn/nn,tp/(tp+fp) if tp+fp else -1,tn/(tn+fn) if tn+fn else -1,(tp+tn)/(np+nn)]
    def implied_prevalence(rates):
        # Necessary outer constraints for any common 2x2, including real weights.
        # PPV, NPV and accuracy must all imply the same reference positivity.
        rate_intervals=[(x-.005,x+.005) for x in rates]
        s_,p_,ppv,npv,acc=rate_intervals
        ppv_odds=[(c/(1-c))*(1-b)/a for a,b,c in product(s_,p_,ppv)]
        npv_odds=[((1-c)/c)*b/(1-a) for a,b,c in product(s_,p_,npv)]
        if not (s_[0]>p_[1] or p_[0]>s_[1]):
            accs=(0.,1.)
        else:
            accs=[(c-b)/(a-b) for a,b,c in product(s_,p_,acc)]
        f=lambda u:u/(1+u)
        rr={'from_PPV':[f(min(ppv_odds)),f(max(ppv_odds))],
            'from_NPV':[f(min(npv_odds)),f(max(npv_odds))],
            'from_classification_accuracy':[max(0.,min(accs)),min(1.,max(accs))]}
        return dict(rr,overlap=max(x[0] for x in rr.values()) <= min(x[1] for x in rr.values()))
    considered=[]
    for raw in c['zuo_roc_uncorrected_table2']:
        label,*rate=raw
        pub=list(map(float,rate))
        viable_pair=[[i,j] for i in range(np+1) for j in range(nn+1) if compare(rates(i,j)[:2],pub[:2])]
        considered.append({'split':label,'printed_Se_Sp_PPV_NPV_accuracy':pub,
          'TP_on_sensitivity_grid':[i for i in range(np+1) if rounded(i/np,pub[0])],
          'TN_on_specificity_grid':[i for i in range(nn+1) if rounded(i/nn,pub[1])],
          'TP_TN_given_sensitivity_specificity_with_derived_metrics':[[i,j,rates(i,j)] for i,j in viable_pair],
          'TP_TN_given_all_five':[[i,j] for i,j in viable_pair if compare(rates(i,j),pub)],
          'implied_reference_prevalence_from_printed_metrics':implied_prevalence(pub)})
    se=[r['printed_Se_Sp_PPV_NPV_accuracy'][0] for r in considered]
    sp=[r['printed_Se_Sp_PPV_NPV_accuracy'][1] for r in considered]
    return {'case_control_n':[np,nn],'reference_TP_FN_FP_TN':[a,b,d,e], 'reference_rates_Table4':rates(a,e),
            'row_checks':considered,'sensitivity_adjacent_decreases':sum(x>y for x,y in zip(se,se[1:])),
            'specificity_adjacent_increases':sum(x<y for x,y in zip(sp,sp[1:])),
            'specificity_adjacent_decreases_if_reversed_orientation':sum(x>y for x,y in zip(sp,sp[1:]))}

def audit(c):
    s=c['trajectory_outcomes']; m=c['binary_outcomes']
    modes={}
    for k in s['3']:
        modes[k]={tag:invert(m['2'][k],s['3'][k],full,events)
          for tag,full,events in [('OR_only',False,True),('OR_and_CI',True,True),('OR_only_without_event_subset_constraint',False,False)]}
    n_sis={tuple(x['n']):[] for x in modes['SIS16']['OR_only']}
    for x in modes['SIS16']['OR_only']: n_sis[tuple(x['n'])].append(x['events'])
    common=[{'n':x['n'],'mRS_events':x['events'],'SIS16_events':y} for x in modes['mRS']['OR_only']
         for y in n_sis.get(tuple(x['n']),[])]
    assert len(common)==1,common
    mode_loose={tuple(x['n']) for x in modes['mRS']['OR_only_without_event_subset_constraint']}
    mode_loose&={tuple(x['n']) for x in modes['SIS16']['OR_only_without_event_subset_constraint']}
    joint=common[0]
    exact_reported={}
    for tb,scales in s.items():
        exact_reported[tb]={}
        for k,w in scales.items():
            a,N=w[0]['events'],w[0]['n']
            out=[]
            for i,u in enumerate(w[1:],start=1):
                obj=three_ways(u['events'],u['n'],a,N)
                out.append({'group':u['label'],'published_OR_CI':u['OR_CI'],'published_p':u['P'],
                    'same_printed_count_recomputed':obj,
                    'printed_OR_matches_same_printed_counts':rounded(obj['OR'],u['OR_CI'][0]),
                    'printed_OR_CI_matches_same_printed_counts':compare([obj['OR'],*obj['CI']],u['OR_CI'])})
                if tb=='3':
                    out[-1]['conditional_full_1675_reconstruction'] = three_ways(joint[k+'_events'][i],
                           joint['n'][i],joint[k+'_events'][0],joint['n'][0])
                    r=out[-1]['conditional_full_1675_reconstruction']
                    out[-1]['published_OR_CI_rounding_match_full_1675'] = [
                        rounded(xx,yy) for xx,yy in zip([r['OR'],*r['CI']],u['OR_CI'])]
            exact_reported[tb][k]=out
    retained=[v['n'] for v in s['3']['mRS']]
    assert retained==[v['n'] for v in s['4']['mRS']]==[v['n'] for v in s['6']['mRS']]
    exact_binary={}
    for t,x in m.items():
        exact_binary[t]={}
        for k,item in x.items():
            n,N=item['n_CI_NCI']; e,a=item['events_CI_NCI']
            rr=three_ways(e,n,a,N)
            exact_binary[t][k]={'any_p_published':item['P'],'OR_CI_published':item['OR_CI'],
                'raw_metrics':rr,'reported_OR_CI_rounding_match':[
                     rounded(xx,yy) for xx,yy in zip([rr['OR'],*rr['CI']],item['OR_CI'])]}
    sens={}
    for j,t in [('3m','3'),('12m','4')]:
        counts=[sum(d['events'] for d in s[t][key]) for key in ['mRS','SIS16']]
        sens[j]={key:{'events':n,'published_same_denominator':sum(retained),
             'observed_percent':100*n/sum(retained)}for key,n in zip(['mRS','SIS16'],counts)}
        if t=='4':
            n0=sum(joint['n'])
            for obj in sens[j].values():
                obj['if_all_lost_no_event_then_all_lost_event_percent_range']=[100*obj['events']/n0,
                       100*(obj['events']+n0-sum(retained))/n0]
    roc_result=roc(c)
    start=2625; after_n=1925; n1675=1675; n1054=1054
    nearest_75=math.ceil(.75*start)
    assert c['registry_nihss_table2'][1]=='3 (1–5)',c['registry_nihss_table2']
    return {'raw_v_published_outcome_tables':exact_reported,'binary_controls':exact_binary,
            'inverse_counts_by_model':modes,'inverse_joint_counts':joint,
            'inverse_joint_denominators_without_same_endpoint_event_subset_requirement':sorted(map(list,mode_loose)),
            'retention_counts_3_month_to_1_year':{'groups_n':retained,
               'counts_excluded_with_missing_mRS_1y':[a-b for a,b in zip(joint['n'],retained)]},
            'mRS_and_SIS_counts_in_1054':sens,'NIHSS_same_measurement_check':{
               'flow_start_N':start,'flow_reported_removed_NIHSS_over5':start-after_n,
               'protocol_same_nominal_N':start,'protocol_Q3':5,
               'nearest_rank_Q75_1_indexed':nearest_75,'max_after_Q3_observations':start-nearest_75,
               'published_def_minor_text_leq':3, 'flow_remainder':[after_n,n1675,n1054]},
             'threshold_validation':roc_result}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--capture',nargs=4,metavar=('LIAO_XML','ZUO_XML','BASELINE_XML','LIAO2020_XML'))
    ap.add_argument('--verify-from',nargs=4,metavar=('LIAO_XML','ZUO_XML','BASELINE_XML','LIAO2020_XML'))
    a=ap.parse_args()
    if a.capture:out=source(*a.capture)
    else:
        c=json.loads((P/'cells.json').read_text())
        if a.verify_from:assert c==source(*a.verify_from)
        out=audit(c)
    print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
if __name__=='__main__':main()
