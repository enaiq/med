#!/usr/bin/env python3
"""Cervical screening: reconstruct denominators without treating adjusted arms as observed.
Optional --raw-dir confirms archived source metadata, exact primary tables, and their hashes.
"""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
import hashlib, json, re
from math import exp,log1p
from subprocess import run
from pathlib import Path
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
args=p.parse_args()
d=json.loads((HERE/'source-values.json').read_text())
w=d['wu2017'];z=d['zhang2021']

def pct(n,b):return Decimal(n)*100/Decimal(b)
def rate(n,b):return Decimal(n)/Decimal(b)
def rd(v,s):
    return str(v.quantize(Decimal(1).scaleb(-len(s.partition('.')[2])),rounding=ROUND_HALF_UP))

tests={}
wu={}
for j,(end,rs) in enumerate(w['table3'].items()):
    cases=w['actual_confirmed_cases'][j]
    for r in rs:
        n=r['tp']; label=end+'_S'+str(r['s'])
        assert rd(pct(n,r['referred']),r['ppv_pct'])==r['ppv_pct']
        sample=[b for b in range(n,w['valid_screening_tests_both']+1) if rd(pct(n,b),r['se_pct'])==r['se_pct']]
        assert len(sample)==1,label
        wp=sample[0]
        wu[label]={'identified_cases':n,'observed_case_denominator_needed_for_printed_sensitivity':wp,
            'all_histologically_confirmed_cases':cases,'print_sensitivity_pct':r['se_pct'],
            'if_common_observed_case_denominator_sensitivity_pct':float(pct(n,cases)),
            'referrals_per_case':r['referred']/n}
        for assay in ('cytology','hpv'):
            s=r[assay+'_per_case']
            ns={m for m in range(w['valid_screening_tests_both']+1) if rd(rate(m,n),s)==s}
            old=tests.get((r['s'],assay),ns)
            tests[(r['s'],assay)]=old & ns
assert [wu[k]['observed_case_denominator_needed_for_printed_sensitivity'] for k in wu]==[132,132,140,140,85,85,87,87]
tests0={f'S{q[0]}_{q[1]}':[min(n),max(n)] for q,n in tests.items()}
assert all(v[1]<w['valid_screening_tests_both'] for v in tests0.values())

youden=[]
for r in w['table1_adjusted_diagnostic_cells']:
    q=rate(*r['se'])+rate(*r['sp'])-Decimal(1)
    assert rd(q,r['youden_display'])==r['youden_display']
    youden.append({'Youden':float(q),'print':r['youden_display']})

nr=z['n_randomized'];n=sum(nr)
neg=[a-b for a,b in zip(nr,z['baseline']['Positive'])]
af=[t[0] for t in z['24_month_table2']['Participants']]
af_all=z['24_month_etable2_all_returned']['Participants']
pools=[(0,2),(1,3),(4,)]
flows=[[sum(nr[i] for i in arms),sum(z['baseline']['CIN2+ yield'][i] for i in arms),
        *z['etable1_followed_lost_grouped_by_test'][g]] for g,arms in enumerate(pools)]
assert all(total-cin2==follow+lost for total,cin2,follow,lost in flows)
assert all(follow==sum(af_all[i] for i in arms) for (_,_,follow,_),arms in zip(flows,pools))
eligible=sum(f+l for _,_,f,l in flows)
mis=[]
for e,cs in z['24_month_table2'].items():
    for j,(k,v) in enumerate(cs):
        e0=rd(pct(k,nr[j]),v)
        if e0!=v:mis.append([e,z['arms'][j],k,v,e0,rd(pct(k,af[j]),v)])
assert mis==[['CIN3+ yield','urban-HPV',5,'0.04','0.03','0.04']]

# Exact equal-tailed binomial interval, inversion of binomial CDF; x is small and n is large.
def binom_le(k,n,p):
    if p<=0:return 1.0
    if p>=1:return 0.0 if k<n else 1.0
    t=exp(n*log1p(-p));s=t
    for j in range(1,k+1):
        t *= ((n-j+1)/j)*p/(1-p)
        s += t
    return min(1.0,s)

def solve(k,n,target):
    a,b=0.0,1.0
    for _ in range(80):
        x=(a+b)/2
        if binom_le(k,n,x)>target:a=x
        else:b=x
    return (a+b)/2

def cp(x,n):return [100*solve(x-1,n,.975),100*solve(x,n,.025)]
cis={}
for g,x,dn in [('table2_record_over_randomized',5,18176),('table2_record_over_returned_baseline_negative',5,12304),
               ('etable2_all_follow_up_over_randomized',8,18176),
               ('positive_control_baseline_urban_hpv_CIN3+',61,18176)]:
    a,b=cp(x,dn)
    cis[g]={'n_and_d':[x,dn],'pct':float(pct(x,dn)),'exact_binomial_CI_pct':[a,b],
            'lower_bound_rounded_at_two_decimals':round(a,2)}
assert [u['lower_bound_rounded_at_two_decimals'] for u in list(cis.values())[:3]]==[.01,.01,.02]

base={}
for e in ('CIN2+ yield','CIN3+ yield'):
    vals=z['baseline'][e]
    base[e]=[float(rate(vals[a],nr[a])/rate(vals[b],nr[b])) for a,b in ((0,1),(2,3),(2,4))]

if args.raw_dir:
    rr=json.loads((HERE/'sources.json').read_text())['frozen_downloads']
    for fn,f in rr.items():
        b=(args.raw_dir/fn).read_bytes()
        assert len(b)==f['bytes'] and hashlib.sha256(b).hexdigest()==f['sha256'],fn
    def rtxt(el):return ' '.join(''.join(el.itertext()).split())
    q=ET.parse(args.raw_dir/'PMC7774051.1.xml')
    t=q.find('.//table-wrap[@id="coi200099t2"]')
    tt=rtxt(t)
    for s in ('12 304 (67.7)','5 (0.04) [0.02-0.1]','18 176','122 (0.7)'):
        assert s in tt,s
    a=ET.parse(args.raw_dir/'PMC5430103.1.xml')
    wt=a.find('.//table-wrap[@id="cam41060-tbl-0003"]')
    for s in ('423/96','461/110','423/69','461/74','81.2','110.1/110.1'):
        assert s in rtxt(wt),s
    subpdf=run(['pdftotext','-f','5','-l','6','-layout',
                str(args.raw_dir/'jamaoncol-e206575-s002.pdf'),'-'],
               check=True,capture_output=True,text=True).stdout
    assert all(x in subpdf for x in ('24903','8445','12145','3829','8367','2718','(0.04) [0.02-0.1]'))
    # The number 8 is in the count line immediately above the printed CI.
    assert re.search(r'\b8\s+6\s+0\.7[^\n]*\n\s*CIN3\+ yield',subpdf), 'eTable2 count anchor'
    abb=json.loads((args.raw_dir/'jones2023.epmc.json').read_text())['resultList']['result'][0]['abstractText']
    for s in ('43,230','72%','93%','Co-tests constituted only 46% of HPV tests'):
        assert s in abb,s

out={
 'jones_distinct_reported_denominators':d['jones2023'],
 'wu_table3_counts_and_compatible_case_denominators':wu,
 'wu_compatible_shared_screening_activity_counts_across_two_endpoints':tests0,
 'wu_adjusted_table1_Youden_positive_control':youden,
 'zhang_unweighted_counts_and_baselines':{
    'total_randomized':n,'baseline_primary_test_negative_by_subtracting_positive_count_from_randomized':sum(neg),
    'eTable1_group_flow_randomized_detected_CIN2plus_followed_lost':flows,
    'eTable1_routine_follow_up_denominator_after_excluding_baseline_CIN2plus_in_arithmetic':eligible,
    'routinely_followed_percent_using_eTable1_group_denominators':float(pct(sum(af_all),eligible)),
    'screened_by_24_month_for_baseline_negatives':sum(af),
    'all_participants_screened_by_24_month':sum(af_all),
    'negative_follow_up_pct_over_randomized':float(pct(sum(af),n)),
    'negative_follow_up_pct_over_negative_eligible':float(pct(sum(af),sum(neg))),
    'all_follow_up_pct_over_randomized':float(pct(sum(af_all),n)),
    'baseline_unweighted_RRs_urban_vs_cyt_rural_vs_cyt_rural_vs_via':base,
    'urban_hpv_follow_up_positives_pct_over_randomized_and_returned':[
        float(pct(1320,18176)),float(pct(1320,12304))],
    'all_25_printed_table2_24mo_percentages_vs_n_randomized_residuals':mis,
    'one_selected_24mo_cin3_row_CI_diagnostic':cis
 },
 'resource_count_scope':{
    'CIN2+_genotyping_preferred_to_cytology_first_at_equal_cost_ignored_colpo_iff_HPV_to_cytology_unit_cost_below':103.1/96.8,
    'CIN2+_genotyping_minus_cytology_first_resource_coefficients_cytology_HPV_colpo':[-103.1,96.8,-.2],
    'CIN3+_same_comparison_resource_coefficients':[-142.8,144.1,.1]
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2))
