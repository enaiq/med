#!/usr/bin/env python3
"""Public aggregate audit of meningioma tables; optional raw cross-checks (no case exports)."""
import argparse
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET
from zipfile import ZipFile

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--raw-dir', type=Path, help='Official documents listed in sources.json, optionally fetched via --fetch')
ap.add_argument('--fetch', action='store_true', help='Retrieve frozen public sources into --raw-dir if absent')
args=ap.parse_args()
if args.fetch and not args.raw_dir:
    ap.error('--fetch requires --raw-dir')
def load(name):
    return json.loads((here/name).read_text())
D=load('source-values.json')
S=load('sources.json')
def pc(k,n):
    return float(round(Fraction(100*k,n),8))
def display(num,places=0):
    return Decimal(str(num)).quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP)
def sf(z): return .5*math.erfc(z/math.sqrt(2))
def binom(n,k,p): return sum(math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(k,n+1))
def flatten(x): return ' '.join(' '.join(x.itertext()).split())
B=D['bevacizumab']; R=D['registry']; E=D['eortc1320']; W=D['swog']; T=D['radiotherapy']
men_lo=[pc(n-m,n) for n,m in zip(B['table1_meningioma_n'],B['table1_meningioma_end_at_or_before_6'])]
mixed_lo=[pc(n-m,n) for n,m in zip(B['table1_all_same_grade_labels_n'],B['table1_all_same_grade_labels_end_at_or_before_6'])]
reg_pr_pp=pc(1,E['per_protocol'][0]); reg_pr_itt=pc(1,E['randomized'][0])
z80=1.2815515655446004; z95=1.959963984540054
se=(math.log(E['pfs_ci_unrounded_registry'][1])-math.log(E['pfs_ci_unrounded_registry'][0]))/(2*z80)
wald95=[math.exp(math.log(E['pfs_hr'])-z95*se),math.exp(math.log(E['pfs_hr'])+z95*se)]
min_se=2/math.sqrt(sum(E['per_protocol_pfs_events']))
# Bound for printed endpoints rounded to 0.01 under a same-coefficient, standard Wald Cox interval.
lo,hi=E['pfs_ci_as_printed']
max_se_if_95=math.log((hi+.005)/(lo-.005))/(2*z95)
assert max_se_if_95 < min_se
g2=sum(v[0] for v in R['meningioma'].values() if v[1].endswith('/1'))
g3=sum(v[0] for v in R['meningioma'].values() if v[1].endswith('/3'))
rt=T['rtog_middle_original']; hiR=T['rtog_high_original']; x=T['roam']
out={
 "bev": {
   "standard_km6_lower_bound_same_table1_meningioma_rows":men_lo,
   "standard_km6_lower_bound_if_all_labels_including_other_pathology":mixed_lo,
   "china_four_values_equal_primary_results_and_trial_registration":B['china_p466_pfs6']==B['article_results_pfs6']==B['trial_registration_pfs6'],
   "china_minus_primary_table2_percentage_points":[a-b for a,b in zip(B['china_p466_pfs6'],B['article_table2_pfs6'])],
   "printed_registry_value_below_standard_km_lower_after_whole_pc_rounding":[v+.5<b for v,b in zip(B['trial_registration_pfs6'],men_lo)],
   "original_table2_value_below_same_lower_bound_after_whole_pc_rounding":[v+.5<b for v,b in zip(B['article_table2_pfs6'],men_lo)],
   "figure2b_grade3_original_raster_pct_range": [round(100*(346-y)/(346-38),9) for y in (190,187)],
   "original_table2_who2_sum_of_response_counts":sum(B['article_table2_who2_response_counts']),
   "paper_results_grade_margins_sum":sum(B['article_results_grade_numbers_quoted']),
   "pr_all_table1_vs_registration": [B['table1_all_diagnoses_pr'],B['trial_registration_total_pr']]
 },
 "national_registry": {
   "WHO2016_grade_II_rows":g2, "WHO2016_grade_III_rows":g3, "WHO2016_II_III_rows":g2+g3,
   "grade_III_percent_of_tumors":pc(g3,R['total_tumors']),
   "grade_II_III_percent_of_tumors":pc(g2+g3,R['total_tumors']),
   "2016_grade_II_plus_anaplastic_percent_of_tumors":pc(g2+R['meningioma']['Anaplastic (malignant) meningioma'][0],R['total_tumors']),
   "result_case_minus_unique_people":R['total_tumors']-R['results_unique_people'],
   "introduction_people_minus_results_people":R['introduction_people_mention']-R['results_unique_people'],
   "table1_status_totals":sum(R['table1_status']),
   "Fig1A_malignant_percent_among_the_two_classified_behaviors":pc(R['table1_status'][0],sum(R['table1_status'][:2]))
 },
 "eortc1320": {
   "registered_80pct_wald_se_reconstructed":se,
   "wald_p_at_registry_precision":2*sf(abs(math.log(E['pfs_hr']))/se),
   "wald_95pct_with_same_logscale_se":wald95,
   "smallest_model_based_wald_se_with_71_events":min_se,
   "largest_wald_se_from_95_label_with_endpoints_rounded_to_2dp":max_se_if_95,
   "PR_percentage_per_protocol":reg_pr_pp, "PR_percentage_randomized":reg_pr_itt,
   "other_ORR_control":0.0, "one_over_denominator_rounding_to_1_6_between_51_and_90":[n for n in range(51,91) if display(pc(1,n),1)==Decimal('1.6')],
   "china_matches_per_protocol_pfs6":E['china_p465_pfs6']==E['pfs6_pp'] and E['pfs6_pp']!=E['pfs6_itt']
 },
 "swog_ffs_point_and_p_reused_with_os_ci":W['china_p465']['HR']==W['ffs']['HR'] and W['china_p465']['p']==W['ffs']['p'] and W['china_p465']['CI']==W['os']['CI'],
 "rtog_roam_controls": {
   "intermediate_complete_3yr_survivors":pc(rt['endpoint_n']-rt['events_by_yr3'],rt['endpoint_n']),
   "intermediate_one_tail_score_with_continuity":sf((rt['endpoint_n']-rt['events_by_yr3']-.5-.7*rt['endpoint_n'])/math.sqrt(rt['endpoint_n']*.7*.3)),
   "intermediate_exact_one_tail_sensitivity":binom(rt['endpoint_n'],rt['endpoint_n']-rt['events_by_yr3'],.7),
   "high_complete_3yr_survivors":pc(hiR['endpoint_n']-hiR['events_by_yr3'],hiR['endpoint_n']),
   "high_exact_one_tail":binom(hiR['endpoint_n'],hiR['endpoint_n']-hiR['events_by_yr3'],.5),
   "roam_crude_observed_recurrence_percent":[pc(k,n) for k,n in zip(x['recurrences'],x['randomized'])],
   "roam_5yr_KM_abs_difference_pp":round(x['dfs5'][0]-x['dfs5'][1],2),
   "roam_randomized_total":sum(x['randomized'])
 }
}
assert out['bev']['china_four_values_equal_primary_results_and_trial_registration']
assert out['bev']['printed_registry_value_below_standard_km_lower_after_whole_pc_rounding']==[False,True,True,True]
assert out['bev']['original_table2_value_below_same_lower_bound_after_whole_pc_rounding']==[False,True,True,True]
assert display(pc(g3,R['total_tumors']),2)==Decimal('0.41')
assert display(pc(g2+g3,R['total_tumors']),2)==Decimal('2.29')
assert out['swog_ffs_point_and_p_reused_with_os_ci']

if args.raw_dir:
    root=args.raw_dir
    if args.fetch:
        from urllib.request import Request,urlopen
        from concurrent.futures import ThreadPoolExecutor
        root.mkdir(parents=True,exist_ok=True)
        def fetch(j):
            if (root/j['file']).exists() and sha256((root/j['file']).read_bytes()).hexdigest()==j['sha256']:
                return
            with urlopen(Request(j['raw_url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=26) as stream:
                b=stream.read()
            if sha256(b).hexdigest()!=j['sha256'] and not j.get('html_may_change'):
                raise ValueError('source snapshot hash changed: '+j['file'])
            (root/j['file']).write_bytes(b)
        with ThreadPoolExecutor(max_workers=8) as pool:
            list(pool.map(fetch,S['frozen']))
    for j in S['frozen']:
        b=(root/j['file']).read_bytes()
        if not j.get('html_may_change'): assert sha256(b).hexdigest()==j['sha256'],j['file']
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    file1=(root/'registry-s1.docx')
    assert file1.read_bytes()==(root/'registry-else.docx').read_bytes()
    with ZipFile(file1) as zipf:
        z=ET.fromstring(zipf.read('word/document.xml'))
    def drows(tbl):
        return [[' '.join(''.join(i.itertext()) for i in c.findall('.//'+w+'t')).strip() for c in r.findall(w+'tc')]
            for r in tbl.findall(w+'tr')]
    tables=z.findall('.//'+w+'tbl')
    s1={r[0]:r[1] for r in drows(tables[0]) if len(r)>1}
    s5={r[0]:r[1] for r in drows(tables[4]) if len(r)>1}
    assert {k:[int(s5[k]),s1[k]] for k in R['meningioma']}==R['meningioma']
    nb=ET.parse(root/'registry.xml')
    a=' '.join(flatten(i) for i in nb.findall('.//sec/p'))
    for word in ('25,537 brain tumour cases from 25,223 individuals','25,239 brain tumour patients'):
        assert word in a
    J=ET.parse(root/'bevacizumab.xml')
    T1,T2=J.findall('.//table-wrap')[:2]
    lines=[[flatten(c) for c in q] for q in T1.findall('.//tbody/tr')]
    assert len(lines)==50
    schemes=('1','2','3','23')
    for drug,code in [('Men','table1_meningioma'),(None,'table1_all_same_grade_labels')]:
        parts=[[r for r in lines if r[3] in g and (drug is None or r[4]==drug)] for g in schemes]
        assert [len(p) for p in parts]==B[code+'_n']
        assert [sum(float(r[11])<=6 for r in p) for p in parts]==B[code+'_end_at_or_before_6']
        if drug: assert [sum(r[10]=='PR' for r in p) for p in parts]==B[code+'_pr']
    assert dict(Counter(r[4] for r in lines))==B['table1_all_diagnoses_n']
    assert sum(r[10]=='PR' for r in lines)==B['table1_all_diagnoses_pr']
    vals2=[int(q[1]) for q in [[flatten(c) for c in r] for r in T2.findall('.//tbody/tr')] if len(q)>1 and q[1].isdigit()]
    assert [vals2[i] for i in (0,2,3,1)]==B['article_table2_pfs6']
    body=' '.join(flatten(p) for p in J.findall('.//sec/p'))
    for k in ('93% (61%, 99%)','85% (61%, 95%)','51% (22%, 75%)','73% (54%, 85%)'):
        assert k in body
    def outcomes(r):
        return json.loads((root/r).read_text())['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
    reg=outcomes('bev-register.json')
    def regval(i): return int(i['categories'][0]['measurements'][0]['value'])
    def regden(i): return int(i['denoms'][0]['counts'][0]['value'])
    assert [regval(o) for o in reg[0]['classes']]==B['trial_registration_pfs6']
    assert [regden(o) for o in reg[0]['classes']]==B['trial_registration_grade_n']
    assert next(int(z['measurements'][0]['value']) for z in reg[1]['classes'][0]['categories'] if z['title']=='Partial Response')==B['trial_registration_total_pr']
    from PIL import Image
    im=Image.open(root/'bev-figure2.jpg').convert('RGB')
    fg=B['figure2B_author_JPG_px']
    for col in range(fg['read_columns_inclusive'][0],fg['read_columns_inclusive'][1]+1):
        yset=[]
        for y in range(fg['y_100_pc'],fg['y_0_pc']+1):
            rr,gg,bb=im.getpixel((col,y))
            if gg-rr>16 and gg-bb>12 and min(rr,bb)<160: yset.append(y)
        assert [min(yset),max(yset)]==fg['green_stroke_y_extent_at_each_column']
    pre=outcomes('paper-preusser-ct.json')
    r=pre[0]['analyses'][0]
    assert [float(r[k]) for k in ('ciLowerLimit','ciUpperLimit')]==E['pfs_ci_unrounded_registry']
    assert int(r['ciPctValue'])==E['pfs_ci_level_registry_and_paper'] and float(r['pValue'])==E['pfs_p_primary_registry']
    raw=(root/'eortc-1320.html').read_text()
    txt=re.sub(r'<[^>]+>',' ',raw)
    if '0 (0.0)' not in txt: raise ValueError('unexpected Oxford article')
    for k in ('80% CI, 1.00-2.03','1 (1.8)','PFS at 6 months'):
        assert k in txt
    consensus=subprocess.check_output(['pdftotext','-layout',str(root/'consensus-2025.pdf'),'-'],text=True)
    for k in ('0.41%', '21.1%', '29.1%', '1.00 ~ 2.03', '0.69 ~ 1.59', '2~3 级：73%', 'SWOG'):
        assert k in consensus,k
    nx=ET.parse(root/'rtog-long.xml')
    t=' '.join(flatten(p) for p in nx.findall('.//abstract')+nx.findall('.//sec/p'))
    for k in ('85.2% and 94.1%', '72.2% and 84.7%', '42.5% and 51.1%', 'grade 4 toxicity'):
        assert k in t,k
    m=ET.parse(root/'rtog-mid.xml')
    rttext=' '.join(flatten(p) for p in m.findall('.//abstract')+m.findall('.//sec/p'))
    assert all(v in rttext for v in ('irrespective of the resection extent','48 were evaluable','93.8%'))
    xml=ET.parse(root/'roam-and-error.xml')
    text=' '.join(flatten(p) for p in xml.findall('.//AbstractText'))
    for k in ('5-year disease-free survival','0·0396','78 participants','79 in the observation group'):
        assert k in text,k

print(json.dumps(out,indent=2,ensure_ascii=False))
