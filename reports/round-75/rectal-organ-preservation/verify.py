#!/usr/bin/env python3
"""Check source anchors and independently recompute published aggregate quantities."""
from pathlib import Path
from xml.etree import ElementTree as ET
import argparse
import json
import re
import subprocess
import unicodedata
from html import unescape

p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
a=p.parse_args()
base=Path(__file__).resolve().parent
s=json.loads((base/'source-values.json').read_text())
def pct(x,y): return round(100*x/y,9)
def pcts(nums,dens): return [pct(x,y) for x,y in zip(nums,dens)]
o=s['opra']; i=s['iwwd']; h=s['haak']; z=s['smith']; c=s['cn2021']; w=s['cn2024registry']; d=s['dattani']; k=s['pkuch']
assert sum(o['randomized'])==324
assert sum(o['clinical_restaging'])==sum(o['assessment_grade_n'])==o['assessment_n']
assert [sum(z0) for z0 in o['wait_grade_by_arm']]==o['entered_wait']
assert sum(o['late_report_regrowth'])==81 and sum(o['early_report_regrowth'])==75
assert sum(i['distant_by_regrowth_status'])==i['distant_total']
assert i['recurrence_nodes_only']+i['recurrence_both']==i['recurrence_regional_nodes_including_both']
assert sum(z['distant_by_status_n'])==z['observed_ccr_wait']
assert sum(h['detection'])==sum(h['localization_only_wall_node_both'])==h['regrowths']
assert sum(w['grade_n'])==w['case_n']
orig = pcts(o['early_report_regrowth'],o['entered_wait'])
later = pcts(o['late_report_regrowth'],o['entered_wait'])
diff=lambda v:round(v[0]-v[1],9)
dom=o['consensus_ordered_regrowth_pct']
fishes=lambda printed,n:[x for x in range(n+1) if round(pct(x,n),1)==printed]
# 36% to nearest whole percent, conditional on it being interpreted as a crude
# rate within the actual IWWD regrowth group. Use exact integer arithmetic.
mindm=min(x for x in range(i['recurrence_total']+1) if 200*x>=71*i['recurrence_total'])
out={
 'opra':{'early_WW_regrowth_pct':orig,'late_WW_regrowth_pct':later,
  'risk_difference_pp_induction_minus_consolidation':{'early_crude':diff(orig),'late_crude':diff(later),'chinese_printed':diff(dom)},
  'first_assessment_ccr_pct':pct(o['assessment_grade_n'][0],o['assessment_n']),
  'wait_cCR_pct_induction_and_consolidation':[pct(v[0],n) for v,n in zip(o['wait_grade_by_arm'],o['entered_wait'])],
  'all_wait_ccr_pct':pct(sum(v[0] for v in o['wait_grade_by_arm']),sum(o['entered_wait'])),
  'both_arms_ct1_2':sum(o['baseline_ct1_2']),
  'q3_distance_by_arm':o['distance_anal_verge_q3_cm'],
  'crude_percentage_of_late_regrowth_detected_by_2y_3y':[pct(x,81) for x in o['regrowth_at_2y_3y']],
  'registration_enrolled_minus_randomized':o['registry_enrolled']-sum(o['randomized'])},
 'iwwd_and_smith':{'registry_distant_pct':pcts(i['distant_by_regrowth_status'],i['distant_by_regrowth_status_n']),
  'smith_distant_pct':pcts(z['distant_by_status'],z['distant_by_status_n']),
  'smith_subgroup_comparison_rounded':list(map(round,pcts(z['distant_by_status'],z['distant_by_status_n']))),
  'hypothesized_minimum_IWWD_regrowth_cases_if_crude_risk_36pct':mindm,
  'total_IWWD_distant_cases':i['distant_total'],
  'crude_regrowth_pct':pct(i['recurrence_total'],i['ccr']),
  'two_year_cumulative_regrowth_pct':i['published_2y_cumulative_regrowth_pct'],
  'nodes_only_pct':pct(i['recurrence_nodes_only'],i['recurrence_total']),
  'both_pct':pct(i['recurrence_both'],i['recurrence_total']),
  'bowel_wall_with_both_pct':pct(i['recurrence_bowel_wall_including_both'],i['recurrence_total']),
  'bowel_wall_only_pct':pct(i['recurrence_bowel_wall_including_both']-i['recurrence_both'],i['recurrence_total']),
  'fraction_of_regrowths_detected_by_two_years_pct':pct(i['recurrence_2y_n'],i['recurrence_total']),
  'conditional_remaining_two_year_regrowth_risk_after_three_year_sustained_cCR_pct':round(100-i['continuation']['2_more_years_regrowth_free_after_sustained_3y_pct'],9)},
 'cn2021':{'review_report_pct':c['cn2024_listed_pct'],
  'matched_pct':[pct(c['local_regrowth'],c['matched_wait_n']),pct(c['within_bowel_wall'],c['local_regrowth']),pct(c['salvaged_R0'],c['local_regrowth']),pct(sum(c['distant_with_without_regrowth']),c['matched_wait_n'])],
  'hypothetical_if_all117_same_event_count_pct':[pct(c['local_regrowth'],c['initial_wait']),pct(sum(c['distant_with_without_regrowth']),c['initial_wait'])]},
 'haak':{'detection_pcts':[pct(n,h['regrowths']) for n in h['detection']], 'two_year_detection_pct':pct(h['regrowth_2y'],h['regrowths'])},
 'cn2024registry':{'sex_count_sum':sum(w['sex_counts']),'sex_excess':sum(w['sex_counts'])-w['case_n'],
  'sex_pct_by_published_total':[pct(n,w['case_n']) for n in w['sex_counts']],
  'feasible_category_n_if_published_total_and_printed_rounding':[fishes(x,w['case_n']) for x in w['printed_sex_pct']],
  'salvage_success_pct':pct(w['salvage_ned'],w['local_regrowth_total'])},
 'dattani':{'total_reported_regrowth_pct':pct(d['regrowth_total'],d['n']),
  'share_regrowth_in_first_3y_pct':pct(d['regrowth_by_3y'],d['regrowth_total']),
  'salvage_121_147_pct':pct(d['R0_quoted_count'],d['quoted_R0_denominator']),
  'denominators_compatible_with_rounding_121_to_93pct':[m for m in range(d['R0_quoted_count'],d['regrowth_total']+1) if round(pct(d['R0_quoted_count'],m))==d['R0_printed_pct']]},
 'pkuch':{'initial_response_n':k['response_counts'],'initial_response_pct':pcts(k['response_counts'],[k['cohort_n']]*3)}
}
assert [round(v,1) for v in out['cn2021']['matched_pct']]==c['cn2024_listed_pct']
assert out['iwwd_and_smith']['smith_subgroup_comparison_rounded']==z['quoted_in_consensus_as_iwwd_pct']
assert mindm>i['distant_total']
def normalize(x):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC', x).casefold().translate(str.maketrans({'–':'-','−':'-','—':'-','‑':'-','·':'.','‐':'-','\u00ad':'','⁃':'-'})))
def load(f):
 y=a.raw_dir/f
 if f.endswith('.pdf'):
  range_args=['-f','36','-l','36'] if f=='opra-fda.pdf' else []
  return subprocess.check_output(['pdftotext','-layout']+range_args+[str(y),'-'],text=True)
 if f.endswith('.html'): return unescape(re.sub(r'<[^>]+>',' ',y.read_text(encoding='utf8')))
 return ' '.join(ET.parse(y).getroot().itertext())
checks={
 'china-2024.pdf':['部再生率 28% 比','40%','初始 cCR 率为 51%','cT3~4N0~2，≤6 cm','36% 比 1%','5.5% 单纯出现在','64% 的局部再生','12% 仅通过 MRI','25.2% 的 患 者 出 现 了 局 部 再 生','92.9% 肠壁内','85.7%','2 年，4.4%','免疫治疗','Habr-Gama A, Lynn PB','Haak HE, Žmuc J','（166 例）','10.1200/JCO.23.01208'],
 'china-2020.html':['Dattani等','96%直肠系膜内','121/147（82%）'],
 'opra-fda.pdf':['Tumor Regrowth','Induction Consolidation','(n: 105) (n: 120)','40%','27%'],
 'opra-first.xml':['324 patients','secondary end point was TME-free survival','41%','53%'],
 'opra-long.xml':['11 (7)','21 (13)','4.3 (3.0–6.3)','4.5 (3.0–6.5)','54/105 [51%]','69/120 [58%]','46/105 (44%)','35/120 (29%)','76 (94%)','80 (99%)'],
 'opra-grade.xml':['125 patients with a CCR (41.1%','114 patients with an NCR (37.5%','65 patients with an ICR (21.4%','123 (98.4%) were offered WW'],
 'iwwd.pdf':['213 of 880','25·2%','188 (88%) of 213','97% (206 of 213)','Only seven (3%)','four of whom','18% (38 of 213)','5% (33 of 634)','71 (8%) of'],
 'iwwd-cond.xml':['793 patients','97·3%'],
 'smith.xml':['36% vs 1%','113 patients','90%'],
 'cn-117.xml':['117 patients','14 patients in the watch-and-wait group','13 (92.9%)','12 (85.7%)','four of the 80 patients','five developed distant metastases'],
 'cn-pd1.xml':['Nineteen patients','six institutions','no local or distant relapse'],
 'haak.pdf':['50/304 (16%)','32, 64%','(24%) only on endoscopy','six (12%)','n = 49, 98%','27 (54%)'],
 'dattani.xml':['692 patients','153 (22.1%)','147/153','first 3 years','121 (93%)'],
 'cn-318.xml':['221 men (69.4%) and 107 women (30.6%)','男性221例（69.4%），女性107例（30.6%）','318','291例','27例','46/56','18.5%','8.2%'],
 'pkuch.xml':['33,13,and 18 patients','64 participants','67.2%','92.2%','96.6%','82.7%']
}
if a.raw_dir:
 for f,xs in checks.items():
  t=normalize(load(f))
  missing=[x for x in xs if normalize(x) not in t]
  assert not missing,(f,missing)
 r=json.loads((a.raw_dir/'opra-reg.json').read_text())['protocolSection']
 assert r['designModule']['enrollmentInfo']=={'count':358,'type':'ACTUAL'}
 assert 'Stage III (any T, N+)' in r['eligibilityModule']['eligibilityCriteria']
 assert r['outcomesModule']['primaryOutcomes'][0]['timeFrame']=='3 years'
 o1=r['identificationModule']['nctId']
 assert o1=='NCT02008656'
 out['raw_checks']={f:len(x) for f,x in checks.items()}|{'opra-reg.json':4}
print(json.dumps(out,ensure_ascii=False,indent=2))
