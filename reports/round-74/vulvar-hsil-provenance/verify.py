#!/usr/bin/env python3
"""Recompute frozen published quantities; optionally check public originals with pdftotext."""
from pathlib import Path
from xml.etree import ElementTree as ET
import argparse
import json
import re
import subprocess
import unicodedata

here = Path(__file__).resolve().parent
arg = argparse.ArgumentParser()
arg.add_argument('--raw-dir', type=Path)
a = arg.parse_args()
s = json.loads((here/'source-values.json').read_text())
def pct(x,y): return round(100*x/y,9)
def pairs(x,y): return [pct(a,b) for a,b in zip(x,y)]
r=s['rt3']; u=s['review']; v=s['genotype']; d=s['dvin']; p=s['pit']; e=s['incidence']; g=s['ablation']
miss=[i-j for i,j in zip(r['initial_complete'],r['early_12_month_observed_initial_complete'])]
assert sum(r['random'])==180 and sum(r['initial_complete'])==83
persist=pairs(r['early_12_month_persistent'],r['early_12_month_observed_initial_complete'])
assert list(map(round,persist))==r['published_pct']
assert sum(r['initial_complete'])==sum(r['early_12_month_observed_initial_complete'])+sum(miss)
assert sum(v['pathology'])==v['all_vin']
assert u['occult_cancer']+u['during_follow_up_after_treatment']==u['invasive_total']
assert u['never_treated']+u['visible_residual']==u['untreated_cases']
assert d['all']-d['synchronous_cancers']==d['dvin']+d['hsil']
assert sum(e['monsonego_category_n'])==e['monsonego_questionnaires']
assert sum(p['evaluable'])==107 and sum(p['per_protocol'])==98 and sum(p['long_per_protocol'])==80
o={
 'rt3':{
  'initial_complete_pct':pairs(r['initial_complete'],r['random']),
  '12month_observed_initial_complete_only_pct':persist,
  'unknown_12month_in_initial_complete':miss,
  'documented_12month_persisters_over_random_numbers_pct':pairs(r['early_12_month_persistent'],r['random']),
  'conditional_possible_persister_n':[[x,x+y] for x,y in zip(r['early_12_month_persistent'],miss)],
  '18month_recurrence_pct':[round(100-z,8) for z in r['late_18_month_vin_free_pct']]
 },
 'ablation':{'argon_recurrence_pct':pct(g['argon_recurring'],g['argon_total']),'cusa_completed_year_pct':pct(g['cusa_1y'],g['cusa_total']),'van_esch_separate_pct':g['van_esch_separate_recurrence_pct']},
 'genotype':{'assay_positive_all_pct':pct(v['assay_positive'],v['all_vin']),'type16_attributed_divided_by_positive_pct':pct(v['table_4_attributed_counts'][0],v['assay_positive']),'type16_attributed_divided_by_all_sensitivity_only_pct':pct(v['table_4_attributed_counts'][0],v['all_vin'])},
 'review':{'occult_invasive_all_pct':pct(u['occult_cancer'],u['cohort']),'follow_up_invasive_all_pct':pct(u['during_follow_up_after_treatment'],u['cohort']),'all_invasive_pct':pct(u['invasive_total'],u['cohort']),'untreated_category_events_pct':pct(u['untreated_events'],u['untreated_cases']),'surgical_figure_pct':u['surgical_recurrence_pct']},
 'natural_history':{'jones_event_mean_years':s['jones']['mean_years'],'dvin_long_followup_counts_pct':pairs(d['long_follow_up_events'],[d['hsil'],d['dvin']]),'thuijs_medians_years_labelled_mean_in_consensus':d['printed_consensus_average_vs_origin_median'],'dvin_ten_year_km_pct':d['ten_year_KM_pct'],'voss_observed_event_max_months':[q[1] for q in d['voss_observed_ranges_months']]},
 'pit':{'enrolled':p['randomized'],'initial_pp':sum(p['per_protocol']),'six_month_pp_complete_pct':pairs(p['complete_6month'],p['per_protocol']),'long_follow_up_pp_recurrence_pct':pairs(p['long_recurrence'],p['long_per_protocol'])}
}
def normalize(x):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC', x).casefold().translate(str.maketrans({'–':'-','−':'-','‑':'-','·':'.','‐':'-','\u00ad':'','\xad':''})))
def load(f):
 x=a.raw_dir/f
 if f.endswith('.pdf'):
  return subprocess.check_output(['pdftotext','-layout',str(x),'-'],text=True)
 return ' '.join(ET.parse(x).getroot().itertext())
anchors={
 'consensus-22.pdf':['8.8）/10 万人［6］','患者的随机对照试验比较','西多福韦组完全缓解率为 87%','78%；经过 18 个月','咪喹莫特组复发率为 28.4%','复发率为 48.3%','平均复发时间为 23.2 个月','低于激光消融术','或激光联合切除术者（56.0%）','出现疾病进展及复发','几乎都发生在 dVIN 诊断后 2 年内','von Gruenigen VE','Monsonégo J','4.1 年','dVIN 平均为 1.4'],
 'consensus-20.pdf':['39 个国家 509 例','77.2%','3.9 年','12~96 个月','在 3322','108 例'],
 'rt3.xml':['89 patients were randomly allocated cidofovir','91 were assigned imiquimod','41 (46%','42 (46%'],
 'rt3-long.xml':['94.0%','71.6%','3.46','12.60'],
 'esgo.xml':['2.5 to 8.8','48.8%','66.7%','87%','78%','48.3%'],
 'argon.xml':['14 of 29 (48.3%)','23.2 months'],
 'cusa.xml':['One hundred ten patients','Ninety-six (87.3%)','Recurrence overall was 25%'],
 'monsonego.xml':['212 gynaecologists','263 patients','228.9/100,000','198 (75.3%)','53 (20.2%)','12 (4.5%)'],
 'desanjose.pdf':['535 (91.1)','Total VIN 587','VIN N = 509 HPV','393 (77.3)','91.6%'],
 'seters-original.pdf':['97 articles','effect of 1921 surgically treated','107 occult carcinomas (3.2%) and 108','88 untreated patients','(n=27)','in 56%'],
 'seters-abs.xml':['Ninety-seven articles','3322 patients','88 untreated patients'],
 'jones-correct.xml':['Four hundred five cases','Ten untreated cases','mean 3.9 years'],
 'hoang.xml':['587 VIN from 39 countries','HPV was identified in 509 (86.7%) cases','HPV16 was the most common type (77.2%)'],
 'thuijs.xml':['10-year cumulative VSCC risk','9.7% for HSIL','50.0% for dVIN'],
 'voss.xml':['9–23 months','9 (6–55)','22.8 (3–84)'],
 'pit.xml':['110 patients','107 patients','98 patients','37 (80%) of 46','41 (79%) of 52'],
 'pit-long.xml':['87 patients','(12/36)','(9/44)']
}
if a.raw_dir:
 for name, checks in anchors.items():
  x=normalize(load(name))
  missing=[q for q in checks if normalize(q) not in x]
  assert not missing, (name,missing)
 reg=json.loads((a.raw_dir/'pit-reg.json').read_bytes())['protocolSection']
 assert reg['designModule']['enrollmentInfo']=={'count':110,'type':'ACTUAL'}
 assert reg['outcomesModule']['primaryOutcomes'][0]['measure']=='Complete clinical response'
 assert reg['outcomesModule']['primaryOutcomes'][0]['timeFrame']=='6 months'
 o['raw_checks']={n:len(k) for n,k in anchors.items()}|{'pit-reg.json':3}
print(json.dumps(o,ensure_ascii=False,indent=2))
