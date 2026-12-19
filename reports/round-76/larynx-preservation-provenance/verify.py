#!/usr/bin/env python3
"""Audit fixed, published aggregate tables with optional original-source checks."""
import argparse
import json
import re
import unicodedata
from html import unescape
from pathlib import Path
from xml.etree import ElementTree as ET

p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
a=p.parse_args()
here=Path(__file__).resolve().parent
s=json.loads((here/'source-values.json').read_text())
r=s['rtog'];g=s['gortec'];t=s['tax324'];c=s['cn_cohort_464'];y=s['cn_trial_2017']
def rd(h,j):return round(h-j,9)
def pct(k,n):return round(100*k/n,9)
def diffs(matrix):return [rd(*row) for row in matrix]
def transpose(m):return [list(c) for c in zip(*m)]
assert r['zh_5y_labelled_OS_pct']==r['first_5y_LFS_pct']==r['caca_5y_labelled_OS_pct']
assert all(g[f'{ep}_zh']==transpose(g[f'{ep}_orig']) for ep in ['lp','ldffs'])
assert t['larynx']+t['hypopharynx']==sum(t['lh_arm_n'])==166
assert sum(c['arms_n'])==c['n']==464
assert [a0-b0 for a0,b0 in zip(y['body_allocation_n'],y['body_evaluable_n'])]==list(map(sum,y['body_excluded_counts']))
assert sum(y['body_evaluable_n'])==y['abstract_randomized_n']
def ordzh(x):return [x[r['arm_order'].index(z)] for z in r['zh_arm_order']]
quoted = r['zh_5y_labelled_OS_pct']
os5zh=ordzh(r['first_5y_OS_pct'])
lfs5zh=ordzh(r['first_5y_LFS_pct'])
out={
 'rtog':{
  'first_5y_OS_pct_in_zh_arm_order':os5zh,
  'first_5y_LFS_pct_in_zh_arm_order':lfs5zh,
  'zh_5y_OS_as_printed':quoted,
  'as_printed_minus_original_os_pp':[rd(x,y0) for x,y0 in zip(quoted,os5zh)],
  'as_printed_minus_original_lfs_pp_if_relabelled':[rd(x,y0) for x,y0 in zip(quoted,lfs5zh)],
  'long_10y_OS_pct_zh_order':ordzh(r['long_10y_OS_pct']),
  'long_10y_anatomic_preservation_pct_zh_order':ordzh(r['long_10y_anatomical_preservation_pct']),
  'long_10y_LFS_pct_zh_order':ordzh(r['long_10y_LFS_pct']),
  'concurrent_minus_induction_10y_pp':{
   'OS':rd(r['long_10y_OS_pct'][1],r['long_10y_OS_pct'][0]),
   'preserved_larynx':rd(r['long_10y_anatomical_preservation_pct'][1],r['long_10y_anatomical_preservation_pct'][0]),
   'LFS':rd(r['long_10y_LFS_pct'][1],r['long_10y_LFS_pct'][0])},
  'LFS_CRT_vs_RT_lower_limit_abstract_minus_table2':rd(r['lfs_conc_over_rt_abstract'][1],r['lfs_conc_over_rt_table2'][1]),
  'long_version_analyzed_minus_first_randomized':r['long_analyzed']-r['first_enrolled']},
 'GORTEC':{ep:{'original_TPF_minus_PF_pp':diffs(g[f'{ep}_orig']),'zh_TPF_minus_PF_pp':diffs(g[f'{ep}_zh']),
                'matches_matrix_transpose':g[f'{ep}_zh']==transpose(g[f'{ep}_orig']),
                'changed_cells':sum(v!=w for row1,row2 in zip(g[f'{ep}_orig'],g[f'{ep}_zh']) for v,w in zip(row1,row2))}
           for ep in ['lp','ldffs']},
 'TAX':{'larynx_of_501_pct':pct(t['larynx'],t['all_HNSCC']),'larynx_hypopharynx_of_501_pct':pct(sum(t['lh_arm_n']),t['all_HNSCC']),'subgroup_operable_n':sum(t['operable_lh_arm_n']),'all_distant_p':t['all_distant_p']},
 'china_reference':{'cited_arms_subtotal':sum(c['quoted_arms_n']),'same_cohort_additional_arm':c['n']-sum(c['quoted_arms_n']),
                    'reference_roles':{'in_text':c['labels_body'],'bibliography':c['list']}},
 'china_rct':{'randomized_n':sum(y['body_allocation_n']),'evaluable_n':sum(y['body_evaluable_n']),
              'exclusions':[sum(z) for z in y['body_excluded_counts']],
              'excluded_over_allocated_pct':[pct(sum(z),n) for z,n in zip(y['body_excluded_counts'],y['body_allocation_n'])]}
}
def utf(s0):return unicodedata.normalize('NFKC',s0).casefold().translate(str.maketrans({'–':'-','−':'-','—':'-','‑':'-','‐':'-','·':'.','\u00ad':''}))
def norm(s0): return re.sub(r'\s+','',utf(s0))
def visible(f):
 p0=a.raw_dir/f
 if f.endswith('.xml'):return ' '.join(ET.parse(p0).getroot().itertext())
 x=p0.read_text(encoding='utf-8-sig',errors='replace')
 if f=='cn-2025.html':
  x=re.sub(r'\\u([0-9a-fA-F]{4})',lambda m:chr(int(m[1],16)),x).replace(r'\"','"').replace(r'\n',' ')
  x=re.sub(r'<ref id="R(\d+)">',r' STARTREF\1 ',x)
 return unescape(re.sub(r'(?s)<[^>]+>',' ',x))
checks={
 'cn-review.html':['10.13267/j.cnki.syzlzz.2020.05.008','43%、45%和38%','28%、39%及32%','同步放化疗组略显优势','喉功能保留率为82%','75%和71%','TAX324研究报道，在501例','74.0%和70.3%','58.1%和46.5%','67.2%和63.7%','46.5%和37.2%','EORTC 24971/TAX 323','NEJMoa071028','61%（中位随访时间43个月）'],
 'caca.html':['2021-03-01','43%、45%','和38%','28%、39%及32%','同步放化疗组略显优势','5 年喉功能保留率为84%'],
 'rtog-first.xml':['547 patients','intact larynx','88 percent','75 percent','70 percent'],
 'rtog-long-pm.xml':['Five hundred twenty patients','0.78 to 0.98','1.25','0.98 to 1.61','laryngectomy-free survival'],
 'rtog-long.xml':['Five hundred twenty patients','0.78 to 0.98'],
 'gortec.xml':['Two hundred thirteen patients','105 months','74.0%','58.1%','70.3%','46.5%','67.2%','63.7%','37.2%'],
 'tax324.xml':['501 patients','62%','48%','P=0.14','squamous-cell carcinoma of the head and neck'],
 'tax324-lh.xml':['501 patients','166 had LHC','TPF, n = 90','PF, n = 76','n = 67','n = 56','52% versus 32%'],
 'tax323.xml':['358 patients','177 assigned','181 to the PF','NEJMoa071028'],
 'va-1991.xml':['Three hundred thirty-two patients','33 months','68 percent','64 percent'],
 'cn-2025.html':['STARTREF119 [119]','STARTREF120 [120]','STARTREF121 [121]','STARTREF122 [122]','464例局部晚期下咽癌患者资料 ［121］','保喉率高达74.4% ［120］','增加喉功能的保全率 ［122］','术前放射治疗剂量在下咽鳞癌综合治疗中的意义','术前同期放化与单纯放疗','下咽鳞癌不同治疗方案的临床分析','STARTREF54 [54] Janoray','STARTREF55 [55] Pointreau','STARTREF58 [58] Forastiere'],
 'cn-464.xml':['464 patients','202 patients','22 with surgery','26 surgery alone','40 patients with salvage surgery','174 patients','RF group was 40.8%'],
 'cn-rct.xml':['A total of 222 patients','a total of 240 patients','116 patients assigned','124 patients','104 patients','118 patients','6 patients lost follow-up immediately after treatment']
}
if a.raw_dir:
 for f,anchors in checks.items():
  w=norm(visible(f))
  fail=[q for q in anchors if norm(q) not in w]
  assert not fail,(f,fail)
   # The DOI-level public full text for 2003/JCO tables is separately documented.
 out['raw_checks']={f:len(k) for f,k in checks.items()}
print(json.dumps(out,ensure_ascii=False,indent=2))
