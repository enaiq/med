#!/usr/bin/env python3
"""Reproduce aggregate clinical and publishing checks. No subject identifiers or sequences emitted."""
import argparse, collections, html, hashlib, json, math, re, statistics, subprocess, time, unicodedata
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

P=Path(__file__).resolve().parent
v=json.loads((P/'source-values.json').read_text())
sources=json.loads((P/'sources.json').read_text())['machine_inputs']
a=argparse.ArgumentParser();g=a.add_mutually_exclusive_group()
g.add_argument('--raw-dir',type=Path);g.add_argument('--download-dir',type=Path)
a=a.parse_args()
dx=v['DYNAMIC'];f=v['figure_3'];eo=v['EOT'];g23=v['GALAXY_2023'];g24=v['GALAXY_2024']
ratio=lambda a,b:round(a/b,9)
pp=lambda a,b:round(100*a/b,6)
roundlist=lambda d:[round(j,1) for j in d]
def ci_cent(lo,hi,step=.005):
 return [round(math.sqrt((lo-step)*(hi-step)),6),round(math.sqrt((lo+step)*(hi+step)),6)]
def interval_delta(z):
 point,lo,hi=z; lower,upper=ci_cent(lo,hi)
 return {'reported_hr_CI':z,'wald_center_bounds':(lower,upper),'point_rounding_intersects':point+.005>=lower and point-.005<=upper}
def studies(Z):
 return {'relative_risk':ratio(Z[0]/dx['analyzed'][0],Z[1]/dx['analyzed'][1]),'pct':list(map(pp,Z,dx['analyzed'])),'difference_pp':round(100*(Z[0]/dx['analyzed'][0]-Z[1]/dx['analyzed'][1]),6)}
A=studies(dx['overall_ACT']); O=studies(dx['oxaliplatin_ACT'])
assert sum(dx['randomized'])==455 and sum(dx['analyzed'])==441
assert sum(dx['recurrence_at_data_lock'])+sum(dx['death_without_prior_recurrence'])==50
for a1,a2,h in [('T3_under_fig3d','T4_under_fig3d','negative_under_fig3a'),('T3_under_fig3e','T4_under_fig3e','negative_under_fig3c')]:
 assert [x+y for x,y in zip(f[a1],f[a2])]==f[h]
D=interval_delta(f['negative_T4_vs_T3_OS_fig3d']['HR'])
E=interval_delta(f['negative_T4_vs_T3_RFS_fig3e']['HR'])
assert D['point_rounding_intersects'] is False and E['point_rounding_intersects'] is True
assert f['fig3c']['HR']!=f['ext_data_table1_RFS_same_rates']['HR']
assert f['positive_vs_negative_OS']['HR'][1]!=f['positive_vs_negative_OS']['ASCO2024_HR'][1]
def m4(z):
 t,f,n,j=z; return dict(zip(('sensitivity','specificity','PPV','NPV'),[pp(t,t+n),pp(j,j+f),pp(t,t+f),pp(j,j+n)]))
def events(r):
 o=e=var=0.; vals=[1.,1.]
 for n0,n1,who in r:
  n=n0+n1; o+=who;e+=n1/n
  if n>1:var+=n1*n0/(n*n)
  at=(n0,n1)[who]; vals[who]*=(at-1)/at
 z=(o-e)/math.sqrt(var)
 return {'KM_5y': [round(t,10) for t in vals], 'logrank_chi2':round(z*z,9),'two_sided_p':math.erfc(abs(z)/math.sqrt(2))}
eot={'evaluable_main':eo['first_prespecified_evaluable'],'primary_clearance_pct':pp(eo['first_prespecified_clearance'],eo['first_prespecified_evaluable']),'paired_complete':eo['paired_complete'],'paired_metrics':{k:m4(z) for k,z in eo['cf_sample_outcomes'].items()},'WES_targets_mean':ratio(eo['WES_target_count_sum'],eo['paired_complete']),'WES_targets_median':eo['WES_median'],'exact_mcnemar_accuracy_p':2/(2**eo['three_paired_discordances_all_favor_WES']),'WES_KM_and_logrank':events(eo['WES_event_risks']),'panel_KM_and_logrank':events(eo['panel_event_risks']),'yearly_risk_WES':eo['WES_at_risk']}
assert eot['WES_KM_and_logrank']['KM_5y']==[0.9677419355,0.0]
assert eot['WES_KM_and_logrank']['two_sided_p']<.001
hr,lo,hi=g24['HR_ACT_over_obs']
out={'cohort':dx,'adjuvant_use':A,'adjuvant_use_relative_reduction_pct':round(100*(1-A['relative_risk']),6),'oxaliplatin_use':O,'DYNAMIC_figure_crosscheck':{'os_T4_T3':D,'rfs_T4_T3':E,'figure3c':f['fig3c'],'table1_rfs':f['ext_data_table1_RFS_same_rates'],'at_risk_matching_cells':12},'EOT':eot,'GALAXY_2023':{'fig3a_n':[g23['high_risk_II_or_III_pos_observed'],g23['high_risk_II_or_III_pos_ACT']],'fig3a_print_DFS_events':[g23['DFS_events_obs'],g23['DFS_events_ACT']],'reported_HR_direction_observed_over_ACT':g23['HR_obs_over_ACT'],'early_path_stage_I':sum(g23['path_stage_I_by_ctDNA']),'dyn_excluded_union':g23['total']-g23['dynamics_subset'],'implied_excluded_overlap_if_same_cohort':g23['text_early_recurrence_exclusion']+g23['text_unavailable_week12']-g23['dynamics_total_excluded_in_fig1B']},'GALAXY_2024':{'reported_HR_direction_ACT_over_observed':g24['HR_ACT_over_obs'],'reverse_HR_bounds':[round(1/x,8) for x in (hr,hi,lo)],'crude_rec_props_ratio_ACT_over_observed':ratio(g24['ACT'][0]/g24['ACT'][1],g24['obs'][0]/g24['obs'][1])},'CIRCULATE_AIO':v['CIRCULATE_AIO']}

c=v["CIRCULATE_AIO"]
for j in (0,1):
 assert c["figure3_treated_CHEMO_N_DFS_events"][j]+c["figure3_untreated_CHEMO_N_DFS_events"][j]==c["figure3_ITT_CHEMO_N_DFS_events"][j]
 assert c["figure3_ITT_CHEMO_N_DFS_events"][j]+c["figure3_ITT_OBS_N_DFS_events"][j]==[c["randomized_positive"],c["figure2_positive_total_DFS_events"]][j]
assert c["method_DFS_events"]*2==c["figure2_positive_total_DFS_events"]

def fetch(q):
 path=a.download_dir/q['file']
 if path.exists() and ('sha256' not in q or hashlib.sha256(path.read_bytes()).hexdigest()==q['sha256']): return
 for i in range(3):
  try:
   with urlopen(Request(q['url'],headers={'User-Agent':'Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 Chrome/130 Safari/537.36','Accept':'*/*'}),timeout=23) as r:b=r.read()
   path.write_bytes(b)
   return
  except Exception as e:
   if i==2: raise ValueError((q['file'],str(e))) from e
   time.sleep(2+i*2)
if a.download_dir:
 a.download_dir.mkdir(parents=True,exist_ok=True)
 with ThreadPoolExecutor(max_workers=5) as ex: list(ex.map(fetch,sources))
r=a.raw_dir or a.download_dir
def txt(e):return ' '.join(''.join(e.itertext()).split())
def normalized(s):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',s).replace('−','-').replace('‐','-').replace('–','-').replace('—','-').replace('\u00ad','')).lower()
def anchor(text,terms,key):
 t=normalized(text)
 for w in terms:assert normalized(w) in t,(key,w)
 return len(terms)
def htext(f):return html.unescape(re.sub(r'<[^>]+>', ' ', (r/f).read_text()))
if r:
 chk={}
 for q in sources:
  b=(r/q['file']).read_bytes()
  if 'sha256' in q:assert hashlib.sha256(b).hexdigest()==q['sha256'],q['file']
 chk['locked original PDF/image bytes']=sum('sha256' in q for q in sources)
 px=lambda i:subprocess.check_output(['pdftotext','-raw','-f',str(i),'-l',str(i),str(r/'nmj-print.pdf'),'-'],text=True)
 chk['Chinese original p3025']=anchor(px(3),['6.59 倍','455 例','28%','15%','93.5%','92.4%'],'p3025')
 chk['Chinese references p3028']=anchor(px(6),['[47] Nakamura Y','s41591-024-03254-6','[48] Tie J','NEJMoa2200075'],'p3028')
 d5=ET.parse(r/'dynamic-5y.xml')
 sections={tbl.get('id'):tbl for tbl in d5.findall('.//table-wrap')}
 dd=[tbl for tbl in sections.values() if 'Recurrence-free interval (RFI)' in txt(tbl.find('caption'))][0]
 chk['DYNAMIC 2025 extended table 1']=anchor(txt(dd),['90.4%','76.7%','HR 2.31 (1.08, 4.96)','HR 2.45 (0.58, 9.25)','HR 2.45 (0.97, 6.22)','HR 3.30 (1.20, 9.05)'],'ET1')
 chk['DYNAMIC 2025 body and abstract']=anchor(txt(d5.getroot()),['average of 29','median of 29 variants','in the intention-to-treat population, 294','successful in 291','28 (9.5)','35 (87.5%)','96.8%','P = 0.171','RFS 91.7% versus 81.3%'],'dynamic full')
 dd=[tbl for tbl in sections.values() if 'assay results and recurrence outcome' in txt(tbl.find('caption'))][0]
 rows=[[txt(j) for j in tr] for tr in dd.findall('.//tr')][2:]
 data=[(float(q[11]),q[10]=='Yes',q[5]=='Positive',q[9]=='Positive',int(q[2])) for q in rows]
 assert len(data)==eo['paired_complete']
 assert sum(z[4] for z in data)==eo['WES_target_count_sum']
 assert statistics.median(z[4] for z in data)==eo['WES_median']
 for i,fn in [(2,'WES'),(3,'targeted_panel')]:
  c=collections.Counter((q[1],q[i]) for q in data)
  assert [c[j] for j in [(True,True),(False,True),(True,False),(False,False)]]==eo['cf_sample_outcomes'][fn]
  risk=[[sum(q[0]>=w[0] and not q[i] for q in data),sum(q[0]>=w[0] and q[i] for q in data),int(w[i])] for w in sorted(data) if w[1]]
  assert risk==eo[('WES' if i==2 else 'panel')+'_event_risks']
 for lab,flag in [('negative',False),('positive',True)]:
  assert [sum(q[0]>=t and q[2]==flag for q in data) for t in range(0,61,12)]==eo['WES_at_risk'][lab]
 assert sum(q[2]==q[1] and q[3]!=q[1] for q in data)==3
 assert sum(q[2]!=q[1] and q[3]==q[1] for q in data)==0
 chk['DYNAMIC 2025 extended table 2']=38
 d2=ET.parse(r/'dynamic-nejm.xml')
 chk['DYNAMIC 2022 treatment table']=anchor(txt(d2.getroot()),['Adjuvant chemotherapy received','41 (28)','45 (15)','4/41 (10)','28/45 (62)','455 patients'],'NEJM')
 e23=ET.parse(r/'galaxy-2023.xml');e24=ET.parse(r/'galaxy-2024.xml')
 chk['initial GALAXY']=anchor(txt(e23.getroot()),['adjusted HR 6.59','95% CI 3.53-12.3','adjusted HR 5.19','remaining 838','n = 45','n = 157','Stage I 95 (11.1) 2 (1.1)'],'GALAXY23')
 chk['expanded cited GALAXY']=anchor(txt(e24.getroot()),['0.23, 95% CI: 0.15-0.35','88/145','45/47','1,349 patients with high-risk pathological stage II or stage III colon cancer','2 months after surgery','0.70, 95% CI: 0.46-1.06'],'GALAXY24')
 assert '6.59' not in txt(e24.getroot().find('.//body'))
 chk['Chinese clinical periodical review and downstream publication']=anchor(htext('china-jebm.html'),['约一半的患者','302例','153例','62%与10%'],'JEBM')+anchor(htext('medsci-dynamic-retell.html'),['平均检测29个','97%','0%'],'MedSci')
 chk['German randomized control']=anchor(txt(ET.parse(r/'circulate-pubmed.xml').getroot()),['one-sided log-rank tests','3-year DFS 61% versus 38%','HR 0.55','P = 0.12','HR 0.31','P = 0.021'],'AIO')+anchor(htext('china-bjcancer-2026.html'),['61%和38%','77%和38%','ITT未达终点'],'BJC')
 out['raw_checks']=chk
print(json.dumps(out,ensure_ascii=False,indent=2))
