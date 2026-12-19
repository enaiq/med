#!/usr/bin/env python3
"""Replay aggregate arithmetic; re-extract publication anchors and PDF vectors with --raw-dir.

Use --download-dir to populate an empty cache from named public originals.
Requirements for the original-source run: PyMuPDF and Poppler (pdftotext).
No participant data are read or emitted.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from html.parser import HTMLParser
import json, re, subprocess, unicodedata
from pathlib import Path
from urllib.request import Request,urlopen
import xml.etree.ElementTree as ET
base=Path(__file__).resolve().parent
v=json.loads((base/'source-values.json').read_text())
src=json.loads((base/'sources.json').read_text())
p=argparse.ArgumentParser()
g=p.add_mutually_exclusive_group()
g.add_argument('--raw-dir',type=Path);g.add_argument('--download-dir',type=Path)
args=p.parse_args()
pct=lambda n,d: round(n*100/d,6)
f=v['flow'];t=v['table3_24_months'];k=v['km_text'];gp=v['plot'];lord=v['lord_2023'];lo=v['loretta']
R,X,A,PP=map(f.get,['randomized','did_not_start','analysis','per_protocol'])
assert [r-x for r,x in zip(R,X)]==A
assert f['main_text_called_randomized']==sum(A)
arm=lambda row,den:[pct(n,d) for n,d in zip(row,den)]
r_ad=arm(PP,R);a_ad=arm(PP,A)
assert [round(r_ad[0],1),round(a_ad[1],1)]==f['printed_adherence_pct']
e=t['endocrine']
assert round(pct(sum(e),sum(A)),1)==t['endocrine_reported_pct']
assert round(pct(t['endocrine_reported_total'],sum(A)),1)!=t['endocrine_reported_pct']
assert lord['answered']<lord['questionnaires']
assert lord['active']+lord['control']==lord['answered']
assert [round(pct(lord[a],lord['answered'])) for a in ('active','control')]==lord['printed_pct']
assert k['PP_active'][1:]==k['ITT_active'][1:]
assert lo['year_5'][1]<lo['upper_limit_threshold_pct']<lo['year_5'][2]
C=lambda y:round(20*(gp['y0']-y)/(gp['y0']-gp['y20']),3)
lens={n:C(o['rounded_y']) for n,o in gp['shapes'].items()}
assert [round(lens['A_active_'+z],2) for z in ('bottom','top')]==k['ITT_active'][1:]
assert [round(lens['B_control_'+z],2) for z in ('bottom','top')]==k['PP_control'][1:]
assert [round(lens['B_active_'+z],2) for z in ('bottom','top')]!=k['PP_active'][1:]
assert [round(lens['B_active_point'],1),round(lens['B_control_point'],1)]==[k['PP_active'][0],k['PP_control'][0]]
ans={
 'flow':{'figure1_randomized_total':sum(R),'withdrawn_before_start':sum(X),'primary_analysis_total':sum(A),'pp_total':sum(PP),'registry_total':f['registry_all_enrollment'],'adherence_using_randomized_pct':r_ad,'adherence_using_analyzed_pct':a_ad,
         'mixed_denominators':[R[0],A[1]],'diagnoses_at_lock':k['diagnosed_at_analysis']},
 'treatment':{'arm_denominators':A,'any_surgery_pct':arm(t['surgery'],A),'radiation_pct':arm(t['radiotherapy'],A),
              'endocrine_pct':arm(e,A),'endocrine_total_from_groups':sum(e),'implied_pct_by_groups':pct(sum(e),sum(A)),'implied_pct_using_text_count':pct(t['endocrine_reported_total'],sum(A))},
 'vector_percent':lens,'printed_km':k,
 'lord_preferences_pct':[pct(lord[a],lord['answered']) for a in ('active','control')],
 'lord_interim_event_fraction_pct':{n:pct(*a) for n,a in v['lord_interim_2026'].items()},
 'loretta':{'upper_minus_threshold_pp':round(lo['year_5'][2]-lo['upper_limit_threshold_pct'],2),'year2':lo['year_2'],'year5':lo['year_5']}
}
class Tags(HTMLParser):
 def __init__(self): super().__init__(convert_charrefs=True); self.x=[]
 def handle_data(self,d): self.x.append(d)
def norm(x):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',x).replace('\u00ad','').replace('‐','-').replace('−','-').replace('–','-')).casefold()
def text_html(path):
 h=Tags();h.feed(path.read_text());return ' '.join(h.x)
def text_pdf(path,pg):
 return subprocess.check_output(['pdftotext','-raw','-f',str(pg),'-l',str(pg),str(path),'-'],text=True)
def assert_chunks(x,z,k):
 q=norm(x)
 for e in z:
  if norm(e) not in q:raise AssertionError((k,e))
 return len(z)
if args.download_dir:
 args.download_dir.mkdir(parents=True,exist_ok=True)
 def fetch(m):
  rq=Request(m['url'],headers={'User-Agent':'Mozilla/5.0 medical literature verification','Accept':'*/*'})
  with urlopen(rq,timeout=22) as f:b=f.read()
  (args.download_dir/m['file']).write_bytes(b)
 with ThreadPoolExecutor(max_workers=10) as ex:list(ex.map(fetch,src))
raw=args.raw_dir or args.download_dir
if raw:
 checks={}
 for m in src:
  b=(raw/m['file']).read_bytes()
  if 'sha256' in m:
   assert sha256(b).hexdigest()==m['sha256'],m['file']
 checks['frozen_pdf_sha256']=sum('sha256' in m for m in src)
 constraints=[
 ('comet-author.pdf',3,['995 Eligible patients enrolled and randomized','498 Randomized to guideline-concordant care','497 Randomized to active monitoring','473 Included in primary intention-to-treat','484 Included in primary intention-to-treat','246 Included in per-protocol','427 Included in per-protocol','25 Did not start study','13 Did not start study','of which 957 were randomized']),
 ('comet-author.pdf',5,['3.1% (95% CI, 2.31%-6.00%)','4.2% (95% CI, 2.31%-6.00%)','8.7% (95% CI, 5.06%-12.21%)','Shaded areas indicate 95% CIs']),
 ('comet-author.pdf',6,['(52%) had received surgery by 6 months','427 (85.9%)','68.4% of the cohort (n = 665)','Any endocrine therapy','345 (71.3)','310 (65.5)','36 (7.4)','126 (26.6)']),
 ('comet-author.pdf',8,['January 16, 2025','reporting of the noninferiority margin']),
 ('china-wang.pdf',3,['该试验于美国 100 个 Alliance','手术±放疗','两组均允许内分泌治疗','上限0.95%','主动监测组4.2%']),
 ('china-wang.pdf',4,['已发表的 ITT 结果显示','76% 的患者选择主动监测','24% 选择手术','患者意愿导向','9.8%','5.2~16.1','18 例发生同侧浸润癌']),
 ('china-wang.pdf',7,['[14] Elshof LE','ejca.2015.05.008','[15] Iwata H']),
 ('china-practice.pdf',3,['指南推荐治疗策略 （手术+辅助治疗）','36.9 个月','4.2%','5.9%','COMET 研究'])
 ]
 for fn,pg,z in constraints:checks[f'{fn} p{pg}']=assert_chunks(text_pdf(raw/fn,pg),z,fn+str(pg))
 checks['publisher HTML after correction']=assert_chunks(text_html(raw/'comet-jama.html'),['January 16, 2025','of which 957 were randomized','246 (52%)','427 (85.9%)','68.4% of the cohort (n = 665)','3.1% (95% CI, 2.31%-6.00%)'],'comet-jama')
 tr=json.loads((raw/'comet-v2.json').read_text()); ps=tr['protocolSection'];rs=tr['resultsSection']
 assert ps['statusModule']['lastUpdatePostDateStruct']['date']=='2026-05-12'
 assert ps['designModule']['enrollmentInfo']=={'count':f['registry_all_enrollment'],'type':'ACTUAL'}
 milestones={m['type']:[int(j['numSubjects']) for j in m['achievements']] for m in rs['participantFlowModule']['periods'][0]['milestones']}
 assert milestones=={'STARTED':R,'COMPLETED':A,'NOT COMPLETED':X}
 reg=[j for j in rs['outcomeMeasuresModule']['outcomeMeasures'] if j['type']=='PRIMARY'][0]
 assert 'Ipsilateral Invasive Cancer' in reg['title']
 vals=[[float(o[key]) for key in ('value','lowerLimit','upperLimit')] for o in reg['classes'][0]['categories'][0]['measurements']]
 assert vals==[k['ITT_active'],k['ITT_control']]
 assert 'Choice for endocrine therapy' in rs['participantFlowModule']['groups'][0]['description']
 assert '+/- radiation choice for endocrine therapy' in rs['participantFlowModule']['groups'][1]['description']
 checks['COMET register']=8
 ld=json.loads((raw/'lord-v2.json').read_text())['protocolSection']
 assert ld['designModule']['designInfo']['allocation']=='NON_RANDOMIZED'
 first=' '.join(ET.parse(raw/'lord-2015-pubmed.xml').getroot().itertext())
 checks['LORD cited 2015 design']=assert_chunks(first,['1240 women','10-year ipsilateral invasive breast cancer free percentage','survey among EORTC and BOOG centres','10.1016/j.ejca.2015.05.008'],'LORD design')
 check=' '.join(ET.parse(raw/'lord-efetch-full.xml').getroot().itertext())
 checks['LORD NLM full JATS']=1+assert_chunks(check,['Questionnaires were available for 384 women','from which 377','Out of 377 women included','288 (76%) reported AS','89 (24%) opted for CT','Data were extracted from baseline questionnaires','trust in the AS-plan','51% reported themes related to cancer worry','treatment for DCIS is not yet/always necessary'],'LORD')
 checks['LORD EORTC']=assert_chunks(text_html(raw/'lord-eortc.html'),['33 out of 363','63/1060','prespecified interim analysis'],'LORD EORTC')
 checks['LORIS CRUK']=assert_chunks(text_html(raw/'loris-cruk.html'),['results for 181 women','year follow up'],'LORIS CRUK')
 checks['LORETTA SABCS']=assert_chunks(text_html(raw/'loretta-sabcs.html'),['A total of 340','341 pts were enrolled','Median follow up is 36','18 pts were found','9.8%','5.2-16.1%'],'LORETTA')
 import fitz
 with fitz.open(raw/'comet-author.pdf') as d:
  page=d[gp['pdf_page']-1]
  dct={o['seqno']:o for o in page.get_drawings()}
  for q,y in [(33,gp['y20']),(45,gp['y0']),(63,gp['y20']),(75,gp['y0'])]:
   o=dct[q]
   assert [round(j,3) for j in o['fill']]==gp['gray_rgb']
   rect=o['rect']
   assert abs((rect.y1+rect.y0)/2-y)<.001,(q,y)
  for key,o in gp['shapes'].items():
   obj=dct[o['seq']];xx=gp[o['x']]
   assert [round(j,3) for j in obj['fill']]==o['color'],key
   yy=sorted({float(a.y) for op,*q in obj['items'] if op=='l' for a,b in [q] if abs(a.y-b.y)<.001 and min(a.x,b.x)<xx<max(a.x,b.x)})
   actual={'min':min(yy),'max':max(yy),'mid':(min(yy)+max(yy))/2}[o['select']]
   assert abs(actual-o['rounded_y'])<.001,(key,actual)
 checks['PDF grid and geometry']=4+len(gp['shapes'])
 ans['raw_checks']=checks
print(json.dumps(ans,ensure_ascii=False,indent=2))
