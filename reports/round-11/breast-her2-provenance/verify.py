#!/usr/bin/env python3
"""Verify the published HER2 panels, their scoring bounds and two guideline tables."""
import argparse
import hashlib
import itertools
import json
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from scipy.stats import weibull_min

S3 = 'https://pmc-oa-opendata.s3.amazonaws.com/'
CACA_REG='https://www.guidelines-registry.cn/pp/uploads/2025/12/14/%E6%9D%82%E5%BF%97%E7%A4%BE%E4%BF%AE%E6%94%B9%E7%A8%BF%E4%B8%AD%E5%9B%BD%E6%8A%97%E7%99%8C%E5%8D%8F%E4%BC%9A%E4%B9%B3%E8%85%BA%E7%99%8C%E8%AF%8A%E6%B2%BB%E6%8C%87%E5%8D%97%E4%B8%8E%E8%A7%84%E8%8C%832026%E5%B9%B4%E7%89%88.pdf'
SOURCES = {
 'qc24-nature.pdf': ('https://link.springer.com/content/pdf/10.1186/s13058-024-01884-9.pdf','23a772d7eb0f31daef1b59347fbb9c0449f757efdc66852d1908f17269cd501d'),
 '13058_2024_1884_Fig4_HTML.jpg': (S3+'PMC11373503.1/13058_2024_1884_Fig4_HTML.jpg','7c52f30d5a6966ebf88445c6730ac7378cc314f695e4fbd2237f0aa93205e0f4'),
 'PMC11373503.1.xml': (S3+'PMC11373503.1/PMC11373503.1.xml','ceb4d2929e6bbaa6e1a11d4983fcaa2e15d0c92e6eb7be6b6a23d08137758e4c'),
 'PMC6854277.1.pdf': (S3+'PMC6854277.1/PMC6854277.1.pdf','9040b83ae9b034f97dcf81687ba3ffba9b86406393f4be489860b9b83f9b5a4f'),
 'PMC6854277.1.xml': (S3+'PMC6854277.1/PMC6854277.1.xml','38566b3d78ec95d18b8e1549e0749bdd7cccf19ae585139b47663831d16004c8'),
 'nhc22-zh.pdf': ('https://www.nhc.gov.cn/cms-search/downFiles/c001a73dfefc4ace889a1ea6e0230865.pdf','9d3b51f20abe6b80fa2f6273d371c36e14554bfecceb84a274ffe60195c8ffae'),
 'caca26-pub.pdf': ('https://www.publish.founderss.cn/rc-pub/front/front-article/download/145257590/lowqualitypdf/','85158f3289fc81b02e290523b99cdb7e3d7095432f28721d6c4ae824184ce272'),
 'caca26-reg.pdf': (CACA_REG,'3baaad1eef8d3989b40644aa56943962eaa1af42ed00ef2069f271fdfb8c2365'),
 'nhc22-ca.pdf': ('https://www.cicams.ac.cn/Uploads/Picture/2022/09/08/u6319adb331db1.pdf','9d3b51f20abe6b80fa2f6273d371c36e14554bfecceb84a274ffe60195c8ffae'),
}
RAW_PANEL_SHA='20d2d66096f172a6a7503f165469435e62e984e8cb64a695ecaab20afe510c4d'
CASE_IDS='P10 P12 P2 P11 P15 P3 P13 P6 P7 A2 P4 P8 P5 A5'.split()
GOLD=tuple(map(int,'00111112222222'))
NOT_DISPLAYED={'A4':[1,2],'P14':[0,1]}
ROWS=dict(zip('U8 U9 U10 U11 U7 U12 U13 U14 U1 U15'.split(), (
 '11222202222222', '11222102222221', '11212202322222', '11222213322222',
 '10111102221111', '00111012311111', '00222122221112', '01222112222111',
 '10221113312211', '00110102211111'
)))
XS=[121,165,217,261,304,347,390,443,487,530,574,617,661,704]
YS=[969,992,1016,1039,1072,1095,1128,1152,1175,1199]

def digest(p):
 return hashlib.sha256(p.read_bytes()).hexdigest()

def spaces(s):
 return ' '.join(s.split())

def pdftext(p):
 return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)

def xmltext(p):
 return spaces(' '.join(ET.parse(p).getroot().itertext()))

def colour_code(a,k,threshold=18):
 proto=np.array([[169,208,143],[255,192,0],[206,225,242]], dtype=int)
 calls={}
 max_delta_sq=0
 for code,y in zip(ROWS,YS):
  predicted=[]
  for x in XS:
   patch=a[(y-2)*k:(y+3)*k,(x-2)*k:(x+3)*k,:]
   pix=np.median(patch.reshape(-1,3),axis=0)
   d=((proto-pix[None,:])**2).sum(-1)
   minidx=int(d.argmin()); max_delta_sq=max(max_delta_sq,int(d[minidx]))
   assert d[minidx]<threshold**2
   predicted.append('COU'[minidx])
  calls[code]=''.join(predicted)
 return calls,max_delta_sq

def recover_hist(a,k):
 # PDF/JPEG axes: y≈827 at 0, y≈765 at 0.025, y≈703 at 0.05,
 # y≈642 at 0.075, about 2466 pixels per density unit after scale normalization.
 hues=np.array([[252,173,132],[204,168,156]],dtype=int)
 tops=[]; estimates=[]
 for x in [236,298,360,422,472,546,607,668]:
  patch=a[595*k:829*k,(x-3)*k:(x+3)*k]
  d=((patch[:,:,None,:]-hues)**2).sum(-1).min(-1)
  scan=np.where((d<22**2).sum(1)>=d.shape[1]*.75)[0]
  assert len(scan)
  y=float(scan[0]/k+595)
  tops.append(y)
  estimates.append((827-y)/2466*169*3) # 3 percentage-point bins.
 # The overlaid lowest bar is not measured from pixels; use the Results n=2.
 return {'orange_tops_normalized_px':tops,'case_count_estimates':estimates,
         'case_count_by_successes_8_to_16':[2]+[round(x) for x in estimates]}

def simple_rule(r,c):
 return c>6 or r>2

def attachment_rule(r,c):
 if (r>=2 and c>=4) or (r<2 and c>=6): return 'positive_box'
 if r<2 and c<4:return 'negative_box_under_4'
 if r<2 and 4<=c<6:return 'negative_box_4_to_under_6'
 return 'no_explicit_numeric_box'

def pct_calls(total,printed):
 return [x for x in range(total+1) if abs(100*x/total-printed)<0.05-1e-10]

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('raw',type=Path)
 p.add_argument('--fetch',action='store_true')
 args=p.parse_args()
 if args.fetch:args.raw.mkdir(parents=True,exist_ok=True)
 src={}
 for f,(u,h) in SOURCES.items():
  item=args.raw/f
  if not item.exists() and args.fetch:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as req:
    item.write_bytes(req.read())
  assert digest(item)==h, (f,digest(item),h)
  src[f]={'url':u,'sha256':h}
 with tempfile.TemporaryDirectory() as t:
  cmd=['pdfimages','-f','9','-l','9','-png',str(args.raw/'qc24-nature.pdf'),str(Path(t)/'p')]
  subprocess.run(cmd,check=True)
  pdfpanel=Path(t)/'p-000.png'
  assert digest(pdfpanel)==RAW_PANEL_SHA
  inputs=[(args.raw/'13058_2024_1884_Fig4_HTML.jpg',1),(pdfpanel,2)]
  extracted={};hist={};metrics={}
  for f,k in inputs:
   a=np.asarray(Image.open(f).convert('RGB'),dtype=int)
   extracted[f.name],metrics[f.name]=colour_code(a,k)
   hist[f.name]=recover_hist(a,k)
  assert len({tuple(x.items()) for x in extracted.values()})==1
  assert len({tuple(x['case_count_by_successes_8_to_16']) for x in hist.values()})==1
 histogram=next(iter(hist.values()))['case_count_by_successes_8_to_16']
 assert histogram==[2,8,10,18,38,45,24,20,4] and sum(histogram)==169
 current=next(iter(extracted.values()))
 # JATS and PDF supply counts, captions and case assignments, without inferring them from pixels.
 qc=xmltext(args.raw/'PMC11373503.1.xml')
 assert 'we finally collected valid results from 169 institutions' in qc, qc[:100]
 assert 'Detailed scoring results of sixteen cases evaluated by ten participants' in qc
 assert 'for 8 out of 16 cases' in qc and 'for 8 out of 16' in pdftext(args.raw/'qc24-nature.pdf')
 xue_rows={}
 for k,raw in ROWS.items():
  scores=tuple(map(int,raw))
  expect=''.join('O' if x>z else 'U' if x<z else 'C' for x,z in zip(scores,GOLD))
  assert current[k]==expect,(k,scores,expect,current[k])
  counts=Counter(expect)
  xue_rows[k]={'visible_scores':list(scores),'visible_classes':expect,
    'visible_correct':counts['C'],'visible_overcalls':counts['O'],'visible_undercalls':counts['U'],
    'displayed_cells':len(scores),'globally_undisplayed_cases':list(NOT_DISPLAYED),
    'possible_total_before_global_histogram':[counts['C'],counts['C']+2]}
 target=Counter({8:histogram[0],9:histogram[1]})
 assert sum(target.values())==len(ROWS) and (9/16)<.59<(10/16)
 possible=[]
 for offsets in itertools.product(range(3),repeat=len(ROWS)):
  if Counter(x['visible_correct']+off for x,off in zip(xue_rows.values(),offsets))==target:possible.append(offsets)
 assert len(possible)==1 and sum(possible[0])==19
 for x,off in zip(xue_rows.values(),possible[0]):
  x.update(inferred_missing_correct_count_if_same_scoring=off,inferred_score_if_same_scoring=x['visible_correct']+off)
 n_p10=pct_calls(169,28.4);n_p12=pct_calls(169,14.8);n_2plus=pct_calls(338,.3)
 assert (n_p10,n_p12,n_2plus)==([48],[25],[1])
 control=338-n_p10[0]-n_p12[0]-n_2plus[0]
 assert round(100*control/338,1)==78.1
 merged=(5*(79.8+16.2)+7*(24.9+72.4))/12
 assert round(merged,1)==96.8
 x=[score/16*100 for score,n in enumerate(histogram,start=8) for _ in range(n)]
 fitted=weibull_min.fit(x,floc=0)
 assert abs(fitted[0]-8.58)<.01 and abs(fitted[2]-83.21)<.01
 wangroot=ET.parse(args.raw/'PMC6854277.1.xml').getroot()
 def table(n):
  return next(t for t in wangroot.iter('table-wrap') if spaces(' '.join(t.find('label').itertext()))==f'Table {n}')
 data=[]
 for row in table(3).iter('tr'):
  data.append([spaces(' '.join(c.itertext())) for c in row if c.tag in {'th','td'}])
 assert any(r[-4:]==['2+','2','2','0'] for r in data),data
 assert '331' in spaces(' '.join(table(4).itertext()))
 groups=[318,29,4,53,1406]
 assert sum(groups)==1810
 positive_subtotals={'body_and_table4':[318,0,3,10,0],
 'table3_if_same_binary_label':[318,0,1,10,0]}
 nhc=spaces(pdftext(args.raw/'nhc22-zh.pdf').replace('\uf0b3','≥'))
 assert '基因>6或HER2/CEP17比值>2.0' in nhc
 assert '平均HER2拷贝数/细胞≥4.0，比值≥2.0或平均HER2拷贝 数/细胞≥6.0，比值<2.0' in nhc
 editions={}
 for f,p,fig in [('caca26-pub.pdf',36,93),('caca26-reg.pdf',35,93)]:
  pages=pdftext(args.raw/f).split('\f')
  body=''.join(pages[p-1].split())
  figure=spaces(pages[fig-1])
  assert '比值＜2.0且HER2基因拷贝数≥6.0则可判断' in body
  assert '≥6.0信号/细胞 ≥4.0且＜6.0信号/细胞' in figure
  assert '图2 HER2双探针原位杂交检测判读标准' in figure
  editions[f]={'PDF_page_main_body':p,'PDF_page_figure2':fig,'group3_low_ratio_copies_min':6.0,
               'main_and_figure_use_inclusive_minimum':True}
 scenarios=[]
 for r,c in [(2.00,5),(1.80,6.00),(2.20,3.0),(2.10,4.5),(1.80,5.7)]:
  scenarios.append({'IHC':'2+','HER2_to_CEP17':r,'copies_per_cell':c,
    'body_clause_positive':simple_rule(r,c),'attachment_numeric_box':attachment_rule(r,c)})
 print(json.dumps({
 'sources':src, 'pdf_figure_object_extracted':{'physical_page':9,'decoded_png_sha256':RAW_PANEL_SHA},
 'nhc_rule_scenarios':scenarios, 'CACA_2026_independent_edition_positive_control':editions,
 'Wang_2019':{'table3_as_read':data,'total_case_group_sizes':groups,
  'positive_by_group':positive_subtotals,'positive_totals':{k:sum(v) for k,v in positive_subtotals.items()},
  'positive_pct':{k:100*sum(v)/sum(groups) for k,v in positive_subtotals.items()}},
 'Xue_2024':{'figure4d_visible_assigned':dict(zip(CASE_IDS,GOLD)), 'figure4d_undisplayed_cases_and_allowed_scores':NOT_DISPLAYED,
    'figure_colors_max_squared_RGB_distance':metrics,'per_institution':xue_rows,'both_carrier_histogram':hist,
    'histogram_MLE_weibull_shape_and_scale':[float(fitted[0]),float(fitted[2])],
    'published_Weibull_5_percent_quantile':float(weibull_min.ppf(.05,8.58,scale=83.21)),
    'zero_category_positive_control':{'agreements':control,'total_calls':338,'percent':100*control/338,
    'P10_rated_1plus':48,'P12_rated_1plus':25,'both_rated_2plus':1,'both_rated_3plus':0},
    'merging_1_and_2plus_positive_control_pct':merged}},
 ensure_ascii=False,indent=2))

if __name__=='__main__':main()
