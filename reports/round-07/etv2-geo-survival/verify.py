#!/usr/bin/env python3
"""Reproduce published ETV2 panel 2c from Supplementary Table S3 and GEO.
Python 3 + numpy, pillow, scipy. Source items can be cached with --cache.
Outputs aggregates only; does not write patient-level records.
"""
import argparse, gzip, hashlib, io, json, math, re, statistics, urllib.request, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import distance_transform_edt

ART = '10.1038/s41392-018-0007-8'
PUB = 'https://media.springernature.com/'
PRIMARY = {
 'figure2.jpg': (PUB+'full/springer-static/image/art%3A10.1038%2Fs41392-018-0007-8/MediaObjects/41392_2018_7_Fig2_HTML.jpg', '769a5cd7b8baf432ecde2bfedb430e780e3c2e6cde4cb68aa2659554b7d96786'),
 'supplement.xlsx': (PUB+'original/springer-static/esm/art%3A10.1038%2Fs41392-018-0007-8/MediaObjects/41392_2018_7_MOESM2_ESM.xlsx', '99663b909324b2952260171f6fce3efb031a9538f53572b90546720faf8f1ac3'),
 'GDS1815.soft.gz': ('https://ftp.ncbi.nlm.nih.gov/geo/datasets/GDS1nnn/GDS1815/soft/GDS1815.soft.gz', '48d72595d3abd77527fca0250878146dac85b3d3cf11171dcea8941e1794ed2c'),
 'article.pdf': ('https://www.nature.com/articles/s41392-018-0007-8.pdf','a9448f82c0b6c4199d65196dd10764400ab7f188068bd81b2cae02c90f4b8173')
}

def retrieve(cache, name):
 url, expected = PRIMARY[name]
 loc=cache / name
 if loc.is_file():
  data=loc.read_bytes()
 else:
  with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
   data=r.read()
 if hashlib.sha256(data).hexdigest()!=expected: raise ValueError(f'Source bytes changed: {name}')
 if not loc.is_file(): loc.write_bytes(data)
 return data

def records(book):
 with zipfile.ZipFile(io.BytesIO(book)) as z:
  # Map named worksheet from workbook and relationships, then read only needed cells.
  w=ET.fromstring(z.read('xl/workbook.xml'))
  sheet=next(t for t in w.findall('.//{*}sheet') if t.get('name')=='Table S3')
  rid=sheet.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')
  rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
  target=next(x.get('Target') for x in rel if x.get('Id')==rid)
  w=ET.fromstring(z.read(target.lstrip('/') if target.startswith('/') else 'xl/'+target))
  ss=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
  def value(q):
   s=q.findtext('{*}v','')
   return ss[int(s)] if s and q.get('t')=='s' else s
  out=[]
  for row in w.findall('.//{*}row'):
   end=len(row.get('r'))
   cols={q.get('r')[:-end]:q for q in row.findall('{*}c')}
   v={k:value(q) for k,q in cols.items() if k in ('A','C','D','O','P')}
   if not re.fullmatch(r'GSM[0-9]+',v.get('A','')): continue
   flag=v['P'].upper()
   if flag not in ('YES','NO'): raise ValueError('Unexpected censor code')
   out.append((v['A'],float(v['C']),int(v['D']),float(v['O']),flag=='NO',int(cols['C'].get('s'))))
  assert len(out)==len({a[0] for a in out})==75
  return out

def geo_matches(raw, rows):
 header=values=None
 with gzip.GzipFile(fileobj=io.BytesIO(raw)) as fh:
  for line in fh:
   if line.startswith(b'ID_REF\t'):header=line.decode().rstrip('\r\n').split('\t')
   if line.startswith(b'215510_at\t'):
    values=line.decode().rstrip('\r\n').split('\t')
    break
 assert header and values and values[1]=='ETV2'
 d={k:float(v) for k,v in zip(header,values) if re.fullmatch(r'GSM\d+',k)}
 a=[abs(r[1]-d[r[0]]) for r in rows if r[0] in d]
 return {'geo_series':'GSE4271','dataset':'GDS1815','probe':'215510_at','geo_probe_samples':len(d),'with_matching_GSM':len(a),'same_numeric_signal':sum(x<1e-9 for x in a),'max_abs_diff':max(a)}

def logrank(high, low):
 all_=high+low
 o_minus_e=var=0.
 for t in sorted({r[3] for r in all_ if r[4]}):
  h=sum(r[3]>=t for r in high)
  l=sum(r[3]>=t for r in low)
  n=h+l
  d_h=sum(r[3]==t and r[4] for r in high)
  d=sum(r[3]==t and r[4] for r in all_)
  o_minus_e += d_h-h*d/n
  if n>1: var += (h*l*d*(n-d))/(n*n*(n-1))
 return {'chi2':o_minus_e**2/var,'two_sided_p':math.erfc(abs(o_minus_e)/math.sqrt(2*var))}

def km(rows):
 p=1.
 result=[]
 for t in sorted({r[3] for r in rows if r[4]}):
  n=sum(r[3]>=t for r in rows)
  d=sum(r[3]==t and r[4] for r in rows)
  p*=1-d/n
  result.append((t,p))
 return result

def stats(rows):
 drops=km(rows)
 median_first=None
 median_prism=None
 for i,(t,p) in enumerate(drops):
  if p<=.5+1e-10:
   median_first=t
   median_prism=(t+drops[i+1][0])/2 if abs(p-.5)<1e-10 and i+1<len(drops) else t
   break
 return {'n':len(rows),'events':sum(r[4] for r in rows),'median_first_drop_at_or_below_50':median_first,'median_with_midpoint_at_50':median_prism,'drop_count':len(drops)}

def fig_match(image, proposals):
 rgb=np.array(Image.open(io.BytesIO(image)).convert('RGB')).astype(np.int16)
 if rgb.shape!=(1698,1500,3): raise ValueError('Unexpected publisher image dimensions')
 black=rgb.max(axis=2)<50
 def center(a,start):
  return float(np.flatnonzero(a==a.max()).mean()+start)
 x0=center(black[1240:1550,701:715].sum(axis=0),701)
 x600=center(black[1578:1586,1276:1288].sum(axis=0),1276)
 y0=center(black[1570:1581,745:1260].sum(axis=1),1570)
 y100=center(black[1159:1172,696:705].sum(axis=1),1159)
 r,g,b=rgb.transpose(2,0,1)
 red=(r>145)&((r-g)>90)&((r-b)>110)
 blue=(b>105)&((b-r)>70)&((b-g)>35)
 sel=np.zeros(red.shape,bool)
 sel[1159:1581,704:1286]=True
 sel[1162:1230,800:864]=False # exclude red/blue legend glyphs
 rt={'axes_px':{'x0':x0,'x600':x600,'y0':y0,'y100':y100},'plot_box_xyxy':[704,1159,1286,1581],
     'legend_box_excluded_xyxy':[800,1162,864,1230],'distance_threshold_px':4,'candidate_groups':{}}
 for name,(high,low) in proposals.items():
  rt['candidate_groups'][name]={}
  for key,rows,obs in [('high_red',high,red),('low_blue',low,blue)]:
   p=1.
   points=[(0,1.)]
   for t,v in km(rows):
    points.extend([(t,p),(t,v)])
    p=v
   points.append((max(r[3] for r in rows),p))
   curve=Image.new('L',(1500,1698))
   line=[(round(x0+t*(x600-x0)/600),round(y0-v*(y0-y100))) for t,v in points]
   ImageDraw.Draw(curve).line(line,fill=1,width=1)
   candidate=np.asarray(curve).astype(bool)&sel
   observed=obs&sel
   x=distance_transform_edt(~observed)[candidate]
   y=distance_transform_edt(~candidate)[observed]
   rt['candidate_groups'][name][key]={
    'candidate_path_pixels':len(x),'observed_colour_pixels':len(y),
    'candidate_within_4_of_observed_fraction':float(np.mean(x<=4)),
    'observed_within_4_of_candidate_fraction':float(np.mean(y<=4)),
    'mean_distance_candidate_to_observed_px':float(x.mean()),
    'mean_distance_observed_to_candidate_px':float(y.mean()),
    'p95_distance_candidate_to_observed_px':float(np.quantile(x,.95)),
    'p95_distance_observed_to_candidate_px':float(np.quantile(y,.95))}
 return rt

def analyze(source):
 L=records(source['supplement.xlsx'])
 m=statistics.mean(r[1] for r in L)
 tests={}
 proposals={}
 for name, cond in [('Value_mean',lambda r:r[1]>m),('Value_22',lambda r:r[1]>22),('Rank_22_eq_low', lambda r:r[2]>22),('Rank_22_eq_high',lambda r:r[2]>=22),('Rank_22_drop_eq',lambda r:r[2]>22),('Excel_Value_cell_style_20',lambda r:r[-1]==20)]:
  keep=[r for r in L if not (name=='Rank_22_drop_eq' and r[2]==22)]
  hi=[r for r in keep if cond(r)];lo=[r for r in keep if not cond(r)]
  tests[name]={'high':stats(hi),'low':stats(lo),'logrank':logrank(hi,lo)}
  proposals[name]=(hi,lo)
 mean_hi,mean_lo=proposals['Value_mean']
 assert set(mean_hi)==set(proposals['Excel_Value_cell_style_20'][0])
 return {'cutoff_Value_mean':m,'same_partition_if_strict_greater_cutoff_interval':
   {'include_lower_bound': max(r[1] for r in mean_lo),'exclude_upper_bound': min(r[1] for r in mean_hi)},
   'Value_equals_22':sum(r[1]==22 for r in L),'Rank_equals_22':sum(r[2]==22 for r in L),
   'matching_high_groups_Value_mean_and_Rank_22_eq_low':len(set(mean_hi)&set(proposals['Rank_22_eq_low'][0])),
   'source_ancestry':geo_matches(source['GDS1815.soft.gz'],L),'proposals':tests,
   'pixel_verification':fig_match(source['figure2.jpg'],{k:proposals[k] for k in ('Value_mean','Value_22','Rank_22_eq_low')})}

def main():
 p=argparse.ArgumentParser(__doc__)
 p.add_argument('--cache',type=Path,default=Path('.etv2-source'))
 args=p.parse_args()
 args.cache.mkdir(exist_ok=True,parents=True)
 data={n:retrieve(args.cache,n) for n in PRIMARY}
 out={'doi':ART,'original_sources':{n:{'url':v[0],'sha256':v[1]} for n,v in PRIMARY.items()},'results':analyze(data)}
 print(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
if __name__=='__main__': main()
