#!/usr/bin/env python3
"""Reproduce public aggregate counts, bounds and figure calibrations."""
import argparse, collections, datetime, hashlib, html, json, math, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path
P=argparse.ArgumentParser()
P.add_argument('--raw-dir',type=Path,help='local directory containing the manifested original sources')
a=P.parse_args()
base=Path(__file__).resolve().parent
v=json.loads((base/'source-values.json').read_text())
v1,h,z,c=[v[k] for k in ('verwaal','hipect4','zhou','colopec')]
x0,x78,y0,y1=v1['vector_axes_xy']
sx=(x78-x0)/v1['vector_x_max_months']
def pro(y):return (y0-y)/(y0-y1)
r1=pro(v1['R1_sixty_month_plateau_y'])
r2a=pro(v1['R2a_sixty_month_plateau_y'])
cross=(v1['R1_median_crossing_x']-x0)/sx
assert r2a<.06<r1
rt={'60_month_separate_plateaus_percent':[100*r1,100*r2a],'first_R1_median_crossing_months':cross,
 'published_R1_median_and_five_year_percent':[v1['2008_print_R1_median_months'],v1['2008_print_R1_five_year_percent']],
 '2003_overall_and_2008_disease_specific_median_months':[v1['2003_overall_medians_experimental_control'],v1['2008_disease_specific_medians_experimental_control']],
 'equal_group_baseline_standardized_illustration_percent_not_pooled_KM':50*(r1+r2a)}
n,m=h['ITT_experimental_control']
s,t=[row[1] for row in h['age_all_and_arms_mean_sd'][1:]]
def lower(s,t):return math.sqrt(((n-1)*s*s+(m-1)*t*t)/(n+m-1))
lo=lower(s-.05,t-.05)
assert lo>h['age_all_and_arms_mean_sd'][0][1]+.05
pp1=h['PP_2023_and_2026_table1'];pp2=h['2026_figure1_per_protocol']
days=(datetime.date.fromisoformat(h['allocation_software_release'])-datetime.date.fromisoformat(h['last_recruitment_report'])).days
assert days==409 and sum(h['ITT_experimental_control'])==h['assessed_excluded_final'][2]
assert h['assessed_excluded_final'][0]-h['assessed_excluded_final'][1]==h['assessed_excluded_final'][2]
male=round(100*h['control_male_n']/m,1)
assert male==h['control_male_pct_2023_2026_table1'][0]
hr={'public_R_release_after_last_recruitment_days':days,'assessed_excluded_final':h['assessed_excluded_final'],
 'protocol_subgroups_printed':{'figure_2026':pp2,'main_2023_and_table1_2026':pp1,'group_differences':[i-j for i,j in zip(pp2,pp1)]},
 'control_male_pct_calculated_and_printed':[male,h['control_male_pct_2023_2026_table1']],
 'age_SD_group_weighted_raw_lower_bound_without_between_group_term':[lower(s,t),lo],
 'age_SD_printed_aggregate_max_including_roundoff':h['age_all_and_arms_mean_sd'][0][1]+.05,
 'events_first_publication_and_m35_final_risk_table':[h['locoregional_2023_events_exp_ctrl'],h['locoregional_2026_figure2_through_m35_events_exp_ctrl']]}
sums=sum(z['total_control_recurrence_categories'])
recon=sum(z['total_control_recurrence_categories'][i] for i in z['control_categories_with_PM_zero_index'])
def counts_p(k,n,j,m):
 N=n+m;K=k+j;d=math.comb(N,K)
 w=[math.comb(n,x)*math.comb(m,K-x) for x in range(max(0,K-m),min(n,K)+1)]
 obs=math.comb(n,k)*math.comb(m,j)
 return {'fisher_2s':sum(x for x in w if x<=obs)/d,'pearson_2s':math.erfc(abs(k*m-j*n)*math.sqrt(N/(n*m*K*(N-K)))/math.sqrt(2))}
assert sums==22 and recon==9
zr={'control_site_description_total_and_at_least_labelled_PM':[sums,recon],
    'control_PM_count_text_and_site_description':[z['printed_pm_counts_exp_ctrl'][1],recon],
    'control_PM_percent_text_and_site_description':[100*i/z['group_counts'][1] for i in (8,9)],
    'p_text_and_figure':[z['text_printed_logrank_P'],z['figure_2_printed_P']],
    'unordered_count_diagnostics_only':{str(i):counts_p(1,45,i,55) for i in (8,9)}}
out={'Verwaal':rt,'HIPECT4':hr,'Zhou':zr,'COLOPEC_as_known_correction':{'PMFS':c['five_year_PMFS'],'mechanical_complements_incidence_not_competing_risk':[round(100-x,1) for x in c['five_year_PMFS']]}}
def normalize(s):
 s=unicodedata.normalize('NFKC',s).casefold()
 for old in '–—−―‐‑':s=s.replace(old,'-')
 return re.sub(r'\s+','',s)
class ReadHTML(HTMLParser):
 def __init__(self):super().__init__();self.parts=[]
 def handle_data(self,x):self.parts.append(x)
def flatten_html(s):
 p=ReadHTML();p.feed(s);return ' '.join(p.parts)
def pdfstr(fp,n=None):
 cmd=['pdftotext','-raw']
 if n:cmd+=['-f',str(n),'-l',str(n)]
 return subprocess.check_output(cmd+[str(fp),'-'],text=True)
def groups(seq):
 o=[]
 for n in seq:
  if not o or n>o[-1][-1]+1:o.append([n,n])
  else:o[-1][1]=n
 return o
if a.raw_dir:
 raw=a.raw_dir.resolve()
 src=json.loads((base/'sources.json').read_text())
 ck={}
 for item in src['downloaded']:
  fp=raw/item['file'];b=fp.read_bytes()
  assert hashlib.sha256(b).hexdigest()==item['sha256'],fp.name
  ck[fp.name]=0
  for one in item['checks']:
   k=item['kind']
   if k=='pdf':st=pdfstr(fp,one.get('page'))
   elif k=='html':st=flatten_html(b.decode('utf-8',errors='replace'))
   elif k=='xml':
    e=ET.fromstring(b)
    if 'pmid' in one:e=next(x for x in e.findall('.//PubmedArticle') if x.findtext('MedlineCitation/PMID')==one['pmid'])
    st=' '.join(e.itertext())
   elif k=='json':st=str(json.loads(b))
   elif k=='png':
    assert b[:8]==b'\x89PNG\r\n\x1a\n'
    st=str(int.from_bytes(b[16:20],'big'))+'x'+str(int.from_bytes(b[20:24],'big'))
   else:raise ValueError(k)
   missing=[key for key in one['anchors'] if normalize(key) not in normalize(st)]
   assert not missing,(fp.name,one.get('page'),missing)
   ck[fp.name]+=len(one['anchors'])
 import fitz
 from PIL import Image
 import io
 d=fitz.open(raw/'verwaal2008.pdf')
 pa=d[v1['vector_pdf_page']-1]
 drawings=pa.get_drawings()
 g=[i for i in drawings if len(i['items'])==11 and abs(i['rect'].y0-y1)<.015 and abs(i['rect'].y1-y0)<.015]
 assert len(g)==1
 upper=[i for i in drawings if len(i['items'])==26 and abs(i['rect'].x0-x0)<.015 and abs(i['rect'].y0-y1)<.02]
 lower_path=[i for i in drawings if len(i['items'])==188 and abs(i['rect'].x0-x0)<.015]
 assert len(upper)==len(lower_path)==1
 x=x0+sx*60
 def horizontal_at(path):
  return [A.y for _,A,B in path['items'] if abs(A.y-B.y)<.002 and min(A.x,B.x)<=x<=max(A.x,B.x)]
 up,down=horizontal_at(upper[0]),horizontal_at(lower_path[0])
 assert len(up)==len(down)==1
 mc=[A.x for _,A,B in upper[0]['items'] if abs(A.x-B.x)<.002 and pro(A.y)>=.5>pro(B.y)]
 assert len(mc)==1 and abs(mc[0]-v1['R1_median_crossing_x'])<.03
 assert abs(pro(up[0])-r1)<.0003 and abs(pro(down[0])-r2a)<.0003
 d=fitz.open(raw/'zhou24.pdf')
 pa=d[z['figure_2_pdf_page']-1]
 i=pa.get_images(full=True)[0][0]
 im=Image.open(io.BytesIO(d.extract_image(i)['image'])).convert('RGB')
 assert list(im.size)==z['figure_2_embed_dimensions']
 def blue(r,g,b):return b>65 and g>48 and r<110 and g-r>30 and b-g>9
 def red(r,g,b):return r>92 and g<130 and b<130 and r-g>55
 def rows(fn):
  return groups(y for y in range(370,565) if any(v-u>=9 for u,v in groups(x for x in range(125,823) if fn(*im.getpixel((x,y))))))
 bl,rd=rows(blue),rows(red)
 assert len(bl)-1==8 and len(rd)-1==1
 raw_summary={'verified_source_anchors':ck,
              'verwaal_exact_pdf_R1_R2a_percent_and_first_cross':[100*pro(up[0]),100*pro(down[0]),(mc[0]-x0)/sx],
              'zhou_sustained_plateau_pixel_rows':{'control':bl,'HIPEC':rd}}
 out['raw_checks']=raw_summary
print(json.dumps(out,ensure_ascii=False,indent=2))
