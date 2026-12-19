#!/usr/bin/env python3
"""pip install pymupdf numpy scipy pillow; python verify.py [cache] [--previews]"""
import sys,re,json,hashlib,io,urllib.request as U,concurrent.futures as F,xml.etree.ElementTree as X
from pathlib import Path
import fitz,numpy as np
from scipy.stats import ttest_ind_from_stats,chi2_contingency,fisher_exact,t as student
from PIL import Image
D=Path(sys.argv[1] if len(sys.argv)>1 else 'cache');D.mkdir(parents=True,exist_ok=True)
M='https://pmc-oa-opendata.s3.amazonaws.com/'
PDF='https://translationalneurodegeneration.biomedcentral.com/track/pdf/10.1186/s40035-018-0129-5'
GEO='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141578&targ=gsm&form=text&view=brief'
urls={
'Ba PDF':('Ba.pdf',M+'PMC6174574.1/PMC6174574.1.pdf','6548347be65a6956c815898f6b79a0dab3123775b953ec665f353f630e027d44'),
'Ba JATS':('PMC6174574.xml',M+'PMC6174574.1/PMC6174574.1.xml','9ff7f4348357d7f18bbfc36718eb305ad1b168107fbb74fc7b6ff2a1dbf79034'),
'Guan PDF':('Guan2022.pdf',M+'PMC9532252.1/PMC9532252.1.pdf','bb9c73b405dcbe47558cf517c2ee9219fff3b44031e20536b9afb8888ee228ec'),
'Guan JATS':('PMC9532252.xml',M+'PMC9532252.1/PMC9532252.1.xml','3c0f5fc299556a371a370d2274f49f3223c19496fcde11c1ba6edd49a2795b2b'),
'GEO sample metadata only':('GSE141578-gsm.soft',GEO,None)}
S=lambda b:hashlib.sha256(b).hexdigest()
def get(k):
 n,u,h=urls[k];p=D/n
 if not p.exists():
  with U.urlopen(U.Request(u,headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=35) as r:p.write_bytes(r.read())
 b=p.read_bytes()
 if h is not None:assert S(b)==h,(k,S(b))
 return k,b
with F.ThreadPoolExecutor(5) as p: a=dict(p.map(get,urls))
tt=lambda z:' '.join(' '.join(z.itertext()).split())
ba=X.fromstring(a['Ba JATS']); g=X.fromstring(a['Guan JATS'])
f=fitz.open(stream=a['Ba PDF'],filetype='pdf');j=fitz.open(stream=a['Guan PDF'],filetype='pdf')
pt=lambda p:' '.join(p.get_text().split())
assert '354 pg/ml' in pt(f[3]) and '2.7 point decline' in pt(f[3])
assert '324 pg/ml' not in pt(f[3])
assert 'The percent of Mac and NK was decreased in PD CSF.' in pt(j[4])
assert re.search(r'ratio of NK cells and macrophages\s*\(Mac\) was found to be higher',pt(j[3]),re.I)
eq=next(' '.join(t.text.split()) for t in ba.iter() if t.tag.endswith('tex-math') and t.text and '\\Delta' in t.text)
assert '\\mathrm{MoCA}\\ \\mathrm{follow}-\\mathrm{up}-\\mathrm{MoCA}\\ \\mathrm{baseline}' in eq
tab4=ba.find('.//table-wrap[@id="Tab4"]')
B={tt(p[0]):[tt(x) for x in p[1:]] for p in tab4.findall('.//tbody/tr')}
s=float(re.search(r'−([0-9.]+)',B[next(k for k in B if '(RBD group)' in k)][0])[0].replace('−','-'))
assert s==-0.03
base=26.98
model=dict(predictor_contrast_pg_per_ml=[354,384],beta=s,fitted_endpoint_pp_difference=round(s*(354-384),5),illustrative_baseline_moca=base,three_year_raw_points_if_3y_endpoint=round(base*s*(354-384)/100,6),three_year_raw_points_if_annualized_linear=round(3*base*s*(354-384)/100,6),printed_example_extra_decline_in_raw_points=2.7,table4=B,equation='100*(follow-up MoCA - baseline MoCA)/baseline MoCA',scaling_report_note='interaction from common model with potentially different adjustment or unstated scaling; comparison not forced by group coefficients')
b=f.extract_image(99);assert S(b['image'])=='ad13723853491f5b75ca838ceb12f23929a3b0ce2e7887e0767dddf520cb6811'
img_b=np.asarray(Image.open(io.BytesIO(b['image'])).convert('RGB'))
# Pixel positions in the publication panel B, labels and bar interiors identified from the rendered chart.
b_checks=[]
for x in [1046,1287]:
 c=img_b[326:421,x-5:x+6].mean((1,2)); hits=np.where(c<125)[0]+326
 b_checks.append(dict(column=x,dark_y_range=[int(hits.min()),int(hits.max())]))
assert b_checks[0]['dark_y_range'][1]>b_checks[1]['dark_y_range'][1]>332
row=lambda k,tab: next([tt(c) for c in r] for r in ba.find(f'.//table-wrap[@id="{tab}"]').findall('.//tbody/tr') if k in tt(r[0]))
x_gds=row('Geriatric Depression Scale','Tab1'); x_ab=row('Aβ','Tab3')
def report(row):
 x,y,z=row[1:]; m1,s1=map(float,x.split('±'));m2,s2=map(float,y.split('±'));n1,n2=136,214
 d=abs(m1-m2); d_hi=d+.01;d_lo=max(0,d-.01)
 def p_eq(d,a,b,n1,n2):
  s2=((n1-1)*a*a+(n2-1)*b*b)/(n1+n2-2)
  return 2*student.sf(d/np.sqrt(s2*(1/n1+1/n2)),n1+n2-2)
 r,c=np.mgrid[2:137,2:215]
 return dict(row=row,student_p=ttest_ind_from_stats(m1,s1,n1,m2,s2,n2,equal_var=True).pvalue,welch_p=ttest_ind_from_stats(m1,s1,n1,m2,s2,n2,equal_var=False).pvalue,p_bounds_with_rounding_full_counts=[p_eq(d_hi,s1-.005,s2-.005,n1,n2),p_eq(d_lo,s1+.005,s2+.005,n1,n2)],student_p_lower_bound_all_counts_to_printed_caps=float(p_eq(d_hi,s1-.005,s2-.005,r,c).min()))
tests={'Geriatric_Depression_Scale':report(x_gds),'CSF_Abeta42':report(x_ab)}
def xt(a,n,b,m,p0):
 v=[[a,n-a],[b,m-b]]
 return dict(printed_p=p0,counts=v,pearson=chi2_contingency(v,correction=False).pvalue,yates=chi2_contingency(v,correction=True).pvalue,fisher_two_sided=fisher_exact(v).pvalue)
tests.update(males=xt(92,136,137,214,.564),UPDRS_item_1_1=xt(39,136,46,214,.159))
assert tests['Geriatric_Depression_Scale']['student_p_lower_bound_all_counts_to_printed_caps']>.0655
gu=j.extract_image(82);assert S(gu['image'])=='df65e16b81342930040263aac9b9095dcce67af5c982d0537f4ad58853a60a29';I=Image.open(io.BytesIO(gu['image'])).convert('RGB');y=np.asarray(I).mean(2)
K={}
for group,meta in {'Mac':[(2704,2179),(2864,2001)],'NK':[(3125,2170),(3294,2010)]}.items():
 ss=[]
 for x,p0 in meta:
  dr=[p for p in range(p0-12,p0+13) if np.mean(y[p,x-20:x+20])<59]
  assert dr
  ss.append([min(dr),max(dr)])
 assert ss[1][1]<ss[0][0]
 K[group]=dict(columns=[x for x,p0 in meta],native_y_dark_runs_HC_and_PD=ss,median_pixel_separation=np.mean(ss[0])-np.mean(ss[1]))
sheet=g.find('.//table-wrap')
sx={}
for s in re.split(r'(?m)^\^SAMPLE = ',a['GEO sample metadata only'].decode('utf8','replace'))[1:]:
 k=s.splitlines()[0].strip()
 q=re.search(r'(?m)^!Sample_characteristics_ch1 = diagnosis: (.+)$',s)
 r=re.search(r'(?m)^!Sample_characteristics_ch1 = tissue: (.+)$',s)
 if q and r:sx[k]=(q[1].strip(),r[1].strip().lower())
nGEO={}
for q,r in sx.values():
 if r=='cerebrospinal fluid':nGEO[q]=nGEO.get(q,0)+1
res=[]
for n in sheet.findall('.//tbody/tr'):
 k,c,d=map(tt,n)
 diag,tissue=sx[k]
 assert diag==("Parkinson's Disease" if d=='PD' else 'healthy control') and tissue=='cerebrospinal fluid'
 res.append(dict(accession=k,Guan_group=d,cells=int(c.replace(',','')),GEO_diagnosis=diag))
assert len(res)==14 and nGEO=={"Parkinson's Disease":9,'healthy control':11,'Dementia with Lewy Bodies':2}
if '--previews' in sys.argv:
 I.crop((2500,1760,3450,2250)).save(D/'Guan2F-crop.png')
 Image.open(io.BytesIO(b['image'])).save(D/'Ba1-native.png')
o=dict(sources={k:dict(url=urls[k][1],sha256=S(z) if k!='GEO sample metadata only' else None) for k,z in a.items()},Ba=dict(publisher_url=PDF,pages=[2,4,5,7],formula_tex=eq,figure1=dict(page=5,xref=99,sha256=S(b['image']),negative_bars=b_checks),published_regression_and_example=model,baseline_tests=tests),Guan=dict(publisher_url='https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.992505/pdf',figure2=dict(page=5,xref=82,sha256=S(gu['image']),width=I.width,height=I.height,row_origin='native image upper left',readouts=K),full_GEO_CSF_sample_counts=nGEO,replication_selected=res,selected_cell_totals={k:sum(r['cells'] for r in res if r['Guan_group']==k) for k in ['PD','HC']}))
print(json.dumps(o,ensure_ascii=False,indent=2))
