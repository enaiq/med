#!/usr/bin/env python3
"""Trace published Table 6/forest-plot input types from independent original records."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request,urlopen
from lxml import etree as E
import fitz

BASE='https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:'
F={
 'yao.xml':BASE+'11736866&metadataPrefix=pmc',
 'shiu.xml':BASE+'8555953&metadataPrefix=pmc',
 'davenport.xml':BASE+'5432410&metadataPrefix=pmc',
 'cao.xml':BASE+'5072254&metadataPrefix=pmc',
 'lall.xml':BASE+'9262786&metadataPrefix=pmc',
 'tianjin-pubmed.xml':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29542866,27748334,27852795,33470706,33617148,35660947,27092327&retmode=xml',
 'meta-fig.pdf':'https://pmc-oa-opendata.s3.amazonaws.com/PMC8555953.1/PMC8555953.1.pdf',
 'yao-updated.pdf':'https://turkjgastroenterol.org/public/pdfs/417/TJG_20240188_nlm_new_indd.pdf'
}
pa=argparse.ArgumentParser()
pa.add_argument('--cache',type=Path,required=True)
pa.add_argument('--fetch',action='store_true')
args=pa.parse_args()
C=args.cache
if args.fetch:C.mkdir(parents=True,exist_ok=True)
for n,u in F.items():
 if not (C/n).exists() and args.fetch:
  with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=30) as r:
   (C/n).write_bytes(r.read())
def tag(a,t):return a.xpath('.//*[local-name()=$t]',t=t)
def txt(k): return ' '.join(''.join(k.itertext()).split())
def art(n):return E.parse(str(C/n)).xpath('//*[local-name()="article"]')[0]
def row(a,i,p):
 return next([txt(x) for x in r] for r in tag(a.xpath('.//*[@id=$i]',i=i)[0],'tr') if txt(r[0]).startswith(p))
def txtp(a,s):return next(txt(k) for k in tag(a,'p') if s in txt(k))
def abstract(P):
 return txt(E.parse(str(C/'tianjin-pubmed.xml')).xpath('//PubmedArticle[MedlineCitation/PMID=$p]//Abstract',p=P)[0])
def page(n,i):
 return subprocess.check_output(['pdftotext','-f',str(i),'-l',str(i),'-layout',str(C/n),'-'],stderr=subprocess.DEVNULL).decode()
yao=art('yao.xml'); shiu=art('shiu.xml'); d=art('davenport.xml'); cao=art('cao.xml'); lall=art('lall.xml')
tableid='t6-tjg-36-1-15'
refs={}
for i in (22,26,28,29):
 o=yao.xpath('.//*[@id=$k]',k=f'b{i}-tjg-36-1-15')[0]
 refs[str(i)]={v.get('pub-id-type'):txt(v) for v in tag(o,'pub-id')}
assert refs['22']['doi']==refs['29']['doi']=='10.1136/gutjnl-2015-310456'
d_doi=next(txt(k) for k in tag(d,'article-id') if k.get('pub-id-type')=='doi')
assert d_doi=='10.1136/gutjnl-2016-312893'
pdf_refs={}
with fitz.open(C/'yao-updated.pdf') as raw:
    p9=raw[8]
    for link in p9.get_links():
        uri=link.get('uri','')
        if not any(uri.endswith(z) for z in (d_doi,refs['22']['doi'])): continue
        rect=link['from']; region=fitz.Rect(p9.rect.width/2,rect.y0-42,p9.rect.width,rect.y1+2)
        t=p9.get_textbox(region)
        k='29' if '29. Davenport' in t else '22' if '22. Bettington' in t else None
        if k: pdf_refs[k]={'target':uri,'rect_pt':[round(v,2) for v in rect]}
assert pdf_refs['29']['target'].endswith(d_doi)
assert pdf_refs['22']['target'].endswith(refs['22']['doi'])
drow=row(yao,tableid,'Davenport')
assert drow[3]=='6404' and drow[-1]=='3.34'
ytj=subprocess.check_output(['pdftotext','-layout',str(C/'yao-updated.pdf'),'-'],
                           stderr=subprocess.DEVNULL).decode().split('\f')
yp=next(i for i,p in enumerate(ytj,1) if 'Davenport' in p and '3.34' in p)
d_meta=row(shiu,'T1','Davenport')
assert 'Retrospective cohort' in d_meta[3] and d_meta[4]=='6404'
ds=txtp(d,'Included were 214')
classes=list(map(int,re.search(r'(\d+) SSP cases, (\d+) AD cases, (\d+) HP cases and (\d+) polyp-free controls',ds).groups()))
assert 'case-control study' in ds and sum(classes)==6404
flow=txtp(d,'12,585 candidates')
assert all(t in flow for t in ['7,621 participants','7,396 were diagnosed','6,404 eligible participants','completed a telephone interview'])
assert 'Pooled prevalence of sessile serrated lesion in screening population' in page('meta-fig.pdf',7)
with fitz.open(C/'meta-fig.pdf') as doc:
    im=doc.extract_image(29)
    assert 29 in [e[0] for e in doc[6].get_images()] and (im['width'],im['height'])==(1334,772)
    figure_sha=sha256(im['image']).hexdigest()
# Values below are human-read from the hashed forest plot and checked against textual source rows.
forest={'Davenport':[214,6404],'Cao':[11,28981],'Liu':[70,38981]}
cao_p=txtp(cao,'between January 2010 and December 2014')
assert 'consecutive symptomatic patients' in cao_p and 'Tianjin Medical University General Hospital' in cao_p
cao_n=txtp(cao,'A total of 28,981 symptomatic patients')
assert all(s in cao_n for s in ['11/153','149 individuals','153 serrated polyps','53.2','49.5%'])
l=abstract('29542866')
liu_a=E.parse(str(C/'tianjin-pubmed.xml')).xpath('//PubmedArticle[MedlineCitation/PMID="29542866"]//Affiliation/text()')
assert any('Tianjin Medical University General Hospital' in a for a in liu_a)
assert all(s in l for s in ['January 2010 and March 2016','consecutive symptomatic patients and healthy individuals','71 sessile','38 981'])
hk=abstract('33617148')
assert all(s in hk for s in ['6011 subjects','85 subjects','82 subjects','3226 controls'])
assert row(yao,tableid,'Rashid')[3]=='6011'
assert '2097 colonoscopies' in txtp(lall,'From 2097')
assert row(yao,tableid,'Vidit')[3]=='2091'
lsex=row(lall,'Tab3','Male')
assert lsex[1].startswith('1120 (53.4%)')
assert 'n= 288' in txt(lall.xpath('.//*[@id="Tab3"]')[0])
o={
    'source_urls':F, 'meta_figure_PDF_page':7,'meta_figure_native_xref':29,
    'meta_figure_native_wh': [1334,772],'meta_figure_native_SHA256':figure_sha,
    'meta_PDF_SHA256':sha256((C/'meta-fig.pdf').read_bytes()).hexdigest(),
    'yao_current_PDF_SHA256':sha256((C/'yao-updated.pdf').read_bytes()).hexdigest(),
    'yao_corrected_pdf_table6_page':yp,'yao_JATS_citations':refs,
    'yao_current_PDF_reference_links_page9':pdf_refs,
    'davenport_own_doi':d_doi,'davenport_own_design':'colonoscopy-based case-control',
    'davenport_analytic_SSL_AD_HP_no_polyp':classes,
    'davenport_ascertained_candidates_consented_eligible_analytic':[12585,7621,7396,6404],
    'davenport_pct_analytic_only':round(classes[0]*100/sum(classes),8),
    'davenport_unreturned_eligible_extreme_bound_if_needed_descriptive':
       [round(214*100/7396,8),round((214+7396-6404)*100/7396,8)],
    'shiu_davenport_Table1_design':d_meta[3],'forest_pairs_as_read':forest,
    'tianjin_cao_original_N_lesions_SSLlesions':[28981,153,11],
    'tianjin_Liu_original_N_SSLlesions':[38981,71],
    'tianjin_same_institution_recruitment_windows':['2010-01 through 2014-12','2010-01 through 2016-03'],
    'hong_kong_parent_N_SSL':[6011,85],'hong_kong_nested_N_SSL':[82+3226,82],
    'hong_kong_parent_pct':round(85*100/6011,8),
    'hong_kong_nested_unweighted_composition_pct':round(82*100/(82+3226),8),
    'australia_full_analysable_and_Yao_tabulated_n':[2097,2088,2091]
}
print(json.dumps(o,indent=2,sort_keys=True,ensure_ascii=False))
