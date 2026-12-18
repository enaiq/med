#!/usr/bin/env python3
"""Recompute original Han et al. article's displayed figure counts and survival-table arithmetic; audit probe identity without distributing probe sequences."""
import argparse,hashlib,json,math,pathlib,re,tarfile,io,gzip,urllib.request,urllib.parse,concurrent.futures,xml.etree.ElementTree as ET
import fitz, rdata, openpyxl
sources={
 'article.pdf':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/PMC9648392.1.pdf',
 'article.xml':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/PMC9648392.1.xml',
 'platform.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',
 'series.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22377&targ=self&form=text&view=quick',
 'array.tar.gz':'https://bioconductor.org/packages/release/data/annotation/src/contrib/hgu133plus2probe_2.18.0.tar.gz',
 'reference.fa':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NR_040047.1&rettype=fasta&retmode=text',
 'primer-table.xlsx':'https://pmc-oa-opendata.s3.amazonaws.com/PMC9648392.1/CAC2-42-1141-s002.xlsx',
 'kmplot.html':'https://kmplot.com/analysis/index.php?p=service&cancer=gastric'}
def sugg(q):return 'https://kmplot.com/kmplot_commons/php/src/service/searchSuggestion/index.php?'+urllib.parse.urlencode(dict(version='academic',cancer='gastric',dev=0,term=q))
sources['kmplot-gene.json']=sugg('SDCBP2-AS1');sources['kmplot-control.json']=sugg('CENPF')
ap=argparse.ArgumentParser();ap.add_argument('--data',type=pathlib.Path,help='Existing directory; filenames are the keys in sources. Missing inputs are downloaded.');o=ap.parse_args()
def get(k):
 if o.data and (o.data/k).exists():return (o.data/k).read_bytes()
 return urllib.request.urlopen(urllib.request.Request(sources[k],headers={'User-Agent':'Med public evidence verification'}),timeout=45).read()
with concurrent.futures.ThreadPoolExecutor(6) as e:data=dict(zip(sources,e.map(get,sources)))
pdf=fitz.open(stream=data['article.pdf'],filetype='pdf')
page9=' '.join(pdf[8].get_text().split());page10=' '.join(pdf[9].get_text().split())
assert '198 patients' in page9 and '132 patients' in page9 and 'GSE22377 (n = 43)' in page9
assert '1.172 0.416–1.785 0.046' in page10
root=ET.fromstring(data['article.xml'])
def t(el):return ' '.join(''.join(el.itertext()).split()) if el is not None else ''
section=next(g for g in root.findall('.//body//sec') if g.findtext('title')=='Clinical samples')
n=int(re.search(r'A total of (\d+) GC tumor tissues',t(section))[1])
z=[r for r in root.findall('.//table-wrap') if 'overall survival prognostic parameters' in t(r.find('caption'))][0]
rows={t(r.find('td')):[t(x) for x in r.findall('td')] for r in z.findall('.//tbody/tr')}
def calc(s,p,lo,hi):
 mu=math.log(s);delta=(math.log(hi)-math.log(lo))/(2*1.95996398454); zp=1.99539331017 # two-sided 0.046
 return {'point':s,'reported_p':p,'bounds':[lo,hi],'log_wald_CI_center':math.sqrt(lo*hi),'p_using_interval_width_centered_at_point':math.erfc(abs(mu/delta)/math.sqrt(2)),'Wald_CI_from_point_and_p':[math.exp(mu-1.95996398454*abs(mu)/zp),math.exp(mu+1.95996398454*abs(mu)/zp)] if p==.046 else None}
mol=calc(1.172,.046,.416,1.785)
# GEO annotation gives four near-name hits, which are verified against a known accession rather than treated as equivalent.
series=data['series.txt'].decode();geo={a for a in re.findall(r'^!Series_sample_id = (GSM\d+)\s*$',series,re.M)};platform=re.findall(r'^!Series_platform_id = (GPL\d+)',series,re.M); assert len(geo)==43 and platform==['GPL570']
lk={}
for L in gzip.decompress(data['platform.gz']).decode().splitlines():
 row=L.split('\t')
 if len(row)>10 and row[2]=='SDCBP2-AS1' and row[3]=='100507495':lk[row[0]]=row[9]
rd=tarfile.open(fileobj=io.BytesIO(data['array.tar.gz']),mode='r:gz');af=rd.extractfile('hgu133plus2probe/data/hgu133plus2probe.rda'); probes=next(iter(rdata.read_rda(io.BytesIO(af.read())).values())); s=''.join(data['reference.fa'].decode().splitlines()[1:]).upper(); sr=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
assert set(lk)=={'233530_at','236520_at','236669_at','239248_at'}
mapping={}
for k in sorted(lk):
 vals=list(probes.loc[probes['Probe.Set.Name']==k,'sequence']); assert len(vals)==11 and all(len(x)==25 for x in vals)
 mapping[k]={'annotation_accession':lk[k],'probes':len(vals),'exact_in_reference':sum(x in s for x in vals),'exact_in_reverse_complement':sum(x in sr for x in vals)}
ss=openpyxl.load_workbook(io.BytesIO(data['primer-table.xlsx']),read_only=True,data_only=True)['Table S1']
def seqrow(k):
 row=next(ss.iter_rows(min_row=k,max_row=k,values_only=True));return re.search(r'([ACGT]{15,})',str(row[2]))[1]
fwd,rev=seqrow(8),seqrow(9);rc=rev.translate(str.maketrans('ACGT','TGCA'))[::-1]
x,y=s.find(fwd),s.find(rc);assert x==107 and y==425 and y+len(rc)-x==338
step=data['kmplot.html'].decode();assert 'FP: First Progression' in step and 'GSE22377' in step
raw=json.loads(data['kmplot-gene.json']);ctl=json.loads(data['kmplot-control.json']);assert [(x['value'],x['genesymbol']) for x in raw]==[('239248_at','SDCBP2-AS1')] and len(ctl)>0
output={'accessed_utc':'2026-12-18','figure1_pdf_page_9':{'A_RTqPCR_patients':198,'B_paired_patients':132,'C_clinical_survival_patients':132,'D_GEO_patients':len(geo)},'clinical_methods_patients':n,'table2_pdf_page_10':{'stage':mol,'prognostic_target':{'HR':.547,'CI':[.318,.944],'P':.030}},'GSE22377_accession':{'sample_count':len(geo),'platform':platform,'minimum_and_maximum_GSM':[min(geo),max(geo)]},'public_probe_mapping':mapping,'published_qpcr_reference_control':{'forward_start_0_based':x,'reverse_complement_start_0_based':y,'product_bp':y+len(rc)-x},'kmplot_2026_lookup':{'SDCBP2-AS1':raw,'positive_UI_control':ctl,'FP':'First Progression'},'inputs':{k:{'url':v,'sha256':hashlib.sha256(data[k]).hexdigest()} for k,v in sources.items()}}
print(json.dumps(output,indent=2,ensure_ascii=False))
