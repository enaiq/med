#!/usr/bin/env python3
"""Read versioned public full text or a local directory of the same four XML files. No third-party packages."""
import argparse, concurrent.futures, hashlib, json, re
import xml.etree.ElementTree as ET
from pathlib import Path
from urllib.request import Request, urlopen

SOURCES = {
    'formaldehyde_2022': ('PMC8873387','2e95090b606f10b0c7a3623ec9fa9f62fb705bb0fc8c790f85fd086553692c2d'),
    'formic_2022': ('PMC9747776','dd96d64829e2fd4ac09738b01ddf5108c307578335fa9399a144be5b7e3e9eab'),
    'consensus_2024': ('PMC10836380','232bc4adee8d89c6a78c10d785f949b4cf7d2104181f79e5b520b4a83e14a312'),
    'report_2025': ('PMC12336476','28110bf0e7f4df38c3994ef7ade6fbb291a0c5c6d09650518f0ccf646630180c'),
}
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--directory',type=Path,help='Read PMC-ID.1.xml files offline')
args=parser.parse_args()
def text(x): return ' '.join(''.join(x.itertext()).split())
def load(key):
    pm, expected=SOURCES[key]; name=pm+'.1.xml'; url='https://pmc-oa-opendata.s3.amazonaws.com/'+pm+'.1/'+name
    if args.directory: blob=(args.directory/name).read_bytes()
    else:
        with urlopen(Request(url,headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=45) as r: blob=r.read()
    digest=hashlib.sha256(blob).hexdigest()
    if digest!=expected: raise ValueError('Source version changed: '+url+' SHA-256 '+digest)
    root=ET.fromstring(blob)
    return key,root,{'pmcid':pm,'doi':root.findtext(".//article-meta/article-id[@pub-id-type='doi']"),'bytes':len(blob),'sha256':digest,'url':url}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool: fetched=list(pool.map(load,SOURCES))
docs={k:r for k,r,_ in fetched}; meta={k:m for k,_,m in fetched}
def byid(root,tag,id_):
    v=root.find(".//"+tag+"[@id='"+id_+"']")
    if v is None: raise ValueError((tag,id_))
    return v
def references(x):
    # Some JATS xrefs link the first ID but print two numbers, e.g. <xref rid=R75>75 76</xref>.
    return list(dict.fromkeys('R'+n for r in x.iter('xref') if r.get('ref-type')=='bibr' for n in re.findall(r'\d+',text(r))))
def h(t):
    return t.replace('−','-').replace('–','-').strip()
primary=docs['formic_2022']; consensus=docs['consensus_2024']; report=docs['report_2025']
f3=byid(primary,'sec','S3.SS3'); pet=text(f3)
def units(pattern,s):
    m=re.search(pattern,s); assert m,('unmatched',pattern); return [int(n) for n in m.groups()]
groups=['NC','SCD','CINM','MCI','AD']
rows={}
for name,expr in [('negative',r'Aβ− group included (.*?)\.'),('positive',r'Aβ\+ group had (.*?)\.')]:
    chunk=re.search(expr,pet).group(1)
    counts=[int(num) for num in re.findall(r'\b\d+\b',chunk)]; assert len(counts)==5
    rows[name]=dict(zip(groups,counts))
assert sum(sum(v.values()) for v in rows.values())==245
ptext=[text(p) for p in primary.findall(".//body//p")]
five=next(t for t in ptext if '574 subjects were divided' in t)
enrolled=dict(zip(groups,map(int,re.findall(r'\(n = (\d+)\)',five)[:5]))); assert sum(enrolled.values())==574
assert 'not significantly different' in pet and 'Urinary formic acid' in pet
fig4=text(byid(primary,'fig','F4'))
assert 'normal cognitive (NC) and Alzheimer' in fig4
roc=re.search(r'Urinary formic acid: AUC = ([\d.]+),.*?standard >([\d.]+), sensitivity: ([\d.]+)%, specificity: ([\d.]+)%',fig4)
assert roc
fig5=text(byid(primary,'fig','F5')); f5n=units(r'NC: n = (\d+); AD: n = (\d+)',fig5)
tbl=byid(primary,'table-wrap','T3'); trows=[[h(text(c)) for c in row] for row in tbl.iter('tr')]
n326=next(int(re.search(r'in (\d+) participants',p).group(1)) for p in ptext if 'we analyzed their correlation in ' in p)
pvals=dict(zip(trows[0][2:],map(float,trows[2][2:]))); assert len(pvals)==7 and min(pvals.values())>.05
assert 'formic acid' not in ' '.join(text(p).lower() for p in docs['formaldehyde_2022'].findall('.//body//p'))
u=byid(consensus,'sec','s3-2-2'); rec=byid(consensus,'sec','s3-2-4'); yearly=byid(report,'sec','s2-10-7')
assert 'normal controls from AD' in text(u) and 'Urinary formic acid, GABR' in text(rec) and 'class IIIb, level B' in text(rec)
assert 'in early AD screening' in text(yearly) and '0.797' in text(yearly)
def cited(root,rid):
    r=byid(root,'ref',rid); obj=r.find(".//pub-id[@pub-id-type='doi']")
    return text(obj) if obj is not None else None
refs={s:cited(consensus,s) for s in references(u)}
assert 'R75' in refs and 'R76' in refs and refs['R76']==meta['formic_2022']['doi']
assert 'R40' in references(yearly) and cited(report,'R40')==meta['formic_2022']['doi']
print(json.dumps({
    'sources':meta,'clinical_groups_enrolled':enrolled,
    'PET_by_baseline_diagnosis':rows,'PET_total':sum(sum(x.values()) for x in rows.values()),
    'PET_comparison':'Within each of five clinical groups, no significant formic-acid difference by amyloid status is reported. Figure 3A; Results S3.SS3.',
    'plasma_correlation_n':n326,'plasma_pvalues_formic_acid_table3':pvals,
    'primary_figure4':{'endpoint':'NC versus clinically diagnosed AD','AUC':float(roc[1]),'threshold_greater_than':float(roc[2]),'sensitivity_percent':float(roc[3]),'specificity_percent':float(roc[4])},
    'primary_figure5_multimarker_subset':dict(zip(['NC','AD'],f5n)),
    'consensus_urine_section_citations':refs,
    'consensus_urine_recommendation':{'section_id':'s3-2-4','target':'cerebral amyloid deposition','evidence_class':'IIIb','recommendation_level':'B'},
    'annual_report_reuse':{'section_id':'s2-10-7','reference_40':cited(report,'R40'),'context':'early AD screening'},
},indent=2,ensure_ascii=False))
