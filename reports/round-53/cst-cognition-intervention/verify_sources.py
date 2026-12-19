#!/usr/bin/env python3
"""Verify publication snapshots and selected original numeric/text anchors."""
from pathlib import Path
from urllib.request import Request,urlopen
import argparse, hashlib, json, re, subprocess
from xml.etree import ElementTree as ET

H=Path(__file__).resolve().parent
S=json.loads((H/'sources.json').read_text())
p=argparse.ArgumentParser()
p.add_argument('cache',type=Path)
p.add_argument('--download',action='store_true',help='download missing fixed files')
a=p.parse_args()
if a.download:a.cache.mkdir(parents=True,exist_ok=True)

def sha(d):return hashlib.sha256(d).hexdigest()
def strip(s):
    return ' '.join(s.replace('\u00ad','').replace('\u2060','').split())
def pdf(path,pages=None,opt="-layout"):
    cli=['pdftotext',opt]
    if pages:
        s,e=pages;cli.extend(['-f',str(s),'-l',str(e)])
    return subprocess.check_output(cli+[str(path),'-']).decode()
def check(hay,need):
    for c in need:
        assert re.search(c,hay,re.MULTILINE),c
files={};out={'source_hashes':{},'source_checks':{}}
for s in S['sources']:
    if 'sha256' not in s:continue
    f=a.cache/s['file']
    if a.download and not f.exists():
        with urlopen(Request(s['original'],headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as rr:f.write_bytes(rr.read())
    got=sha(f.read_bytes())
    assert got==s['sha256'],(s['id'],got,s['sha256'])
    files[s['id']]=f
    out['source_hashes'][s['id']]=got

x=strip(pdf(files['cn25_hospital'],(8,8),'-raw'))
check(x,[r'共识意见\s*8',r'236\s*例\s*AD\s*患\s*者',r'多奈哌齐',r'IADL\s*和生活质量'])
z=strip(pdf(files['cn25_hospital']))
check(z,[r'\[73\]\s*Orrell',r'\[74\]\s*Justo-Henriques',r'\[75\]\s*López'])
out['source_checks']['cn25_hospital']='PDF p.154, reference block: 236 AD and named drug; Orrell, Justo-Henriques, López references'
q=strip(pdf(files['cn26'],(4,4),'-raw'))
check(q,[r'1\s*h/次、\s*5\s*次/周、\s*持续\s*8\s*周',r'行\s*为症状［69］'])
q=strip(pdf(files['cn26'],(9,9)))
check(q,[r'［69］\s*MAPELLI'])
out['source_checks']['cn26']='PDF pp.90,95: eight-week regimen and printed [69] Mapelli'

pat=r'Assessed at 6 months\s+Assessed at 6 months\s+(?:at 6 months\s+)?\(n\s*=\s*(\d+)\)\s+\(n\s*=\s*(\d+)\)'
t=pdf(files['or14'],(3,3))
v=re.search(pat,strip(t))
assert v and list(map(int,v.groups()))==[106,106],(v.groups() if v else t[-1500:])
check(strip(t),[r'199\s*\(84% of 236;',r'Lost to follow-up\s*\(n\s*=\s*11\)'])
tc=strip(pdf(files['or14'],(4,5)))
check(tc,[r'38 \(31\)\s+35 \(31\)',r'42 \(34\)\s+34 \(30\)',r'35\.62 \(1\.43\)\s+33\.84 \(1\.53\)',r'17\.25 \(14\.63',r'14\.62 \(11\.81'])
out['source_checks']['or14']={'p456_fig_final':[106,106],'body_total':199,'table_ad_counts':[38,35],'table_achei_counts':[42,34]}
t=strip(pdf(files['or14_author'],(33,33)))
v=re.search(pat,t)
assert v and list(map(int,v.groups()))==[106,93],(v.groups() if v else t[-1000:])
out['source_checks']['or14_author']={'pdf_page_33_fig_final':[106,93]}
t=strip(pdf(files['sp03'],(3,4)))
check(t,[r'58 \(50%\); 4 or more points improvement: n.{0,3}34 \(30%\)',r'32 \(37%\); 4 or more points improvement: n.{0,3}11 \(13%\)',r'Rivastigmine, 6\^12 mg\s+4 \(3\^6\)\s+13 \(7\^11\)'])
out['source_checks']['sp03']='PDF Tables 2–3: own thresholds, and point 13 interval 7–11'
t=strip(pdf(files['hta'],(24,24)))
check(t,[r'NNT = 13',r'\(95% CI, 7 to 111\)',r'NNT = 4',r'\(95% CI, 3 to 6\)'])
out['source_checks']['hta']='PDF p.14 (file p.24) Table 5: 13 and 7 to 111; 4 and 3 to 6'
t=' '.join(s.text or '' for s in ET.parse(files['lo22']).getroot().findall('.//text'))
check(t,[r'4\.662.{0,95}0\.045',r'7\.106.{0,95}0\.016',r'5\.345.{0,95}0\.003'])
out['source_checks']['lo22']='NLM BioC abstract: all 3 F/statistical significance pairs'
q=ET.parse(files['prot10']).getroot()
t=strip(' '.join(''.join(x.itertext()) for x in q.findall('.//body//p')))
check(t,[r'primary outcome measures are cognition \(ADAS-Cog\) and quality of life \(QoL-AD\) at 24 weeks',r'sample is stratified to ensure that equal numbers of participants taking cholinesterase inhibitors'])
out['source_checks']['prot10']='XML primary outcomes and second-stage drug-stratification'
q=ET.parse(files['map13']).getroot()
t=strip(' '.join(''.join(x.itertext()) for x in q.findall('.//body//p')))
check(t,[r'F\(2, 24\) = 3\.267; p < 0\.05',r'F\(2, 24\) = 11\.57; p < 0\.001',r'F\(2, 24\) = 14\.06; p < 0\.001',r'F\(2, 24\) = 5\.95; p < 0\.005'])
out['source_checks']['map13']='Publisher article XML: CDR, MMSE, ENB2, Behave-AD'
q=json.loads(files['jh23_epmc'].read_text())['resultList']['result'][0]
assert q['doi']=='10.1080/13825585.2021.2023458'
t=q['abstractText']
check(t,[r'59 older adults',r'IADL|instrumental activities of daily living',r'significant effect of the intervention on MMSE, MoCA, GDS-15'])
out['source_checks']['jh23_epmc']='Europe PMC core original abstract: 59 and reported significant outcomes'
j=json.loads(files['jhreg'].read_text())['protocolSection']
assert j['identificationModule']['nctId']=='NCT04417751' and j['designModule']['enrollmentInfo']['count']==59
assert len(j['outcomesModule']['primaryOutcomes'])==6 and len(j['outcomesModule']['secondaryOutcomes'])==9
assert j['statusModule']['studyFirstPostDateStruct']['date']=='2020-06-05'
out['source_checks']['jhreg']='Registry: N=59; six MMSE/MoCA primary timing entries; nine secondary timing entries'
t=strip(pdf(files['jh25'],opt='-raw'))
check(t,[r'3 participants\s*\(17\.2%\)',r'results of a subsample of a Randomized Controlled Trial',r'30 participants were allocated',r'QoL-AD scores, ANOVA revealed no significant Group',r'2\.83, p.{0,5}0\.066'])
out['source_checks']['jh25']='Publisher PDF: linked subsample, control loss and life quality interaction'
t=strip(pdf(files['hk18']))
check(t,[r'14 \(53.8%\) and 6 \(23.1%\)',r'estimated NNT of 6 and 9\.9',r'calculation was based on control data from a previous study'])
out['source_checks']['hk18']='UCL author manuscript: original ratios, NNTs and historic control disclosure'
print(json.dumps(out,indent=2,ensure_ascii=False))
