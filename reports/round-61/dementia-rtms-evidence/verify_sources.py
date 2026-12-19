#!/usr/bin/env python3
"""Read publisher captures and independently check the aggregate transcription.

Requires Python standard library and Poppler pdftotext (and pdfimages for the
manual figure check). Optional exact SHA-256 comparison is reported alongside
text checks so later publisher wrappers need not be bit-identical.
"""
import argparse
from html.parser import HTMLParser
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import check_output
from xml.etree import ElementTree as ET

parser=argparse.ArgumentParser()
parser.add_argument('--source-dir',required=True,type=Path)
base=parser.parse_args().source_dir
path=Path(__file__).resolve().parent
inputs=json.loads((path/'inputs.json').read_text())
manifest=json.loads((path/'sources.json').read_text())
out={'snapshot_hashes_match':{}}
for r in manifest['sources']:
    f=base/r['filename']
    out['snapshot_hashes_match'][r['filename']]=sha256(f.read_bytes()).hexdigest()==r['sha256']


def pdf(filename,page):
    return check_output(['pdftotext','-f',str(page),'-l',str(page),'-layout',str(base/filename),'-'],text=True)


def norm(s):
    return ' '.join(s.split())


def nums(s):
    return [float(x) for x in re.findall(r'[-+]?[0-9]+(?:\.[0-9]+)?',s)]


def table(root,id):
    e=root.find('.//table-wrap[@id="'+id+'"]')
    return [[norm(''.join(x.itertext())) for x in tr] for tr in e.findall('.//tr')]


def find(rows,label):
    return next(row for row in rows if row[0].startswith(label))


tao=inputs['tao_2022_table2']
p2=pdf('tao.pdf',2)
p3=pdf('tao.pdf',3)
p5=pdf('tao.pdf',5)
assert 'Table 2.' in p5 and 'Total Aβ' in p5
for arm, rows in tao['rows_each_mean_and_SD_of_Aβ40_Aβ42_total'].items():
    t=re.findall(r'\b'+arm+r' \((\d+)\)\s+([^\n]+)',p5,flags=re.I)
    assert len(t)==5 and all(int(n)==tao['n_each_arm'] for n,_ in t)
    for col in range(3):
        vec=nums(t[col+1][1])
        assert len(vec)==10
        assert [vec[i:i+2] for i in range(0,10,2)]==[v[col+1] for v in rows]
assert '2.6' in p2 and '42' in p2 and 'p75ECD' in p2
assert 'cog score was significantly lower in the rTMS group at' in p3
assert 'improvement in MoCA, MMSE and MBI scores relative to' in p3
out['tao_table2_six_complete_rows']=True
out['tao_result_scale_signs_in_text']=True

c7=pdf('consensus2025.pdf',7)
c15=pdf('consensus2025.pdf',15)
assert re.search(r'共识意见\s*6',c7)
assert '显著提高' in c7 and 'ADAS-' in c7 and 'Cog）的临床评分 [59]' in c7
assert re.search(r'\[59\]\s*Tao Y, Lei B, Zhu Y',c15)
out['consensus_59_and_score_direction']=True

l=ET.parse(base/'long.xml').getroot()
lp=[norm(''.join(p.itertext())) for p in l.findall('.//p')]
li=inputs['koch_2025']
t1=table(l,'Tab1')
t3=table(l,'Tab3')
t4=table(l,'Tab4')
assert [int(nums(x)[-1]) for x in t1[0][1:3]]==li['randomized']
assert [nums(x)[0] for x in find(t1,'Age, mean')[1:3]]==li['table1_age_mean']
assert [nums(x) for x in find(t1,'MMSE raw score')[1:3]]==li['table1_MMSE_mean_SD']
cohort=next(p for p in lp if 'accepted to extend treatment duration' in p)
assert str(li['prior_trial_retained_allocation'])+' patients accepted' in cohort
assert str(li['newly_randomized'])+' underwent randomization' in cohort
assert 'NCT03778151' in cohort and 'kept on the same arm' in cohort
assert any('32 (68%) completed' in p for p in lp)
for name,value in li['table3_change_magnitude'].items():
    cells=find(t3,name.replace('_','-'))[1:3]
    assert [abs(float(s)) for s in cells]==value[:2]
    assert any(name.replace('_','-')+' score as compared to sham of '+str(value[3])+'%' in p for p in lp)
assert len(t4)-1==len(li['table4_NPI_subitems_t_p_mean_difference_SE_d'])
for original,frozen in zip(t4[1:],li['table4_NPI_subitems_t_p_mean_difference_SE_d']):
    names={'hallucinations':'allucinations','euphoria':'euphory','disinhibition':'disnihibition','aberrant_motor':'aberrant motor'}
    assert original[0]==names.get(frozen[0],frozen[0])
    assert [float(x.rstrip('*')) for x in original[1:]]==frozen[1:]
assert any('independent t-test between the W52-W0 score differences' in p for p in lp)
out['koch_52week_original_tables_1_3_4']=True
out['koch_52week_original_cohort_and_discussion']=True

s=ET.parse(base/'short.xml').getroot()
si=inputs['koch_2022']
sr=table(s,'awac285-T1')
assert [int(nums(x)[-1]) for x in sr[0][1:3]]==si['table1_n_per_arm']
assert [nums(x)[0] for x in find(sr,'Age, mean')[1:3]]==si['table1_age_mean']
assert [nums(x) for x in find(sr,'MMSE raw score')[1:3]]==si['table1_MMSE_mean_SD']
for label,counts,pcts in [('APOE e4',si['APOE_e4_carrier_count'],si['APOE_e4_carrier_printed_pct']),
                           ('Sex, female',si['female_count'],si['female_pct'])]:
    assert [nums(x) for x in find(sr,label)[1:3]]==list(map(list,zip(counts,pcts)))
out['koch_24week_table1']=True


class Rows(HTMLParser):
    def __init__(self,s):
        super().__init__(convert_charrefs=True)
        self.rows=[]
        self.row=None
        self.cell=None
        self.feed(s)
    def handle_starttag(self,name,_):
        if name=='tr':
            self.row=[]
        if name in ('th','td') and self.row is not None:
            self.cell=[]
    def handle_data(self,data):
        if self.cell is not None:
            self.cell.append(data)
    def handle_endtag(self,name):
        if name in ('th','td') and self.row is not None and self.cell is not None:
            self.row.append(norm(' '.join(self.cell)))
            self.cell=None
        if name=='tr' and self.row is not None:
            self.rows.append(self.row)
            self.row=None

nr=Rows((base/'nma.html').read_text()).rows
pdf5=pdf('nma.pdf',5)
pdf7=pdf('nma.pdf',7)
for registry in ('NCT05454540','NCT03778151','NCT04260724'):
    x=inputs['liu_2026_table1'][registry]
    row=next(r for r in nr if r and registry in r[0])
    assert row[0]==x[0]+' '+registry
    assert [int(v) for v in row[3:5]]==x[1]
    assert [nums(v) for v in row[7:9]]==x[2]
    assert [nums(v) for v in row[9:11]]==x[3]
    assert row[13].split(', ')==x[4]
    assert registry in pdf5
assert re.search(r'F[I1]:\s*ADAS-Cog;\s*F2:\s*MMSE',pdf7)
assert 'apathy, appetite disturbances, and euphoria.' in pdf('nma.pdf',14)
out['liu_2026_table1_three_rows_and_endpoint_key']=True
out['liu_2026_three_NPI_subitems_discussion']=True
j=ET.parse(base/'jung.xml').getroot()
ji=inputs['jung_2024']
jt=table(j,'zoi240340t1')
assert jt[0][1].startswith('Sham, mean (SD)')
assert jt[0][2].startswith('rTMS, mean (SD)')
assert [int(nums(s)[-1]) for s in jt[0][1:3]]==ji['completed_table1_n']
assert [nums(find(jt,'MMSE')[k]) for k in (1,4)]==ji['baseline_table1_MMSE_mean_SD']
jp=[norm(''.join(p.itertext())) for p in j.findall('.//p')]
phrase=str(ji['completed_all_pooled_age_mean_SD'][0])+' ('+str(ji['completed_all_pooled_age_mean_SD'][1])+')'
assert any(phrase in p and '18 in the rTMS group; 12 in the sham group' in p for p in jp)
out['jung_original_completion_order_MMSE_and_pooled_age']=True
print(json.dumps(out,ensure_ascii=False,indent=2))
