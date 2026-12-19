#!/usr/bin/env python3
"""Cross-check publication aggregates against raw JATS, HTML, and PDF snapshots."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import run
from xml.etree import ElementTree as E
from lxml import html

ap=ArgumentParser()
ap.add_argument('--source-dir', required=True, type=Path)
raw=ap.parse_args().source_dir
base=Path(__file__).resolve().parent
inp=json.loads((base/'inputs.json').read_text())
sources=json.loads((base/'sources.json').read_text())
out={'snapshot_hashes_match':{}}
for r in sources['captured_sources']:
    out['snapshot_hashes_match'][r['file']]=sha256((raw/r['file']).read_bytes()).hexdigest()==r['sha256']


def norm(s):
    return ' '.join(s.split())


def string(t):
    return norm(''.join(t.itertext()))


def xml(p):
    return E.parse(raw/p).getroot()


def pdf(p,page):
    return run(['pdftotext','-f',str(page),'-l',str(page),'-layout',str(raw/p),'-'],capture_output=True,text=True,check=True).stdout


def tables(tree):
    return [[norm(t.text_content()) for t in r.xpath('./td|./th')] for r in tree.xpath('//tr')]


def jats_table(root,name):
    return [[string(c) for c in r] for r in root.find(f'.//table-wrap[@id="{name}"]').findall('.//tr')]


def jats_find(rows,key):
    return next(r for r in rows if r and r[0].startswith(key))


g=inp['gomes_2019']
pub='gomes-scielo.pdf'
page5=pdf(pub,5)
page6=pdf(pub,6)
page7=pdf(pub,7)
for name,title,p in [('executive','Executive functioning',page5),('total','Total',page6)]:
    a=norm(p).split(title+' SHAM ',1)[1]
    v=g['rows_literal'][name]
    t=g['table2_p_time_group_interaction'][name]
    assert a.startswith(' '.join(v[0]+t+['Active']+v[1]))
assert '0.001 0.579 0.742' in norm(page6)
assert '0.751 0.578 0.751' in norm(page7)
assert '20 males and 38 females' in norm(pdf(pub,3)) or '20 males and 38 females' in norm(pdf(pub,2))
assert '20 (69.0) 22 (75.9)' in norm(pdf(pub,4))
j=xml('gomes.xml')
jt=jats_table(j,'t2')
for name,title in [('executive','Executive functioning'),('total','Total')]:
    i=next(i for i,r in enumerate(jt) if r and r[0]==title)
    v=g['rows_literal'][name]
    left=jt[i]
    right=jt[i+1]
    assert [left[2],left[3],left[5],left[6]]==v[0]
    assert [right[1],right[2],right[4],right[5]]==v[1]
    assert left[-3:]==g['table2_p_time_group_interaction'][name]
out['gomes_two_rows_actual_PDF_and_JATS']=True
out['gomes_global_cognitive_scales_and_sex_PDF']=True

c='cn-consensus-2023.pdf'
p6=pdf(c,6)
assert re.search(r'aMCI.*?2019 年 Gome\s*\n\s*s RCT\s+58\s+总体认知\s+治\s*疗\s*结\s*束\s*有\s*效',p6,flags=re.S)
assert re.search(r'等\s*\[35\]',p6)
refs=run(['pdftotext','-f','7','-l','8','-raw',str(raw/c),'-'],capture_output=True,text=True,check=True).stdout
assert '[35]GomesMA,AkibaHT' in ''.join(refs.split())
out['china_consensus_2023_table2_ref_35_and_global_cognition']=True

proto=xml('luprotocol.xml')
pp=[string(e) for e in proto.findall('.//p')]
assert any('14005036' in p for p in pp)
assert any('primary outcome' in p.lower() and 'ADAS-Cog' in p and 'n-back' in p for p in pp)
assert any('51 subjects' in p and '25 %' in p and '64 participants per arm' in p for p in pp)
lu=xml('lu.xml')
lp=[string(e) for e in lu.findall('.//p')]
li=inp['lu_2019']
assert any('14005036' in p for p in lp)
assert any('69 cases' in p and '64 cases' in p and '68 cases' in p and 'eight cases' in p and p.count('10 cases')==2 for p in lp)
assert any('the primary outcome' in p and 'enhanced the delayed recall' in p for p in lp)
assert any('no statistically significant differences were observed through the study period' in p and 'ADAS' in p for p in lp)
assert any('no group differences at postintervention assessments' in p and 'N‐back' in p for p in lp)
assert any('2.1 point' in p and '1.4 point' in p and '1.2 point' in p for p in lp)
assert any('three cases had skin lesions' in p and '2/69' in p and '1/68' in p for p in lp)
fig2=lu.find('.//fig[@id="acn350823-fig-0002"]')
assert 'and delayed recall' in string(fig2.find('caption'))
assert 'mean reaction time' in string(fig2.find('caption'))
t1=jats_table(lu,'acn350823-tbl-0001')
t2=jats_table(lu,'acn350823-tbl-0002')
assert [int(re.findall('[0-9]+',s)[-1]) for s in t1[0][1:4]]==li['assigned']
assert [list(map(int,x.split('/'))) for x in jats_find(t1,'Sex (F/M)')[1:4]]==li['table_1_female_male']
for lab,k in [('ADAS','primary_ADAS_Cog_means'),('Reaction time','primary_reaction_time_means')]:
    get=lambda d:[float(v.split('±')[0]) for v in d]
    assert get(jats_find(t1,lab)[1:4])==li[k][0]
    v=get(jats_find(t2,lab)[1:10])
    assert [v[i:i+3] for i in range(0,9,3)]==li[k][1:]
assert t2.index(['Primary outcomes']) < t2.index(jats_find(t2,'Reaction time')) < t2.index(['Secondary outcomes']) < t2.index(jats_find(t2,'Delayed recall'))
out['lu_trial_protocol_and_primary_report_outcome_hierarchy']=True
out['lu_main_table1_table2_dropout_and_figure_caption']=True

x=html.fromstring((raw/'xiao2022.html').read_bytes())
xt=tables(x)
xr=next(r for r in xt if len(r)==15 and r[0]=='lu2019')
assert xr[5]=='21/4217/36' and xr[7]=='WMT+阳极tDCSWMT+假tDCS' and xr[-1]=='28'
yr=next(r for r in xt if len(r)==15 and r[0]=='Gomes2019')
assert yr[5]=='9/207/22'
m=jats_find([r for r in xt if len(r)==9],'MCI')
assert m==['MCI','11','317/314','0.80(0.28,1.31)','0.002','89%','胡荣亮2016、胡荣亮2020、Stonsaovapak2020','0.03','0%']
assert any(r[:4]==['AD','9','164/158','0.79(0.53,1.04)'] for r in xt)
xp=norm(x.text_content())
assert re.search(r'SMD=0\.20\s*,?\s*95%CI=\s*\[0\.02,0\.37\]',xp)
assert any(r[0]=='[31]' and '10.1002/acn3.50823' in r[1] for r in xt if len(r)>=2)
out['xiao_china_meta_table1_exact_arms_and_dropout_and_MCI_table2']=True

h=html.fromstring((raw/'heptdcs.html').read_bytes())
hr={r[0]:r[1] for r in tables(h) if len(r)==2 and re.fullmatch(r'\[\d+\]',r[0])}
assert all(int(k.strip('[]'))<=80 for k in hr) and '[80]' in hr
for name,n,wrong,written,data in inp['consensus_2025_numbering']['records']:
    assert hr[f'[{wrong}]'].startswith(name) and data in hr[f'[{wrong}]']
    assert hr[f'[{n}]'].startswith(written)
assert '经颅直流电刺激脑卒中康复临床应用专家共识组' in hr['[5]']
assert 'Chinese Expert Consensus Group' in hr['[6]']
assert '289-294' in hr['[5]'] and '289-294' in hr['[6]']
out['2025_HEP_table_references_version_and_bilingual_split']=True
print(json.dumps(out,indent=2,ensure_ascii=False))
