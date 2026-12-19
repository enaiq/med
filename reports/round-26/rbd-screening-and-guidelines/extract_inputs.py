#!/usr/bin/env python3
"""Read the published clinical tables and numeric text anchors, emitting aggregates."""
from pathlib import Path
import json
import re
import sys
from xml.etree import ElementTree as ET

def txt(a):
    return ' '.join(''.join(a.itertext()).split())

def tab(r,label):
    for w in r.findall('.//table-wrap'):
        if w.findtext('label')==label:
            return [[txt(x) for x in row] for row in w.findall('.//tr')]
    raise KeyError(label)

def get(root):
    A=ET.parse(root/'PMC4043389.1.xml')
    row=next(txt(p) for p in A.findall('.//body//p') if 'Of the 241 RBD patients' in txt(p))
    m=re.search(r'Of the (\d+) RBD patients.+?(\d+) screened positive.+?(\d+) of (\d+) controls',row)
    n,tp,tn,nn=map(int,m.groups())
    M=ET.parse(root/'PMC4970245.1.xml')
    row=next(txt(p) for p in M.findall('.//body//p') if '10 out of 18 non-RBD' in txt(p))
    m=re.search(r'In (\d+) RBD patients, (\d+) answered.+?(\d+) out of (\d+) non-RBD',row)
    nm,tpm,tnm,nnm=map(int,m.groups())
    row=next(txt(p) for p in M.findall('.//body//p') if '1521 of 31202' in txt(p))
    q,nq=map(int,re.search(r'(\d+) of (\d+) participants',row).groups())
    R=ET.parse(root/'PMC5980959.1.xml')
    risk=ET.parse(root/'PMC11704329.1.xml')
    male=next(x[1:3] for x in tab(risk,'Table 1') if x[0]=='Male')
    rows=[txt(p) for p in risk.findall('.//body//p')]
    b=next(x for x in rows if '104 (73.76%)' in x)
    men,men_pct=re.search(r'(\d+) \(([\d.]+)%\) of the patients were male',b).groups()
    c=next(x for x in rows if 'During follow-up, 36 (25.53%)' in x)
    d=next(x for x in rows if 'A greater risk of developing' in x)
    return {
        'postuma2012_RBD1Q_counts':[tp,n-tp,nn-tn,tn],
        'ma2016_RBD1Q_C_counts':[tpm,nm-tpm,nnm-tnm,tnm],
        'ma2016_community_screen_raw_count':[q,nq],
        '2018_frontiers_table1_chang_rows':[x for x in tab(R,'Table 1')
          if x[0] in ('RBDQ-HK','RBDQ-Beijing***') and x[1]=='118'],
        'yuan2025_printed_male_by_group':male,
        'yuan2025_total_male':[int(men),men_pct],
        'yuan2025_conversion_by_type':[int(i) for i in re.search(
          r'PD in (\d+) patients.+?dementia in (\d+) patients.+?MSA in (\d+) patients',c).groups()],
        'yuan2025_family_history_aHR':list(re.search(
          r'adjusted HR = ([\d.]+), 95% confidence interval \[CI\] = ([\d.]+)–([\d.]+), p = ([\d.]+)',d).groups())
    }

if __name__=='__main__':
    print(json.dumps(get(Path(sys.argv[1] if len(sys.argv)>1 else '..')),ensure_ascii=False,indent=2,sort_keys=True))
