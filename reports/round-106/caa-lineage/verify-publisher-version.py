#!/usr/bin/env python3
"""Audit the version-of-record PDF and two aggregate Supporting Information tables."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile
from lxml import etree as E

p=argparse.ArgumentParser()
p.add_argument('--pdf',type=Path,required=True)
p.add_argument('--support',type=Path,required=True)
a=p.parse_args()
def page(i):
    return subprocess.check_output(['pdftotext','-f',str(i),'-l',str(i),'-layout',
        str(a.pdf),'-']).decode()
loc={4:['78 of 330 (24%)','78 of 483 (16%) had both'],
     5:['70 (14.3)','265 (54.7)','146 (30.0)'],
     6:['The distribution of CAA and AD'],
     7:['225 (88.6)','63 (78.8)','65 (67.0)','14 (17.5)','29 (29.9)'],
     8:['78 cases of subjects with CAA and without AD']}
for i,terms in loc.items():
    assert all(z in page(i) for z in terms),(i,terms)
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
with ZipFile(a.support) as f:
    src=E.fromstring(f.read('word/document.xml'))
def val(c):
    return '\n'.join(''.join(z.xpath('.//w:t/text()',namespaces=ns))
                      for z in c.xpath('./w:p',namespaces=ns)).strip()
def words(i):
    return [[val(c) for c in r.xpath('./w:tc',namespaces=ns)]
            for r in src.xpath('//w:body/w:tbl',namespaces=ns)[i-1].xpath('./w:tr',namespaces=ns)]
def numbers(s):
    return list(map(int,re.findall(r'(?m)^\s*(\d+)\s*\(',s)))
def take(tab,tag):
    return next(r for r in tab if r[0].split('\n')[0]==tag)
def cols(rs):
    return [sum(c) for c in zip(*rs)]
def stage_cols(r):
    assert len(r)==5
    return list(map(numbers,r[1:4]))
s1=words(1);s4=words(4)
ca_s4=stage_cols(take(s4,'CAA stage'))
none=[c[0] for c in ca_s4]; positive=[sum(c[1:]) for c in ca_s4]
groups=[a+b for a,b in zip(none,positive)]
cog_abcd=[sum(z for n in tags for z in numbers(take(s4,n)[i]))
          for tags in [('Intermediate','High')] for i in range(1,4)]
cog_abcd_cross=[sum(numbers(take(s1,k)[3])[0:1]+numbers(take(s1,k)[4])[0:1])
                 for k in ['≤ 1','1-2','> 2']]
assert cog_abcd==cog_abcd_cross==[128,5,43]
assert groups==[399,21,63]
lab4={'A':next(r for r in s4 if r[0].startswith('A score\n')),
      'B':next(r for r in s4 if r[0].startswith('0\n1') and '2' in r[0]),
      'C':next(r for r in s4 if r[0].startswith('C score\n'))}
ord_s4={k:cols(stage_cols(r)) for k,r in lab4.items()}
assert [ord_s4['A'][3],ord_s4['B'][2],ord_s4['C'][2]]==[69,264,145]
printed=[[225,46,63,65],[12,4,3,3],[17,3,14,29]]
best=999; opt=[]
for x,y in product(range(positive[0]+1),range(positive[1]+1)):
    both=[x,y,98-x-y]
    candidate=[[n-ad+b,c-b,ad-b,b] for n,c,ad,b in zip(none,positive,cog_abcd,both)]
    if min(min(r) for r in candidate)<0:
        continue
    assert cols(candidate)==[254,53,78,98]
    error=sum(abs(c-q) for rx,sx in zip(candidate,printed) for c,q in zip(rx,sx))
    if error<best:
        best,opt=error,[]
    if error==best:
        opt.append(candidate)
result={'pdf_sha256':sha256(a.pdf.read_bytes()).hexdigest(),
        'support_SHA256':sha256(a.support.read_bytes()).hexdigest(),
        'PDF_page_anchor_assertions':loc,'S4_CAAstage_by_ECog':ca_s4,
        'S4_ECog_CAAnegative':none,'S4_ECog_CAApositive':positive,
        'S4_ECog_AD_from_Intermediate_plus_High':cog_abcd,
        'S1_ECog_AD_from_Intermediate_plus_High':cog_abcd_cross,
        'S4_ordinal_component_totals_in_print_order':ord_s4,
        'S4_C_row_labels_as_printed':lab4['C'][0].split('\n')[1:],
        'all_margins_integer_sensitivity':{'min_L1':best,'optimal_aggregate_tables':len(opt),
                'joint_ADonly_both_dementia_counts':[r[2][2:] for r in opt]}}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
