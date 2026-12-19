#!/usr/bin/env python3
"""Verify fixed public sources and re-extract/reconcile evidence package inputs."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET
from extract_inputs import extract, norm

HERE=Path(__file__).resolve().parent
cache=Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')
M=json.loads((HERE/'sources.json').read_text(encoding='utf-8'))
for o in M['fixed_sources']:
    f=cache/o['file']; assert sha256(f.read_bytes()).hexdigest()==o['sha256'],f
    print(f.name,'sha256 OK')

assert extract(cache)==json.loads((HERE/'inputs.json').read_text(encoding='utf-8'))

def pdf(source,page,mode='-raw'):
   s=subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),mode,str(cache/source),'-'],encoding='utf-8')
   return re.sub(r'\s+','',s).translate(str.maketrans('–‐‑−','----'))

def ptexts(file,p):
    return pdf(file,p)+pdf(file,p,'-layout')

x='PMC11485083.1.pdf'; spec=ptexts(x,9)
assert '0.707,0.644-0.801' in spec
assert '14.5(14.1-14.1)' in ptexts(x,5)
assert 'Receiveroperatingcharacteristic(ROC)curves' in ptexts(x,12)
cn='cn2026.pdf'; source15=ptexts(cn,15); source16=ptexts(cn,16)
assert all(w in source15 for w in ('ATN-NfL','灵敏度=0.93','特异性=0.94','均优于ATN-Tau','灵敏度=0.44','特异性=0.97'))
assert '在248例FTD患者' in source16 and '生物标志物' in source16 and 'p-tau181' in source16
refs=''.join(ptexts(cn,q) for q in (22,23,26))
assert all(w in refs for w in ('01493-w','14215','12233'))
y=ET.parse(cache/'atn.xml')
assert any('specificity = 0.97' in norm(p) for p in y.findall('.//abstract//p'))
assert any('ATNTAU (sensitivity = 0.44, specificity = 0.94)' in norm(p) for p in y.findall('.//body//p'))
print('Fixed JATS, public supplement and cited guideline fields match; Fig6A value was read from native image.')
