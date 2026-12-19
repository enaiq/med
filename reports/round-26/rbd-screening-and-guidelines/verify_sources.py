#!/usr/bin/env python3
"""Check public files, XML extraction, and text location of this dossier."""
import json
from pathlib import Path
import subprocess
from hashlib import sha256
import sys
from extract_inputs import get
HERE=Path(__file__).resolve().parent
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent
S=json.loads((HERE/'sources.json').read_text())
D=json.loads((HERE/'inputs.json').read_text())
for spec in S['fixed_files']:
    f=ROOT/spec['file']
    assert sha256(f.read_bytes()).hexdigest()==spec['sha256'], f
    print(f.name,'OK')
assert all(D[k]==v for k,v in get(ROOT).items())
def pdf(p,page):
    return ' '.join(subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),'-layout',
            str(ROOT/p),'-'],text=True).split())
y=pdf('PMC11704329.1.pdf',2)
assert all(v in y for v in ('104 (73.76%)','27.57%','57.20%','included in the analysis'))
sp=pdf('xu2024suppl.pdf',1)
assert all(v in sp for v in ('25 (75.8%)','74 (72.5%)'))
p=ROOT/'guide-rs.html'
if p.exists():
    s=p.read_text().replace('\\u002F','/')
    assert all(v in s for v in ('0.38%','10.1016/S0022-510X(00)00333-6','26.8%发展为iRBD',
                               '≥5分提示可能RBD','灵敏度为93.8%，特异度为87.2%'))
    print('2025 CMA HTML anchors OK')
print('Manual comparison: Chang (2014) original PDF Fig. 1, Fig. 2, Table 1 and Table 3.')
