#!/usr/bin/env python3
"""Verify versioned file hashes, PDF locators and extracted aggregate inputs."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from extract_inputs import extract

HERE=Path(__file__).resolve().parent
where=Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent
ms=json.loads((HERE/'sources.json').read_text())
given=json.loads((HERE/'inputs.json').read_text())
for o in ms['fixed_files']:
    p=where/o['file']
    assert sha256(p.read_bytes()).hexdigest()==o['sha256'], o
assert all(given[k]==v for k,v in extract(where).items())
def pdf(name,page):
    s=subprocess.check_output(['pdftotext','-f',str(page),'-l',str(page),'-layout',
                               str(where/name),'-'],text=True)
    return ' '.join(s.split()).replace('‐','-').replace('‑','-').replace('\xad','')
peng=pdf('PMC4932506.1.pdf',4)
assert all(x in peng for x in ('37.5% 7.70% 0.013','37.5% 0% 0.000'))
li=pdf('PMC5944104.1.pdf',4)
assert all(x in li for x in ('17 patients (84%)','Alexia'))
asia=pdf('PMC13394939.2.pdf',5)
assert all(x in asia for x in ('58.37','61.29','50.94'))
assert 'Tang-Wai but not Mendez' in pdf('PMC5788455.1.pdf',3)
assert 'optional, supportive' in pdf('PMC5788455.1.pdf',6)
g=(where/'cmaAD.html').read_text()
assert all(x in g for x in ('后部变异型AD包括','体内AD病理改变的证据'))
pr=where/'copy.html'
if pr.exists():
    s=pr.read_text()
    assert all(x in s for x in ('Mendez标准不包括帕金森症状或幻觉','Tang-Wai标准则相反','与PCA-pure定义上是一致的'))
print('Versioned sources, fixed original images, PDF text anchors and JATS aggregate inputs verified.')
print('Manual fields: Xu original publisher full-text table 3 and section 2.4; native Wiley Fig. 1 and Fig. 3.')
