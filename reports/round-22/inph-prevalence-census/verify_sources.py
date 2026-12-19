#!/usr/bin/env python3
"""Confirm fixed-version public sources; then check the independent numeric transcription."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET
from extract_inputs import extract, plain

HERE=Path(__file__).resolve().parent
cache=Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')
for item in json.loads((HERE/'sources.json').read_text(encoding='utf-8'))['files']:
    f=cache/item['file']
    assert sha256(f.read_bytes()).hexdigest()==item['sha256'], f
    print(f.name,'sha256 OK')

primary=ET.parse(cache/'fang2025.xml').getroot()
method_section=plain(primary.find('.//sec[@id="alz14525-sec-0110"]'))
assert 'then summed up the number' in method_section
selection=plain(primary.find('.//sec[@id="alz14525-sec-0080"]'))
assert all(t in selection for t in ('cross‐sectional','1838','347','three institutions'))
assert 'only five patients' in plain(primary.find('.//sec[@id="alz14525-sec-0200"]'))
assert extract(cache)==json.loads((HERE/'inputs.json').read_text(encoding='utf-8'))

def pdf_page(file,p):
    return subprocess.check_output(['pdftotext','-f',str(p),'-l',str(p),'-raw',str(cache/file),'-'],encoding='utf-8')

cma=re.sub(r'\s+','',pdf_page('cn2026.pdf',3))
assert all(x in cma for x in ('2797','13.4万人','患病率在2.14%~2.59%','≥90岁人群发病率增加至7.99%','［4］'))
refs=re.sub(r'\s+','',pdf_page('cn2026.pdf',18))
assert '2812' in refs and '[4]FangX,XuX,LiuC' in refs and '10.1002/alz.14525' in refs
prior=re.sub(r'\s+','',pdf_page('ihs2023.pdf',39))
assert all(x in prior for x in ('XuhaoFang','61.5%','(43/1838)','(36/1838)', '53240/5187254','42060/5187254'))
print('Supplements, JATS table extraction, consensus p.2797/p.2812, conference p.39 OK')
