#!/usr/bin/env python3
"""Check published XML/PDF, including source fingerprints; use Poppler when available."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen
import xml.etree.ElementTree as E

BASE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
g = ap.add_mutually_exclusive_group(required=True)
g.add_argument('--cache-dir', type=Path)
g.add_argument('--online', action='store_true')
opts = ap.parse_args()
meta = json.loads((BASE/'sources.json').read_text())
inputs = json.loads((BASE/'inputs.json').read_text())

def words(x):
    return ' '.join(' '.join(x.itertext()).split())

def passages(b):
    return E.fromstring(b).findall('.//passage')

def plain(ps):
    return ' '.join(' '.join((p.findtext('text') or '').split()) for p in ps)

def table(ps, id):
    return next(E.fromstring(p.findtext("infon[@key='xml']")) for p in ps
                if p.findtext("infon[@key='id']")==id and p.findtext("infon[@key='type']")=='table')

def extracted_pdf(b, first, last):
    if not shutil.which('pdftotext'):
        raise RuntimeError('Poppler pdftotext is required to check PDF source fields')
    return subprocess.run(['pdftotext','-f',str(first),'-l',str(last),'-layout','-','-'],
                          input=b, capture_output=True, check=True).stdout.decode('utf-8').replace('−','-')

def verify(m):
    id = m['id']
    if opts.cache_dir:
        b = (opts.cache_dir/m['cache_name']).read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(Request(m['machine_url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=22) as fh:
                    b=fh.read()
                break
            except HTTPError as exc:
                if exc.code not in (429, 502, 503, 504) or attempt==2:
                    raise RuntimeError(f'{id} fetch: HTTP {exc.code}; use the public source URL and --cache-dir') from exc
                wait=exc.headers.get('Retry-After','')
                time.sleep(min(40, max(3*(2**attempt), int(wait) if wait.isdigit() else 0)))
    sha=hashlib.sha256(b).hexdigest()
    checks=[]
    if id=='three_country':
        ps=passages(b)
        txt=plain(ps)
        assert 'remaining 155 patient-caregiver dyads' in txt
        six=inputs[id]
        aliases={'N':'n','Not admitted to NH':'no_nh','Admitted to NH':'nh','Alive':'alive','Deceased':'dead'}
        for row in table(ps,'T3').findall('./tbody/tr'):
            c=row.findall('td')
            if not c or words(c[0]) not in aliases:
                continue
            row_id=aliases[words(c[0])]
            vals=[int(re.match(r'\d+',words(td))[0]) for td in c[1:] if words(td)]
            expectation=six[row_id]+([six['printed_totals'][row_id]] if row_id!='n' else [])
            assert vals==expectation, (row_id,vals,expectation)
            checks.append('T3 '+row_id)
        assert len(checks)==5
        checks.append('155 analysis couples')
    elif id=='economics_model':
        txt=plain(passages(b))
        for v in ('0.717 (95% CI: 0.537, 0.958)','lognormal(log[0.717], 0.1387)',
                  '11-year nursing home placement','Spouse caregiver effect was reported over 12 years',
                  '0.118 additional years (43 days)','0.53 (95% CI: 0.28, 0.99)'):
            assert v in txt,v
            checks.append(v)
    elif id=='competition':
        txt=plain(passages(b))
        for v in ('0.73','0.77','0.052','0.748'):
            assert v in txt,v
            checks.append('reported value '+v)
    elif id=='implementation':
        assert 'average of 557 days longer' in plain(passages(b))
        checks.append('average wording')
    elif id=='joling_cost':
        txt=extracted_pdf(b,7,7)
        for name, value, lo, hi in [(k.replace('_',' '),*v) for k,v in inputs['zhang']['joling_cost_table3_adjusted'].items()]:
            if name=='whole dyad':
                name='total patient- caregiver dyad'
            candidate=[i for i in txt.lower().splitlines() if i.lstrip().startswith(name)]
            assert any(re.search(fr'\b{value}\s+{lo};\s+{hi}\b',i) for i in candidate), (name,candidate)
            checks.append('PDF p7 T3 '+name)
    elif id=='joling_placement':
        txt=extracted_pdf(b,1,2)
        assert inputs['zhang']['joling_registered_id'] in txt
        assert '192' in txt
        checks.extend(['register ID','192'])
    else:
        raise AssertionError(id)
    return {'id':id,'sha256':sha,'same_as_captured':sha==m['sha256'],'checks':checks}

machine=[m for m in meta['sources'] if 'machine_url' in m]
if opts.online:
    rows=[]
    for m in machine:
        if rows:
            time.sleep(1.15)
        rows.append(verify(m))
else:
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        rows=list(ex.map(verify,machine))
print(json.dumps({'machine_verified':rows,'manual_anchors_in_sources_json':True},ensure_ascii=False,indent=2))
