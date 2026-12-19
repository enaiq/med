#!/usr/bin/env python3
"""Aggregate-only verification of the public SRA/ENA run namespace."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

C = 'http://tiger.canceromics.org/tiger/Download/immunotherapy/clinical/tsv/Melanoma-phs000452.Response.tsv'
E = 'https://www.ebi.ac.uk/ena/portal/api/search'
FIELD_NAMES = 'run_accession,study_accession,library_name,experiment_title'
CLIN_SHA = 'e32ef079831e32d6b53453f6fe17c4340e960ba9763db8121a31951c29ee7d39'
ENA_SHA = 'b97e3747c041a3a0e03024f17428145b7362b43f0c99d14278cbd06fb2c8c5f8'
CLIN_FILE = 'Melanoma-phs000452.tsv'
ENA_FILE = 'ipi-public-run-metadata.tsv'
ENA_SORTED_ROWS_SHA = '0537fd43983dac82145a63f0807698de22c163edd4e4cc9d55b5515458a5ae10'


def read(source_dir, f, u, sha):
    if source_dir is not None:
        b=(source_dir/f).read_bytes()
    else:
        with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=30) as r:
            b=r.read(500001)
    if len(b)>500000 or (sha is not None and hashlib.sha256(b).hexdigest()!=sha):
        raise ValueError(f'Frozen version mismatch: {f}')
    return b


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    loc=p.parse_args().source_dir
    Cdata=read(loc,CLIN_FILE,C,CLIN_SHA)
    r=csv.reader(io.StringIO(Cdata.decode('utf-8-sig'),newline=''),delimiter='\t')
    h=next(r)
    a=[dict(zip(h,row[1:])) for row in r]
    ipi={q['sample_id']:q['patient_name'] for q in a if q['patient_name'].startswith('IPI_punch_tumor_')}
    liu={q['sample_id'] for q in a if q['patient_name'].startswith('Patient')}
    if len(ipi)!=32 or len(liu)!=121 or set(ipi)&liu:
        raise ValueError('Unexpected underlying published run namespace')
    condition='('+' OR '.join('run_accession="'+i+'"' for i in ipi)+')'
    url=E+'?'+urlencode(dict(query=condition,result='read_run',fields=FIELD_NAMES,format='tsv',limit=40))
    Edata=read(loc,ENA_FILE,url,ENA_SHA if loc is not None else None)
    q=list(csv.DictReader(io.StringIO(Edata.decode(),newline=''),delimiter='\t'))
    fields=FIELD_NAMES.split(',')
    sorted_bytes=json.dumps(sorted(tuple(z[k] for k in fields) for z in q),
                            ensure_ascii=False,separators=(',',':')).encode()
    if hashlib.sha256(sorted_bytes).hexdigest()!=ENA_SORTED_ROWS_SHA:
        raise ValueError('The public ENA response differs from the frozen row contents')
    ids=[z['run_accession'] for z in q]
    if len(ids)!=len(set(ids)) or set(ids)!=set(ipi):
        raise ValueError('Public source did not return each selected run')
    print(json.dumps({
        'on_disk_source_frozen_sha256':{CLIN_FILE:CLIN_SHA,ENA_FILE:ENA_SHA},
        'ENA_canonical_sorted_rows_sha256':ENA_SORTED_ROWS_SHA,
        'TIGER_IPI_unique_run_count':len(ipi),
        'TIGER_Liu_unique_run_count':len(liu),
        'overlap_between_TIGER_IPI_and_Liu_run_sets':len(set(ipi)&liu),
        'ENA_returned_unique_IPI_runs':len(set(ids)),
        'ENA_study_accession_count':dict(Counter(z['study_accession'] for z in q)),
        'ENA_experiment_title_contains_exact_TIGER_IPI_specimen_alias':sum(ipi[z['run_accession']] in z['experiment_title'] for z in q),
    },indent=2,sort_keys=True,ensure_ascii=False))


if __name__=='__main__':
    main()
