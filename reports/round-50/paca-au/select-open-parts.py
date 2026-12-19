#!/usr/bin/env python3
"""Emit a local curl plan for rebuild inputs from the open S3 index; not a public data export."""
import gzip,json,sys,re,shlex
from pathlib import Path
from collections import defaultdict
p=Path(sys.argv[1]); s=defaultdict(lambda:defaultdict(set))
s3="https://object.genomeinformatics.org/icgc25k-open"
for q in sorted(p.glob('icgc-keys-*.json.gz')):
    with gzip.open(q,'rt') as f:rows=json.load(f)['keys']
    for k in rows:
        z=k.split('/')
        if len(z)==6 and re.fullmatch(r'part-\d+\.gz',z[-1]):
            s[z[4]][z[3]].add(k)
ar=set(s['exp_array']); seq=set(s['exp_seq']); assert (len(ar),len(seq))==(269,91)
extra=len(sys.argv)>2 and sys.argv[2]=='--seq'
selected=sorted([(key,p/'parts'/f"{dd}-{ty}-{key.split('/')[-1]}")
          for ty,ddset in [('sample',ar|seq),('specimen',seq),('donor',ar|seq)]
          for dd in ddset for key in s[ty][dd]])
selected += [('release_28/headers/'+t+'.tsv.gz',p/'headers'/(t+'.gz')) for t in ('sample','specimen','donor','exp_array','exp_seq')]
if extra:
    selected+=sorted([(key,p/'seq-parts'/f"{dd}-{key.split('/')[-1]}") for dd in seq for key in s['exp_seq'][dd]])
for x,file in selected:
    file.parent.mkdir(parents=True,exist_ok=True)
    if file.exists() and file.stat().st_size>0:continue
    assert '"' not in str(file) and '\n' not in str(file)
    print(f'url = "{s3}/{x}"\noutput = "{file}"')
