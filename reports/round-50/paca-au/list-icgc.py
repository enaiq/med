#!/usr/bin/env python3
"""Fetch public ICGC discovery index; no donor IDs in stdout."""
from pathlib import Path
import xml.etree.ElementTree as ET, urllib.parse as U, subprocess, concurrent.futures as F,re,hashlib,gzip,collections,sys,json
HERE=Path(sys.argv[1])
BASE='https://object.genomeinformatics.org/icgc25k-open'
PREF='release_28/data/PACA-AU/'
def read_xml(args):
    url=BASE+'?'+U.urlencode(args,safe='/')
    return subprocess.run(['curl','-fsSL','--retry','3','--max-time','18',url],check=True,stdout=subprocess.PIPE).stdout
parser=ET.parse(HERE/'PACA-dirs.xml')
assert parser.findtext('.//{*}IsTruncated')=='false'
donors=sorted(i.text.split('/')[3] for i in parser.findall('.//{*}CommonPrefixes/{*}Prefix'))
assert len(donors)==len(set(donors)) and all(re.fullmatch('DO[0-9]+',u) for u in donors)
n=len(donors)
def group(a,b):
    key=HERE/('icgc-keys-%04d-%04d.json.gz'%(a,b))
    if key.is_file():
        with gzip.open(key, 'rt') as f:return json.load(f)
    qq={'list-type':'2','max-keys':1000,'prefix':PREF}
    if a:qq['start-after']=PREF+donors[a-1]+'/~'
    hi=donors[b-1]
    keys=[]; pages=0
    sources=[]
    while True:
        raw=read_xml(qq)
        sources.append(hashlib.sha256(raw).hexdigest())
        jj=ET.fromstring(raw)
        for x in jj.findall('.//{*}Contents/{*}Key'):
            ss=x.text.split('/')
            if len(ss)>5 and ss[3]<=hi and ss[3] in donors[a:b]:keys.append(x.text)
        last=jj.findall('.//{*}Contents/{*}Key')
        pages+=1
        if not last or last[-1].text.split('/')[3]>hi:break
        token=jj.findtext('.//{*}NextContinuationToken')
        if not token:break
        qq={'list-type':'2','max-keys':1000,'prefix':PREF,'continuation-token':token}
    who={z.split('/')[3] for z in keys}
    assert who==set(donors[a:b]), (a,b,len(who),len(donors[a:b]))
    st={'a':a,'b':b,'pages':pages,'keys':keys,'source_sha256':sources}
    with gzip.open(key, 'wt') as f:json.dump(st,f)
    return st
intervals=[(a,min(n,a+20)) for a in range(0,n,20)]
with F.ThreadPoolExecutor(max_workers=8) as ex:
    data=list(ex.map(lambda p:group(*p),intervals))
by=collections.defaultdict(set)
for x in data:
 for k in x['keys']:
    p=k.split('/')
    by[p[4]].add(p[3])
print(json.dumps({'donors':n,'n_index_pages':sum(x['pages'] for x in data),
    'data_type_donor_totals':{k:len(v) for k,v in by.items()},
    'array_seq_overlap':len(by['exp_array'] & by['exp_seq']),
    'seq_only':len(by['exp_seq']-by['exp_array']),
    'array_only':len(by['exp_array']-by['exp_seq'])},sort_keys=True,indent=2))
