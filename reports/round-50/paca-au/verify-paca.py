#!/usr/bin/env python3
"""Audit published PACA-AU assay roles; print only aggregate statistics."""
from collections import Counter,defaultdict
from pathlib import Path
import argparse,csv,gzip,hashlib,json,math,re
import pyreadr
pa=argparse.ArgumentParser()
pa.add_argument('input'); pa.add_argument('--seq',action='store_true')
a=pa.parse_args(); p=Path(a.input)
def fields(x):
    with gzip.open(p/'headers'/(x+'.gz'),'rt') as g:
        return next(csv.reader(g,delimiter='\t'))
def rows(c, files):
    fs=fields(c)
    for fn in files:
        with gzip.open(fn,'rt') as g:
            for r in csv.reader(g,delimiter='\t'):
                if r and not r[0].startswith('icgc_'):
                    assert len(r)==len(fs)
                    yield dict(zip(fs,r))
def getnum(x):
    try: v=float(x)
    except (ValueError,TypeError): return None
    return v if math.isfinite(v) else None
def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
types=defaultdict(set); raw=set()
for f in sorted(p.glob('icgc-keys-*.json.gz')):
    with gzip.open(f,'rt') as g:
        ks=json.load(g)['keys']
    for k in ks:
        if k in raw:raise ValueError('duplicated listing object across cache blocks')
        raw.add(k)
        v=k.split('/')
        if len(v)==6 and re.fullmatch(r'part-\d+\.gz',v[-1]):types[v[4]].add(v[3])
ar,seq=types['exp_array'],types['exp_seq']
assert (len(types['donor']),len(ar),len(seq))==(461,269,91)
d={r['icgc_donor_id']:r for r in rows('donor',sorted((p/'parts').glob('*-donor-*.gz')))}
samples={}; spec2do=defaultdict(set)
for sample in rows('sample',sorted((p/'parts').glob('*-sample-*.gz'))):
    samples[sample['icgc_sample_id']]=sample['icgc_donor_id']
    spec2do[sample['icgc_specimen_id']].add(sample['icgc_donor_id'])
assert set(d)==set(samples.values())==ar|seq
spec={r['icgc_specimen_id']:r for r in rows('specimen',sorted((p/'parts').glob('*-specimen-*.gz')))}
def status(k):
    v=d[k]['donor_vital_status'].strip().lower()
    return {'deceased':1,'alive':0}.get(v)
def os_days(k):
    return getnum(d[k]['donor_survival_time'])
score=p/'aidps-PACA_AU_Array.rda'
t=pyreadr.read_r(str(score))['PACA_AU_Array']
assert len(t)==t.ID.nunique()==267 and set(t.ID)<=spec2do.keys()
assert all(len(spec2do[v])==1 for v in t.ID)
td={next(iter(spec2do[v])) for v in t.ID}
assert len(td)==267 and td<=ar
passed=[(r,next(iter(spec2do[r.ID]))) for r in t.itertuples(index=False)]
# RDA index position accesses legitimate 'OS.time' field without itertuples mangling.
src_time=[os_days(k) for _,k in passed]
auth_time=[float(x) for x in t['OS.time']]
src_ev=[status(k) for _,k in passed]
auth_ev=[int(x) for x in t['OS']]
time_roll={}
for u in (1,30,30.4375,365,365.25,1/30,1/30.4375,1/365,1/365.25):
    es=[abs(u*x-y) for x,y in zip(src_time,auth_time) if x is not None]
    time_roll[str(u)]=sum(e<1e-6 for e in es)
res={'icgc_public_release_28':{
 'project_donors':len(types['donor']),'finished_listing_objects':len(raw),
 'array_donors':len(ar),'seq_donors':len(seq),'shared_donors':len(ar&seq),
 'array_only':len(ar-seq),'seq_only':len(seq-ar),
 'public_seq_with_os':sum(status(v) is not None and os_days(v) is not None for v in seq),
 'array_267_seq_81_source_condition_minimum':max(0,len(ar&seq)-(len(ar)-267)-(len(seq)-81)),
 'array_267_seq_81_source_condition_maximum':min(len(ar&seq),267,81)},
 'aidps_frozen_training_object':{
 'author_rdata_sha256':sha(score),'specimen_ids':len(t),'donors':len(td),'shared_with_all_seq':len(td&seq),
 'training_array_event_n':sum(auth_ev), 'matching_event_values_official':sum(x==y for x,y in zip(src_ev,auth_ev)),
 'comparable_official_times':sum(x is not None for x in src_time),'time_factor_exact_counts':time_roll,
 'minimum_of_published_81_if_from_same_seq_pool':max(0,len(td&seq)-(len(seq)-81)),
 'maximum_of_published_81_if_from_same_seq_pool':min(len(td&seq),81)}}
if a.seq:
    seq_assays=set()
    files=sorted((p/'seq-parts').glob('*.gz'))
    assert len(files)==92
    # Only the assay identity fields are used; no expression, personal fields or row identities are emitted.
    for r in rows('exp_seq',files):
        seq_assays.add((r['icgc_donor_id'],r['icgc_specimen_id'],r['icgc_sample_id']))
    assert {x[0] for x in seq_assays}==seq
    assert all(x[1] in spec and x[0]==spec[x[1]]['icgc_donor_id'] and samples[x[2]]==x[0] for x in seq_assays)
    def scope(k):
        return {x[0] for x in seq_assays if k(spec[x[1]]) and status(x[0]) is not None and os_days(x[0]) is not None}
    prim=lambda x:x['specimen_type']=='Primary tumour - solid tissue'
    c={n:scope(fn) for n,fn in {
         'any_histology':lambda x:True,
         'primary_any_histology':prim,
         'primary_exact_PDAC':lambda x:prim(x) and x['tumour_histological_type']=='Pancreatic Ductal Adenocarcinoma',
         }.items()}
    res['assay_level_seq_partitions']={'exp_seq_sample_ids':len({x[2] for x in seq_assays}),'n_specimens':len({x[1] for x in seq_assays}),
        'assay_specimen_type_histogram':dict(Counter(spec[x[1]]['specimen_type'] for x in seq_assays)),
        'eligibility':{n:{'seq_with_OS':len(v),'overlap_all_array_donors':len(v&ar),'overlap_frozen_AIDPS_training':len(v&td),'new_relative_to_AIDPS_training':len(v-td)} for n,v in c.items()}}
print(json.dumps(res,indent=2,sort_keys=True))
