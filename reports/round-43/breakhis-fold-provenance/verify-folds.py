#!/usr/bin/env python3
"""Check the first-party 5-fold manifest and the released image-wise split rule."""
import argparse
from collections import Counter, defaultdict
import hashlib
import io
import json
from math import comb
from pathlib import Path
import random
import re
import tarfile
import urllib.request

FOLD_URL='https://www.inf.ufpr.br/lesoliveira/download/mkfold.tar.gz'
MAG=(40,100,200,400)
NAME=re.compile(r'SOB_([BM])_([A-Z]+)-(\d{2})-([0-9A-Z]+)-(40|100|200|400)-(\d+)\.png')
TEST_B=(125,128,124,117)

def decode(name):
    m=NAME.fullmatch(name)
    assert m
    binary, subtype,year,catalog,mag,seq=m.groups()
    return binary, subtype,year,catalog,int(mag),int(seq)

def raw_folds(data):
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        outputs={}
        for i in range(1,6):
            with tar.extractfile(f'dsfold{i}.txt') as f:
                rows={}
                for v in f:
                    f_name, mag, unused, role = v.decode('ascii').strip().split('|')
                    a=decode(f_name)
                    assert str(a[4])==mag and role in ('train','test') and f_name not in rows
                    rows[f_name] = role
                outputs[i]=rows
        assert len({frozenset(x) for x in outputs.values()})==1
        return outputs

def cross_role(fold):
    group={s:set() for s in ('train','test')}
    namespaced={s:set() for s in ('train','test')}
    classes=Counter()
    for f,s in fold.items():
        a=decode(f)
        namespaced[s].add(a[:4])
        group[s].add(a[2:4])
        classes[(a[4],s,a[0])]+=1
    conflicts=group['train']&group['test']
    exposed=Counter((a[4],s) for f,s in fold.items() for a in (decode(f),) if a[2:4] in conflicts)
    out={'group_by_full_prefix':{'train':len(namespaced['train']),'test':len(namespaced['test']),
                                 'intersection':len(namespaced['train']&namespaced['test'])},
         'group_by_year_and_catalog':{'train':len(group['train']),'test':len(group['test']),
                                     'intersection':len(conflicts)},
         'image_count_by_role_and_class':{m:{s:{b:classes[m,s,b] for b in 'BM'} for s in ('train','test')} for m in MAG},
         'image_rows_for_catalog_keys_in_both_roles':{m:{s:exposed[m,s] for s in ('train','test')} for m in MAG}}
    return out

def subset_count(gvectors,target):
    def accumulate(vectors):
        s=Counter({tuple(0 for _ in target):1})
        for v in vectors:
            t=Counter()
            for p,c in s.items():
                step=tuple(a+b for a,b in zip(p,v))
                t[step] += c
            s+=t
        return s
    a,b=accumulate(gvectors[:len(gvectors)//2]),accumulate(gvectors[len(gvectors)//2:])
    return sum(n*b[tuple(x-y for x,y in zip(target,p))] for p,n in a.items())

def case_reuse_expectation(groups,n,nt):
    def choose(k,j): return comb(k,j) if 0<=j<=k else 0
    denom=comb(n,nt)
    all_exclusive_test=[choose(n-k,nt-k)/denom for k in groups]
    untested=[choose(n-k,nt)/denom for k in groups]
    return {'group_count_with_files':len(groups),
            'expected_cross_role_groups_uniform_image_sampling':sum(1-a-b for a,b in zip(untested,all_exclusive_test)),
            'expected_fraction_test_images_whose_group_is_in_train':1-sum(k*p for k,p in zip(groups,all_exclusive_test))/nt}

def example_split(universe):
    totals=defaultdict(list)
    for name in universe:
        a=decode(name)
        totals[a[4],a[0]].append(name)
    base={}
    for m in MAG:
        modes={}
        for order in ('B_first','M_first'):
            rng=random.Random(0)
            cases={}
            for b in ('BM' if order=='B_first' else 'MB'):
                names=sorted(totals[m,b])
                n=len(names); nt=n//5
                test=set(rng.sample(names, k=nt))
                train=set(names)-test
                g_train={decode(x)[2:4] for x in train}
                g_test={decode(x)[2:4] for x in test}
                both=g_train&g_test
                out={'n':n,'train_n':len(train),'test_n':len(test),'train_group_count':len(g_train),
                     'test_group_count':len(g_test),'cross_role_catalog_keys':len(both),
                     'test_rows_with_source_group_in_train':sum(decode(x)[2:4] in both for x in test)}
                if order=='B_first':
                    pop=Counter(decode(x)[2:4] for x in names)
                    out.update(case_reuse_expectation(list(pop.values()),n,nt))
                cases[b]=out
            modes[order]=cases
        base[m]=modes
    return base

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path)
    o=p.parse_args()
    if o.source_dir:
        data=(o.source_dir/'mkfold-source.tar.gz').read_bytes()
    else:
        req=urllib.request.Request(FOLD_URL,headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req,timeout=90) as r: data=r.read()
    src=raw_folds(data)
    allrows=src[1]
    g=defaultdict(Counter)
    for n in allrows:
        a=decode(n)
        if a[0]=='B':
            g[a[2:4]][a[4]]+=1
    gv=[tuple(t[m] for m in MAG) for t in g.values()]
    print(json.dumps({
        'source_archive_of_author_folds':{'url':FOLD_URL,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()},
        'all_folds_share_same_file_name_universe':len(allrows),
        'actual_author_fold_roles':{i:cross_role(f) for i,f in src.items()},
        'hypothetical_replay_Fang_author_seed0_with_sorted_filenames':example_split(allrows),
        'patient_size_vectors_benign_all_mag_joint_split':{
            'benign_group_total':len(gv),'test_image_counts_in_paper_40_100_200_400':TEST_B,
            'exact_subsets_simultaneous_four':subset_count(gv,TEST_B),
            'exact_subsets_simultaneous_first_three':subset_count([v[:3] for v in gv],TEST_B[:3]),
            'exact_subsets_per_mag_separately':[subset_count([[v[i]] for v in gv],[c]) for i,c in enumerate(TEST_B)]}},
        indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':main()
