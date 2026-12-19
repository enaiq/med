#!/usr/bin/env python3
"""Recompute published LC25000 aggregate discrepancies; emit no file-level IDs."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from math import ceil, lcm
from pathlib import Path
import re
from statistics import mean, pstdev, stdev
import struct
from zipfile import ZipFile
from openpyxl import load_workbook
from scipy.stats import wilcoxon

DIR = Path(__file__).resolve().parent
ROLES = ('extra','test')
N = 3000

def fingerprint(p):
    return sha256(p.read_bytes()).hexdigest()

def official_groups(path):
    c = {}
    masks = defaultdict(Counter)
    for r in csv.DictReader(path.open(newline='',encoding='utf-8-sig')):
        stub = r['stem'].lower()
        assert stub not in c
        c[stub] = (r['label'],r['group_id'])
        masks[r['label']][r['group_id']] += 1
    assert len(c)==25000 and sorted(map(sum, (a.values() for a in masks.values())))==[5000]*5
    return c,masks

def chance(n,k):
    # P(any same-source member enters a uniformly sampled k-image training set
    #   | current image belongs to the disjoint test set).
    D=sum(n.values())
    c=0.0
    for g in n.values():
        other=g-1
        p=1.0
        for i in range(k):
            if D-1-i-other <= 0:
                p=0.0
                break
            p *= (D-1-i-other)/(D-1-i)
        c += g*(1-p)
    return c/D

def expect(masks):
    k0 = sorted(masks)
    assert len(k0)==5
    tests={}
    for n,col in [('lung',[k for k in k0 if k.lower().startswith('lung')]),
                  ('colon',[k for k in k0 if k.lower().startswith('colon')])]:
        if not col:
            raise ValueError('dataset source class columns changed')
        p=[masks[j] for j in col]
        tests[n+'_original_multiclass']={str(k):round(mean(chance(a,k) for a in p),9) for k in (1,4,16,64,128,4000)}
        if n=='lung':
            norm=[masks[j] for j in col if j.lower().endswith('_n')]
            malign=[masks[j] for j in col if not j.lower().endswith('_n')]
            assert len(norm)==1 and len(malign)==2
            m=Counter({(j,k):v for j,a in enumerate(malign) for k,v in a.items()})
            tests['lung_collapsed_binary_if_equal_k_per_binary_label']={
                str(k):round((chance(norm[0],k)+2*chance(m,k))/3,9) for k in (1,4,16,64,128)}
    return {'published_source_groups_by_class': {k:len(v) for k,v in sorted(masks.items())},
            'uniform_design_expected_evaluated_share_with_known_source_in_tuning_or_pool':tests}

def varint(b,i):
    v=0;s=0
    while True:
        a=b[i];i+=1;v|=(a&127)<<s
        if a<128:return v,i
        s+=7

def proto(b):
    i=0
    while i<len(b):
        k,i=varint(b,i);n,ty=k>>3,k&7
        if ty==2:
            size,i=varint(b,i)
            yield n,b[i:i+size]
            i+=size
        elif ty==0:
            v,i=varint(b,i)
            yield n,v
        else:
            raise ValueError('unrecognized wire type')

def record_fields(b):
    _,ex=next(proto(b));out={}
    for _,item in proto(ex):
        z=dict(proto(item))
        tag=bytes(z[1]).decode()
        if tag not in ('id','label'):continue
        _,node=next(proto(z[2]))
        _,v=next(proto(node))
        out[tag]=bytes(v).decode() if tag=='id' else varint(v,0)[0] if isinstance(v,memoryview) else v
    return out['id'],out['label']

def records(f):
    while True:
        h=f.read(12)
        if not h:break
        assert len(h)==12
        n=struct.unpack_from('<Q',h)[0]
        b=f.read(n+4)
        assert len(b)==n+4
        yield record_fields(memoryview(b)[:n])

def role_hist(sets,c):
    i={r:dict(a) for r,a in sets.items()}
    assert all(len(i[r])==len(sets[r]) for r in ROLES)
    g={}
    for r,a in i.items():
        ids={k:c[k.lower()] for k in a}
        g[r]=set(ids.values())
    normalized={r:{k.lower() for k in a} for r,a in i.items()}
    assert all(len(normalized[r])==len(i[r]) for r in ROLES)
    raw_overlap={f'{a}&{b}':len(normalized[a] & normalized[b]) for j,a in enumerate(ROLES) for b in ROLES[j+1:]}
    t=i['test']
    common=g['test']&g['extra']
    test_images_by_class=Counter(c[k.lower()][0] for k in t)
    overlap_images_by_class=Counter(c[k.lower()][0] for k in t if c[k.lower()] in common)
    assert len(i['test'])==3000 and len(i['extra'])==9000
    controls = {r: dict(sorted(Counter(a.values()).items())) for r,a in i.items()}
    label_groups = defaultdict(set)
    for r,a in i.items():
        if r=='extra':continue
        for key,v in a.items():label_groups[v].add(c[key.lower()][0])
    assert all(len(q)==1 for q in label_groups.values()) and len(label_groups)==3
    return {'observed_roles_count':{r:len(a) for r,a in i.items()},
            'source_groups_per_observed_role':{r:len(a) for r,a in g.items()},
            'test_source_groups_overlapping_unlabeled_gradient_extra':len(common),
            'test_images_by_class':dict(test_images_by_class),
            'test_images_with_same_known_source_in_extra_by_class':dict(overlap_images_by_class),
            'overlapping_source_groups_by_test_class':dict(Counter(a for a,b in common)),
            'exact_image_filename_intersections':raw_overlap,
            'archive_numeric_label_counts':controls}

def group_load(p,archive,extracted,c):
    if archive:
        with ZipFile(archive) as z:
            m={r: f'lung/0.2/{r}-sub0.tfr' for r in ROLES}
            vals={}
            for r,n in m.items():
                info=z.getinfo(n)
                assert (info.CRC,info.file_size)==({'test':(0xf91e8244,185935857),'extra':(0x4af1dd3a,558274447)}[r])
                with z.open(n) as f: vals[r]=list(records(f))
            return role_hist(vals,c)
    if extracted:
        return role_hist({r:[(a,int(b)) for a,b in csv.reader(
            (p/f'{r}-sub0.tfr.local.csv').open(newline=''))] for r in ROLES},c)
    return None

def stats(a):
    ssl='SSL' in a[0]
    name,*d=a
    q=[round(x*9024) for x in d]
    sl=[round(x*N) for x in d]
    w={
        'source_8_run_mean':round(mean(d),9),
        'source_8_run_pop_sd':round(pstdev(d),9),
        'source_8_run_sample_sd':round(stdev(d),9),
        'points_fitting_3000_lattice_at_abs_1e-7':sum(abs(x-z/N)<1e-7 for x,z in zip(d,sl)),
        'points_fitting_9024_lattice_at_abs_1e-7':sum(abs(x-z/9024)<1e-7 for x,z in zip(d,q)),
    }
    if ssl:
        assert w['points_fitting_3000_lattice_at_abs_1e-7']==0 and w['points_fitting_9024_lattice_at_abs_1e-7']==8
        vals=[[(z-t)//3 for t in range(25) if (z-4*t)%3==0 and 0<=(z-4*t)//3<=2976] for z in q]
        w.update({'equal_batch_grid_numerators':q,
          'micro_correct_count_min_max':[[min(v),max(v)] for v in vals],
          'possible_micro_mean_min_max':[round(mean(f(v) for v in vals)/3000,9) for f in (min,max)]})
    else:
        assert w['points_fitting_3000_lattice_at_abs_1e-7']==8
        w['rounded_correct_counts']=sl
    return name,w

def figure(p):
    v=load_workbook(p,read_only=True,data_only=True)['Figure 5']
    a=list(v.values)
    k=next(i for i,r in enumerate(a) if r[1]=='MODELs')
    data={t[0]:list(t[1:]) for t in zip(*a[k:k+9]) if isinstance(t[0],str) and t[0].startswith('Lung-')}
    assert len(data)==5 and all(len(q)==8 and all(isinstance(x,float) for x in q) for q in data.values())
    stats_by={k:stats((k,*q))[1] for k,q in data.items()}
    wil={}
    for a,b in [('5%-SSL','5%-SL'),('20%-SSL','20%-SL'),('20%-SSL','80%-SL')]:
        d1,d2=data['Lung-'+a],data['Lung-'+b]
        wil[a+' vs '+b]={k:round(float(wilcoxon(d1,d2,method=m,correction=c).pvalue),9)
          for k,m,c in [('exact','exact',False),('asymptotic_no_continuity','asymptotic',False),
                        ('asymptotic_continuity','asymptotic',True)]}
    d=stats_by['Lung-20%-SSL']['possible_micro_mean_min_max']
    m=stats_by['Lung-80%-SL']['source_8_run_mean']
    batch_results={}
    for b in (16,32,64,128):
        ct=ceil(N/b)
        tail=N-(ct-1)*b
        den=lcm(b,tail)*ct
        batch_results[str(b)]={'batches':ct,'tail_size':tail,'grid':den,
            'ssl_points_matched_count':sum(abs(x-round(x*den)/den)<1e-7 for k,l in data.items() if 'SSL' in k for x in l)}
    return {'models':stats_by,'wilcoxon_pairing_as_printed_in_source_workbook':wil,
        'possible_80pct_sl_minus_20pct_ssl_micro_mean_min_max':[round(m-d[1],9),round(m-d[0],9)],
        'common_equal_batch_candidate_grids':batch_results}

def tsinghua(v):
    out={}
    for row in ('tsinghua_table1_and_repeated_table6','tsinghua_table2_positive_control'):
        Q={}
        for k,a in v[row].items():
            m=mean(a[:-1])
            lo,hi=m-.05,m+.05
            q=a[-1]
            Q[k]={'equal_column_mean':round(m,6),'printed_mean':q,
                'true_mean_range_from_printed_components':[round(lo,6),round(hi,6)],
                'compatible_with_rounding_and_equal_column_mean':lo<=q+.05000001 and q-.05000001<=hi}
        out[row]=Q
    six=v['tsinghua_table6_matched_rows']
    zero=v['tsinghua_table1_and_repeated_table6']
    out['tsinghua_table6_mizero_biomedclip_equal_cells_in_nine_columns']={
        'few_shot_adapter':sum(a==b for a,b in zip(six['MIZero_few_shot'],six['BiomedCLIP_few_shot'])),
        'cross_model_alignment_control':sum(a==b for a,b in zip(six['MIZero_cross_model_alignment'],six['BiomedCLIP_cross_model_alignment'])),
        'zero_shot_control':sum(a==b for a,b in zip(zero['MIZero'],zero['BiomedCLIP'])),
    }
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,required=True)
    part=p.add_mutually_exclusive_group()
    part.add_argument('--archive',type=Path)
    part.add_argument('--local-id-cache',action='store_true')
    p=p.parse_args()
    v=json.loads((DIR/'values.json').read_text())
    c,m=official_groups(p.cache/'groups.csv')
    out={'official_source_sha256': {k:fingerprint(p.cache/k) for k in ('groups.csv','csu-source.xlsx')},
        'chinese_journal_table_checks':tsinghua(v),
        'csu_published_figure5':figure(p.cache/'csu-source.xlsx'),
        'preformatted_lc25000_split_design':expect(m),
        'public_archived_Yu_CSU_20_percent_label_replicate_0':group_load(p.cache,p.archive,p.local_id_cache,c)}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
if __name__=='__main__':main()
