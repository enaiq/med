#!/usr/bin/env python3
"""Verify image lineage of the publicly cited MRI archives (no identifiers or images output)."""
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import prod
import io, json, re, zipfile
from PIL import Image, ImageOps

K='https://www.kaggle.com/api/v1/datasets/download/'
links={
    'sartaj-github':'https://codeload.github.com/SartajBhuvaji/Brain-Tumor-Classification-DataSet/zip/refs/heads/master',
    'sartaj-v3':K+'sartajbhuvaji/brain-tumor-classification-mri?datasetVersionNumber=3',
    'nickparvar-v1':K+'masoudnickparvar/brain-tumor-mri-dataset?datasetVersionNumber=1',
    'nickparvar-v2':K+'masoudnickparvar/brain-tumor-mri-dataset?datasetVersionNumber=2',
    'crystal-clean':K+'mohammadhossein77/brain-tumors-dataset',
}
J='https://www.med-sci.cn/cgzcx/article/cjmri-202301/images/1674-8034-14-01-022-'
FIGS={'figure8':'F008','table1':'T001','table5':'T005','table6':'T006','table7':'T007'}

def get(url, signature):
    for _ in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 replication'}),timeout=22) as f:
                b=f.read()
            if not b.startswith(signature):
                raise OSError('Unexpected response format')
            return b, {'url':url,'bytes':len(b),'sha256':sha256(b).hexdigest()}
        except OSError as e:
            err=e
    raise RuntimeError(url) from err

def category(native):
    t=re.sub('[ _-]','',native.lower())
    if 'glioma' in t: return 'glioma'
    if 'meningioma' in t: return 'meningioma'
    if 'pituitary' in t: return 'pituitary'
    if any(x in t for x in ('notumor','healthy','normal')): return 'notumor'
    raise ValueError(native)

def archive(task):
    k,u=task; b,h=get(u,b'PK');rows=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for p in z.namelist():
            if not re.search(r'\.(?:jpe?g|png|bmp|tiff?)$',p,re.I):
                continue
            meta=p.lower().split('/')
            section=meta[-3] if len(meta)>2 else 'whole'
            x=z.read(p);f=sha256(x).hexdigest()
            with Image.open(io.BytesIO(x)) as o:
                g=ImageOps.exif_transpose(o).convert('L')
                w,ht=g.size
                raster=sha256(f'{w}×{ht}:'.encode()+g.tobytes()).hexdigest()
            rows.append((section,category(meta[-2]),f,raster))
    return k,rows,h

def groups(rows,index):
    g=defaultdict(list)
    for r in rows:g[r[index]].append(r)
    return g

def describe(rows):
    sec=dict(sorted(Counter(a[0] for a in rows).items()))
    out={'records':len(rows),'folders':sec}
    for i,key in ((2,'byte'),(3,'grayscale_raster')):
        G=groups(rows,i);has_split={'training','testing'}<=sec.keys()
        overlap=[r for r in G.values() if {'training','testing'}<={x[0] for x in r}]
        out[key]={'unique':len(G),'duplicate_records':len(rows)-len(G),
            'multiplicity':dict(sorted(Counter(len(r) for r in G.values()).items())),
            'train_test_distinct_overlap':len(overlap) if has_split else None,
            'test_files_with_train_match':sum(sum(x[0]=='testing' for x in r) for r in overlap) if has_split else None,
            'conflicting_label_groups':sum(len({x[1] for x in v})>1 for v in G.values())}
    return out

def shared(a,b):
    out={}
    for i,key in ((2,'byte'),(3,'grayscale_raster')):
        ai,bi=groups(a,i),groups(b,i);same=ai.keys()&bi.keys()
        ac=Counter(x[1] for t in same for x in ai[t]);bc=Counter(x[1] for t in same for x in bi[t])
        out[key]={'common_distinct':len(same),'rows_in_a':sum(ac.values()),'rows_in_b':sum(bc.values()),
            'class_rows_a':dict(sorted(ac.items())), 'class_rows_b':dict(sorted(bc.items())),
            'different_labels':sum(len({x[1] for x in ai[t]+bi[t]})>1 for t in same)}
    return out

def table_figure():
    # Independently transcribed integer cells, figure 8: predicted rows and actual columns.
    mat=[[141,2,0,0],[0,68,1,0],[0,0,46,0],[1,0,1,92]]
    cats=['glioma','meningioma','notumor','pituitary']
    col=[sum(r[k] for r in mat) for k in range(4)]; row=[sum(r) for r in mat]
    total=sum(col); diag=sum(mat[k][k] for k in range(4))
    perf={}
    for k,c in enumerate(cats):
        tp=mat[k][k];fp=row[k]-tp;fn=col[k]-tp
        perf[c]={'precision':tp/row[k],'recall':tp/col[k],'F1':2*tp/(row[k]+col[k]),
                 'one_vs_rest_accuracy':(total-fp-fn)/total}
    src={}
    for k,n in FIGS.items():
        src[k]=get(J+n+'.png',b'\x89PNG')[1]
    return {'roles':cats,'figure8_matrix_predicted_rows':mat,'counts_actual_classes':col,'correct':diag,'n':total,
            'observed_multiclass_accuracy':diag/total,'per_class_metrics':perf,'sources':src}

if __name__=='__main__':
    with ThreadPoolExecutor(6) as ex:
        T=ex.submit(table_figure); D=list(ex.map(archive,links.items()))
        chart=T.result()
    by={k:a for k,a,h in D}
    classes={k:{'source':h,'classes':{x:describe([r for r in a if r[1]==x]) for x in sorted({r[1] for r in a})},
                    'all':describe(a)} for k,a,h in D}
    match={a+'/'+b:shared(by[a],by[b]) for i,a in enumerate(by) for b in list(by)[i+1:]}
    g=[r for r in by['sartaj-github'] if r[1]=='notumor']
    multiplicity=classes['sartaj-github']['classes']['notumor']['grayscale_raster']['multiplicity']
    n,t,v=500,402,48
    assert len(g)==n
    expected=sum(Fraction(v*m*q,n)*(1-prod(Fraction(n-1-t-i,n-1-i) for i in range(m-1)))
                 for m,q in multiplicity.items())
    print(json.dumps({'published_chart':chart,'archives':classes,'cross_archives':match,
                      'sartaj_null_random_paper_negative_test_files_with_train_match':{
                          'partition_counts':[t,n-t-v,v],'expected':float(expected),'n_test':v,
                          'input':'uniform reshuffle of the 500 cited negative files; grayscale raster groups'}},
                     indent=2,ensure_ascii=False))
