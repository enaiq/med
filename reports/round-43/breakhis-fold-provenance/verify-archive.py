#!/usr/bin/env python3
"""First-party BreaKHis archive: image population, exact current-file/pixel equality, and folds.

The script never extracts images to the filesystem or prints archive names/identifiers.
The sole optional cached input is the publicly released archive, not derived row-level data.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import importlib.util
import io
import json
from pathlib import Path, PurePosixPath
import shutil
import tarfile
import urllib.request
import sys
sys.dont_write_bytecode=True
from PIL import Image

SRC={'breakhis-source.tar.gz':'https://www.inf.ufpr.br/vri/databases/BreaKHis_v1.tar.gz',
     'mkfold-source.tar.gz':'https://www.inf.ufpr.br/lesoliveira/download/mkfold.tar.gz'}
spec=importlib.util.spec_from_file_location("fold_checks",Path(__file__).with_name("verify-folds.py"))
fold_checks=importlib.util.module_from_spec(spec);spec.loader.exec_module(fold_checks)

def ensure_inputs(source,missing):
    for name,url in SRC.items():
        f=source/name
        if f.is_file():continue
        if not missing:raise FileNotFoundError(f'{name}: {url}')
        source.mkdir(parents=True,exist_ok=True)
        req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'})
        dest=f.with_suffix('.partial')
        with urllib.request.urlopen(req,timeout=180) as net, dest.open('wb') as out:
            shutil.copyfileobj(net,out,8<<20)
        dest.replace(f)

def image_info(name,body):
    with Image.open(io.BytesIO(body)) as im:
        assert im.format=='PNG'
        w,h=im.size
        mode=im.mode
        raw_bytes=im.convert('RGB').tobytes()
    return (name,(w,h,mode),hashlib.sha256(body).digest(),hashlib.sha256(raw_bytes).digest())

def run(root,workers):
    books=fold_checks.raw_folds((root/'mkfold-source.tar.gz').read_bytes())
    names=set(books[1])
    seen=set()
    info={}
    name_types=Counter()
    dup_binary=defaultdict(list)
    dup_init=defaultdict(list)
    extras=0
    def consume(batch,executor):
        for n,shape,raw,pix in executor.map(lambda p:image_info(*p),batch):
            assert n not in info
            a=fold_checks.decode(n)
            info[n]=(shape,raw,pix,a)
            name_types[a[4],a[0],a[1],shape]+=1
            dup_binary[raw].append(n)
            dup_init[shape[:2],pix].append(n)
    archive=root/'breakhis-source.tar.gz'
    with archive.open('rb') as f:
        ar_sha=hashlib.file_digest(f,'sha256').hexdigest()
    with tarfile.open(archive,'r|gz',bufsize=1<<20) as tar, ThreadPoolExecutor(max_workers=workers) as ex:
        batch=[]
        for mem in tar:
            p=PurePosixPath(mem.name); n=p.name
            if not mem.isfile() or p.suffix.lower()!='.png':continue
            if n not in names:
                extras+=1
                continue
            assert n not in seen
            seen.add(n)
            a=fold_checks.decode(n)
            assert p.parts[-2]==f"{a[4]}X"
            assert p.parts[-3]==f"SOB_{a[0]}_{a[1]}_{a[2]}-{a[3]}"
            assert p.parts[-6]=={'B':'benign','M':'malignant'}[a[0]]
            with tar.extractfile(mem) as f: body=f.read()
            batch.append((n,body))
            if len(batch)>=32:
                consume(batch,ex)
                batch=[]
        if batch:consume(batch,ex)
    assert seen==names
    def datamember(n):
        return info[n][3]
    def exact_stats(groups):
        big=[g for g in groups.values() if len(g)>1]
        perfold={}
        for f,byname in books.items():
            shared=[g for g in big if len({byname[n] for n in g})>1]
            perFoldSub=sum(len({datamember(n)[1] for n in g})>1 for g in shared)
            perfold[f]={'identical_groups_cross_roles':len(shared),
                        'identical_rows_in_cross_role_groups':sum(map(len,shared)),
                        'identical_groups_with_multiple_subtypes_and_roles':perFoldSub}
        return {'duplicate_groups':len(big),'rows_in_these_groups':sum(map(len,big)),
                'largest_group_size':max(map(len,big),default=0),
                'multiple_magnifications_groups':sum(len({datamember(n)[4] for n in g})>1 for g in big),
                'multiple_subtypes_groups':sum(len({datamember(n)[1] for n in g})>1 for g in big),
                'multiple_binary_labels_groups':sum(len({datamember(n)[0] for n in g})>1 for g in big),
                'multiple_catalog_key_groups':sum(len({datamember(n)[2:4] for n in g})>1 for g in big),
                'cross_role_counts_by_official_fold':perfold}
    cases=defaultdict(list)
    for n,f in info.items():
        a=f[3]
        cases[a[2:4]].append((n,a))
    conflicts=[c for c in cases.values() if len({a[1] for n,a in c})>1]
    cross=Counter((a[1],a[4]) for group in conflicts for _, a in group)
    coincident_pairs=0
    for k,rows in dup_init.items():
        pairs=[(datamember(n)[2:4],datamember(n)[1]) for n in rows]
        coincident_pairs+=sum(a==b and s!=t for i,(a,s) in enumerate(pairs) for b,t in pairs[i+1:])
    rows_by_size=Counter(s for s,_,_,_ in info.values())
    return {'image_source':{'name':archive.name,'url':SRC[archive.name],
                            'bytes':archive.stat().st_size,'sha256':ar_sha},
            'images_joined_to_every_author_fold':len(info),'native_pngs_outside_the_fold_filename_roster':extras,
            'image_counts_by_mag_and_binary':{m:{b:sum(v for (mm,bb,ss,ms),v in name_types.items() if mm==m and bb==b) for b in 'BM'} for m in fold_checks.MAG},
            'native_PNG_size_and_mode':{f"{w}x{h}-{mode}":n for (w,h,mode),n in rows_by_size.items()},
            'catalog_keys_with_multiple_tumor_subtype_groups':len(conflicts),
            'multiple_subtype_key_image_count_by_subtype_magnification':{s:{m:cross[s,m] for m in fold_checks.MAG} for s in sorted({s for s,m in cross})},
            'exact_multiple_subtype_pairs_with_same_catalog_key':coincident_pairs,
            'raw_PNG_exact_equality':exact_stats(dup_binary),'decoded_native_RGB_exact_equality':exact_stats(dup_init)}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path,default=Path('input'))
    p.add_argument('--fetch-missing',action='store_true')
    p.add_argument('--workers',type=int,default=6)
    args=p.parse_args()
    ensure_inputs(args.source_dir,args.fetch_missing)
    print(json.dumps(run(args.source_dir,args.workers),indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':main()
