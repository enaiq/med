#!/usr/bin/env python3
"""Compare the challenge's native MoNuSAC partitions; emit aggregates only."""
import argparse, collections, hashlib, io, json, shutil, urllib.request, zipfile
from pathlib import Path, PurePosixPath
from PIL import Image

URL = {
 'sac-train.zip': 'https://drive.usercontent.google.com/download?export=download&confirm=t&authuser=0&id=1lxMZaAPSpEHLSxGA9KKMt_r-4S8dwLhq',
 'sac-test.zip': 'https://drive.usercontent.google.com/download?export=download&confirm=t&authuser=0&id=1G54vsOdxWY1hG7dzmkeK3r0xz9s-heyQ',
}
def raw_manifest(file):
    out={}
    with zipfile.ZipFile(file) as z:
        for f in z.namelist():
            p=PurePosixPath(f)
            if '__MACOSX' in p.parts or not p.name.startswith('TCGA-') or not p.parent.name.startswith('TCGA-'):
                continue
            if p.suffix.lower() in ('.xml','.tif','.svs'):
                assert p.stem.startswith((p.parent.name+'_',p.parent.name+'-'))
                fset=out.setdefault((p.parent.name,p.stem),{})
                assert p.suffix.lower() not in fset
                fset[p.suffix.lower()]=f
    assert all({'.xml','.svs'} <= f.keys() for f in out.values())
    return out

def digest(buf):
    return hashlib.sha256(buf).digest()

def img_stats(source, rows, slides):
    common={}
    with zipfile.ZipFile(source) as z:
        for (slide,name),f in rows.items():
            if slide not in slides: continue
            s=common.setdefault(slide,collections.defaultdict(set))
            for ext, member in f.items():
                raw=z.read(member)
                s[ext].add(digest(raw))
                if ext=='.tif':
                    im=Image.open(io.BytesIO(raw)).convert('RGB')
                    s['.tif.RGB'].add((im.size,digest(im.tobytes())))
    return common

def native_monuseg(path):
    if not path.exists(): return None
    with zipfile.ZipFile(path) as z:
        return {PurePosixPath(k).stem for k in z.namelist()
                if PurePosixPath(k).suffix.lower()=='.tif' and PurePosixPath(k).name.startswith('TCGA-') and '__MACOSX' not in PurePosixPath(k).parts}

def fetch(path, url):
    with urllib.request.urlopen(url,timeout=150) as r, path.open('wb') as f:
        shutil.copyfileobj(r,f)

def main(path):
    tr,te=(path/f'sac-{s}.zip' for s in ('train','test'))
    a,b=map(raw_manifest,(tr,te))
    aa,bb=({k for k,n in g} for g in (a,b))
    pa,pb=({s[:12] for s in g} for g in (aa,bb))
    dup=aa&bb
    dups=pa&pb
    assert (len(pa),len(pb),len(dups),len(dup),len(pa|pb))==(46,25,2,2,69)
    assert {j[:12] for j in dup}==dups
    ar,br=img_stats(tr,a,dup),img_stats(te,b,dup)
    def fmt(g):
        return {'rois':len(g),'source_slides':len({s for s,n in g}),'patients':len({s[:12] for s,n in g}),
                'original_file_counts':{e:sum(e in formats for formats in g.values()) for e in ('.xml','.svs','.tif')}}
    detail=[]
    for s in dup:
        detail.append({'train_rois':sum(k==s for k,n in a),'test_rois':sum(k==s for k,n in b),
                       'train_tiff':len(ar[s]['.tif']),'test_tiff':len(br[s]['.tif']),
                       'exact_file_hash_pairs':{e:len(ar[s][e]&br[s][e]) for e in ('.xml','.svs','.tif')},
                       'exact_tiff_rgb_pairs':len(ar[s]['.tif.RGB']&br[s]['.tif.RGB'])})
    tiff_only={k:fmt for k,fmt in b.items() if '.tif' in fmt}
    raw={}
    for p in [tr,te]:
        with p.open('rb') as f: h=hashlib.file_digest(f,'sha256').hexdigest()
        raw[p.name]={'sha256':h,'bytes':p.stat().st_size}
    cross={}
    for s in ('train','test'):
        vv=native_monuseg(path/f'native-{s}.zip')
        if vv is None:continue
        cross[s]={split:{'same_slide_prefixes':len(vv&ss),'same_patient_prefixes':len({k[:12] for k in vv}& pp),
                  'rois_on_exact_same_slide':sum(k in vv for k,n in data),'tiff_rois_on_exact_same_slide':sum(k in vv and '.tif' in f for (k,n),f in data.items())}
                  for split,ss,pp,data in (('train',aa,pa,a),('test',bb,pb,b))}
    return {'sources':raw,'main':{'train':fmt(a),'test':fmt(b),'test_TIFF_only':fmt(tiff_only)},
            'union_distinct_patients':len(pa|pb),'union_distinct_slides':len(aa|bb),
            'shared_cases':len(dups),'shared_slides':len(dup),
            'shared_rois':sorted(detail,key=lambda q:q['train_rois']),
            'held_out_after_same_patient_filter':fmt({k:x for k,x in b.items() if k[0][:12] not in pa}),
            'held_out_TIFF_after_same_patient_filter':fmt({k:x for k,x in tiff_only.items() if k[0][:12] not in pa}),
            'MoNuSeg_native_vs_MoNuSAC':cross}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',required=True,type=Path);p.add_argument('--fetch-missing',action='store_true')
    a=p.parse_args()
    if a.fetch_missing:
        a.source_dir.mkdir(exist_ok=True,parents=True)
        for n,url in URL.items():
            dst=a.source_dir/n
            if not dst.exists():fetch(dst,url)
    print(json.dumps(main(a.source_dir),indent=2,sort_keys=True))
