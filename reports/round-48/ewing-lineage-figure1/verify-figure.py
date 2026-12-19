#!/usr/bin/env python3
"""Produce only source counts and counts of matching objects from published heatmaps."""
from collections import Counter
from io import BytesIO
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import os
import re
import subprocess
import sys

from PIL import Image, ImageOps

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'ewing-lineage'))
from verify import area_x, get, h_file, read_matrix

def runs(im,y):
    def green(x):
        r,g,b=im.getpixel((x,y))
        return g>1.3*r and g>80
    return [[v[0],v[-1]] for k,g in groupby(range(im.width),green)
            if (v:=list(g)) and k and len(v)>110]

def official_labels(im,box):
    patch=im.crop(box).transpose(Image.Transpose.ROTATE_270)
    patch=ImageOps.autocontrast(ImageOps.grayscale(patch))
    buf=BytesIO(); patch.save(buf,format='PNG')
    command=['tesseract','stdin','stdout','--psm','6']
    proc=subprocess.run(command,input=buf.getvalue(),stdout=subprocess.PIPE,
                        stderr=subprocess.DEVNULL,check=True,env=dict(os.environ,OMP_THREAD_LIMIT='1'))
    nums=[re.sub(r'[^0-9]','',ln) for ln in proc.stdout.decode().splitlines()]
    return [x for x in nums if len(x)==6]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--offline',action='store_true')
    o=p.parse_args()
    manifest=json.loads((BASE.parent/'ewing-lineage'/'sources.json').read_text())['files']
    for n in ('meta2019.pdf','meta2019-F1.jpg','GSE17618.matrix.gz','GSE17674.matrix.gz','GSE12102.matrix.gz'):
        get(o.cache/n,manifest[n]['url'],o.offline)
        assert h_file(o.cache/n)==manifest[n]['sha256']
    with TemporaryDirectory() as d:
        q=Path(d)/'p4'
        subprocess.run(['pdfimages','-f','4','-l','4','-j',str(o.cache/'meta2019.pdf'),str(q)],check=True)
        native=Path(d)/'p4-000.jpg'
        assert h_file(native)=='ba7de63fe8abac469d9d5aa8183f9c90e5004ba61c682aecf87da309959aaab3'
        im=Image.open(native).convert('RGB')
        assert im.size==(3776,3642)
        green=runs(im,250); assert green==[[363,691],[1914,2244]]
        boxes=((361,0,692,280),(1913,0,2246,274))
        labels=[official_labels(im,box) for box in boxes]
        assert all(len(v)==7 and len(set(v))==7 for v in labels), "seven legible green-bar labels expected; inspect publisher original"
    pools={}
    for g in ('GSE12102','GSE17618','GSE17674'):
        for r in read_matrix(o.cache,g):
            if g=='GSE12102':
                if area_x(r)!='Metastatic_Tissue':
                    continue
            elif r['props'].get('state')!='Metastasis':
                continue
            assert r['gsm'] not in pools
            pools[r['gsm']]=(g,r)
    hashes=[]
    pub=[Counter(),Counter()]
    for i, group in enumerate(labels):
        tmp=[]
        for digit in group:
            gid='GSM'+digit
            assert gid in pools, 'compare OCR with original before assigning archive'
            g,r=pools[gid]
            f=o.cache/'cel'/r['url'].rsplit('/',1)[-1]
            get(f,r['url'],o.offline)
            tmp.append(h_file(f,raw=True))
            pub[i].update([g])
        hashes.append(tmp)
    sets=list(map(set,hashes))
    assert [len(x) for x in sets]==[7,7]
    assert len(sets[0]&sets[1])==7
    assert pub==[{'GSE12102':7},{'GSE17618':3,'GSE17674':4}]
    result={'original_embedded_PDF_width_height':[3776,3642],
            'green_bar_y':250,'green_bar_ranges_inclusive':green,
            'ocr_crop_A_and_B':[list(x) for x in boxes],
            'figure1_A_B_sources':pub,
            'paired_full_raw_CEL_count':len(sets[0]&sets[1]),
            'all_cross_pairs_equal_count':sum(a==b for a in hashes[0] for b in hashes[1]),
            'total_cross_pairs_tested':len(hashes[0])*len(hashes[1])}
    o.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    main()
