#!/usr/bin/env python3
"""Compare fixed archived 160 training-prefix candidates with smaller test tails."""
import argparse,collections,hashlib,io,json,re
from PIL import Image
import numpy as np
p=argparse.ArgumentParser()
p.add_argument("rar")
p.add_argument("--per-label",type=int,default=1500)
a=p.parse_args()
pat=re.compile(rb"GasHisSDB/(80|120|160)/(Normal|Abnormal)/(Normal|Abnormal)-(\d+)\.png")
totals={160:{"Normal":20160,"Abnormal":13124},120:{"Normal":40460,"Abnormal":24801},80:{"Normal":87500,"Abnormal":59151}}
def vi(f):
    p=x=0
    while True:
        q=f.read(1)[0]; x|=(q&127)<<p
        if q<128:return x
        p+=7
def sig(q):
    t=q.transpose(1,0,2)
    o=(q,q[::-1],q[:,::-1],q[::-1,::-1],t,t[::-1],t[:,::-1],t[::-1,::-1])
    an=[z[:3,:3].tobytes() for z in o]; lo=min(an)
    return min(hashlib.sha256(x.tobytes()).digest() for r,x in zip(an,o) if r==lo)
def textured(x):
    y=x[::8,::8].astype(np.int16)
    return np.ptp(y,axis=(0,1)).max()>35 and y.std(axis=(0,1)).max()>6
patch=collections.defaultdict(dict)
crop=collections.defaultdict(lambda:collections.defaultdict(list))
ct=collections.Counter()
compressed=collections.Counter()
with open(a.rar,"rb",buffering=2**20) as r:
    assert r.read(8)==b"Rar!\x1a\x07\x01\x00"
    while r.read(4):
        h=io.BytesIO(r.read(vi(r)))
        typ,fl=vi(h),vi(h)
        if fl&1:vi(h)
        n=vi(h) if fl&2 else 0
        if typ!=2:
            r.seek(n,1);continue
        ff,un,attr=vi(h),vi(h),vi(h)
        if ff&2:h.read(4)
        if ff&4:h.read(4)
        comp,os,sz=vi(h),vi(h),vi(h)
        name=h.read(sz)
        m=pat.fullmatch(name)
        if not m:
            r.seek(n,1);continue
        d,b=int(m[1]),m[2].decode()
        idx=int(m[4]);N=totals[d][b]
        keep=(idx<=a.per_label) if d==160 else (idx>N-a.per_label)
        if not keep:
            r.seek(n,1);continue
        if n!=un or (comp>>7)&7:
            compressed[(d,b)]+=1
            r.seek(n,1)
            continue
        im=np.asarray(Image.open(io.BytesIO(r.read(n))).convert('RGB'))
        assert im.shape==(d,d,3)
        ct[(d,b)]+=1
        if d==160:
            for small in (80,120):
                for y in (0,d-small):
                    for x in (0,d-small):
                        q=im[y:y+small,x:x+small]
                        if textured(q):
                            g=sig(q);crop[small][g].append((b,idx,y,x))
        elif textured(im):
            patch[d][(b,idx)]=sig(im)
assert all(ct[d,b]+compressed[d,b]==a.per_label for d,bc in totals.items() for b in bc),ct
out={}
for d in (80,120):
    links=[]
    for (l,i),h in patch[d].items():
        if h in crop[d]:
            links.append((l,i,h,crop[d][h]))
    out[str(d)]={
      "smaller_exactly_contained_rows":len(links),
      "distinct_larger_rows":len({(l,n) for _,_,_,vv in links for l,n,_,_ in vv}),
      "candidate_pairs":sum(len(v) for _,_,_,v in links),
      "opposite_label_pairs":sum(b!=l for b,_,_,v in links for l,*_ in v),
      "examples":[{"smaller":[d,b,i],"larger":[160,*v[0][:2]],"offset_yx":list(v[0][2:]),"rgb_d4_sha256":h.hex()} for b,i,h,v in links[:4]],
    }
print(json.dumps({
 "selection_each_label":a.per_label,
 "scope":"ordinal 1..L source PNGs for 160; final L ordinal source PNGs for each smaller size",
 "crop_grid":"four corner placements on 160; exact RGB after any right-angle rotation/reflection, fixed texture check",
 "scanned":{str(k[0])+"/"+k[1]:v for k,v in ct.items()},
 "compressed_members_skipped":{str(k[0])+"/"+k[1]:v for k,v in compressed.items()},
 "cross":out},indent=2,sort_keys=True))
