#!/usr/bin/env python3
"""Read the released archives from local cache; return aggregate overlap only."""
from collections import Counter, defaultdict
from itertools import combinations
import argparse,csv,hashlib,io,json,re,subprocess,tarfile
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter,shift

P=re.compile(r'((?:Case\s+|P)\d+)\s+(.+?)-(\d+)-(\d+)$')
def normalized(t):
    return re.sub(r'[^0-9a-z]','',t.lower())
def sha_file(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def stream(path):
    p=subprocess.Popen(['zstd','-dc',str(path)],stdout=subprocess.PIPE)
    with tarfile.open(fileobj=p.stdout,mode='r|') as tar:
        for f in tar:
            q=Path(f.name)
            if q.suffix.lower()=='.jpg':
                yield normalized(q.stem),q.parts[1],tar.extractfile(f).read()
    p.stdout.read()
    assert p.wait()==0

def hico(a,sigma=.9):
    return a-gaussian_filter(a,sigma)
def nc(a,b):
    a=a.ravel().astype('float64');b=b.ravel().astype('float64')
    a-=a.mean();b-=b.mean()
    if min(a.std(),b.std())<.4:return None
    return float(a.dot(b)/(np.linalg.norm(a)*np.linalg.norm(b)))
def tiny(a,b,dx,dy):
    px,py=round(dx),round(dy)
    b=shift(b,(dy-py,dx-px),order=1,mode='nearest',prefilter=False)
    x0,x1=max(0,px)+2,min(128,128+px)-2
    y0,y1=max(0,py)+2,min(128,128+py)-2
    return nc(a[y0:y1,x0:x1],b[y0-py:y1-py,x0-px:x1-px])

def native(a,b,dx,dy,di):
    x0,x1=max(0,dx)+3,min(1024,1024+dx)-3
    y0,y1=max(0,dy)+3,min(1024,1024+dy)-3
    u,v=a[y0:y1,x0:x1],b[y0-dy:y1-dy,x0-dx:x1-dx]
    assert u.shape==v.shape
    if di:return nc(hico(u),hico(v))
    return {'fraction_overlap':round((1024-abs(dx))*(1024-abs(dy))/1024**2,9),
            'native_equal_grayscale_fraction':round(float(np.mean(u==v)),9),
            'native_gray_mean_abs_error':round(float(np.abs(u-v).mean()),9),
            'native_highpass_r':round(nc(hico(u),hico(v)),9),
            'native_intensity_r':round(nc(u,v),9)}

def audit(cache):
    fpath=cache/'tcia-features.csv';zpath=cache/'tiles.tar.zst'
    zsha=sha_file(zpath);fsha=sha_file(fpath)
    assert zsha=='31fa6d04b3d38e037a41c86a0efa788b2fa2cb331b22a048cb88763784f240e0'
    assert fsha=='96fc6f3789a4ae14d536057d7db8b1353d20b0b2b94ce54b80e58ef5120281f6'
    with fpath.open(encoding='utf-8-sig') as f:
        fields={normalized(r['image.name']):(P.fullmatch(r['image.name']).groups(),r['classification']) for r in csv.DictReader(f)}
    groups=defaultdict(list);batches=defaultdict(set);jpegs=Counter();pixels=Counter();keys=set()
    for k,b,data in stream(zpath):
        assert k in fields and k not in keys
        keys.add(k)
        (g,s,x,y),label=fields[k];batches[b].add((g,s))
        im=Image.open(io.BytesIO(data)).convert('RGB')
        assert im.size==(1024,1024)
        jpegs[hashlib.sha256(data).digest()]+=1
        pixels[hashlib.sha256(im.tobytes()).digest()]+=1
        a=hico(np.array(im.convert('L').resize((128,128),Image.Resampling.BOX),dtype=np.float32))
        groups[(g,s)].append((k,b,label,int(x),int(y),a))
    assert len(keys)==len(fields)==1144 and len(batches)==2
    results={};selected=[]
    for scale in (1,2,4):
        o=[[],[]]
        for members in groups.values():
            for a,b in combinations(members,2):
                dx=(b[3]-a[3])/(8*scale);dy=(b[4]-a[4])/(8*scale)
                if abs(dx)>=128 or abs(dy)>=128 or (128-abs(dx))*(128-abs(dy))<128**2/4:continue
                for ii,xy in enumerate(((dx,dy),(dy,dx))):
                    r=tiny(a[-1],b[-1],*xy)
                    if r is not None:
                        o[ii].append(r)
                        if scale==1 and ii==0 and r>.90:selected.append((a,b,r))
        results[str(scale)]={n:{'n':len(l),'max':round(max(l),9) if l else None,
                             'counts_r_gt_0p80_0p90_0p95':[sum(x>t for x in l) for t in (.8,.9,.95)]}
                             for n,l in zip(('xy','transposed'),o)}
    todo={a[0] for x,y,_ in selected for a in (x,y)}
    A={}
    for k,b,data in stream(zpath):
        if k in todo:
            A[k]=np.array(Image.open(io.BytesIO(data)).convert('L'),dtype=np.float32)
    seen={}
    promoted=[]
    for a,b,r in selected:
        dx=b[3]-a[3];dy=b[4]-a[4]
        u,v=A[a[0]],A[b[0]]
        d=native(u,v,dx,dy,False)
        shifted=[native(u,v,dx+i,dy+j,True) for i,j in ((24,0),(-24,0),(0,24),(0,-24))]
        d['shifted_negative_control_max_highpass_r']=round(max(x for x in shifted if x is not None),9)
        d['thumbnail_highpass_r']=round(r,9)
        d['same_archive_batch']=(a[1]==b[1])
        d['different_published_tile_labels']=(a[2]!=b[2])
        d['passes_native_r_gt_0p85_and_shift_lt_0p50']=(d['native_highpass_r']>.85 and d['shifted_negative_control_max_highpass_r']<.50)
        promoted.append(d)
    a,b=list(batches.values())
    confirmed=[d for d in promoted if d['passes_native_r_gt_0p85_and_shift_lt_0p50']]
    interesting=[d for d in confirmed if d['different_published_tile_labels']]
    return {'assets_archive_sha256':zsha,'official_feature_table_sha256':fsha,
            'joined_tiles':len(keys),'jpeg_byte_duplicate_groups':sum(n>1 for n in jpegs.values()),
            'decoded_rgb_pixel_duplicate_groups':sum(n>1 for n in pixels.values()),
            'official_folder_tile_counts':sorted(Counter(x[1] for g in groups.values() for x in g).values()),
            'filename_parent_stems':len(groups),'share_stems_between_archive_folders':len(a&b),
            'share_patient_groups_between_archive_folders':len({i[0] for i in a}&{i[0] for i in b}),
            'thumbnail_screen':results,
            'native_candidate_pairs':len(promoted),'native_supported_pairs':len(confirmed),
            'native_supported_pairs_cross_archive_folders':sum(not d['same_archive_batch'] for d in confirmed),
            'native_supported_pairs_with_distinct_tile_labels':len(interesting),
            'summary_ranges_for_supported_pairs':{
                k:[min(d[k] for d in confirmed),max(d[k] for d in confirmed)] if confirmed else None
                for k in ('fraction_overlap','native_intensity_r','native_highpass_r','shifted_negative_control_max_highpass_r','native_gray_mean_abs_error')},
            'ranges_for_supported_pairs_with_distinct_tile_labels':{
                k:[min(d[k] for d in interesting),max(d[k] for d in interesting)] if interesting else None
                for k in ('fraction_overlap','native_intensity_r','native_highpass_r','shifted_negative_control_max_highpass_r','native_gray_mean_abs_error')}}

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=Path,required=True)
    args=ap.parse_args()
    print(json.dumps(audit(args.cache),indent=2,sort_keys=True))
