#!/usr/bin/env python3
"""Read official KiTS19 training masks, output only volumes and label inventories."""
import sys, hashlib, struct, urllib.request, io, gzip, collections, re, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
API='https://api.github.com/repos/neheller/'
RAW='https://raw.githubusercontent.com/neheller/'
PIN={19:'456b293435b25303bbc7995f094f83a0afdff0eb',21:'04728e4b3026922303b0de46de32c890434e157c',23:'c1088353084c17b8882a11db71429e7c022b7785'}
def get(u):
    for _ in range(3):
        try:
            rq=urllib.request.Request(u,headers={'User-Agent':'public-ct-label-audit'})
            with urllib.request.urlopen(rq,timeout=22) as r:return r.read()
        except (OSError,TimeoutError) as e:last=e
    raise RuntimeError(u) from last
def ref(repo, branch):
    s=json.loads(get(API+repo+'/git/ref/heads/'+branch))
    return s['object']['sha']
def tree(repo, commit):
    s=json.loads(get(API+repo+'/git/trees/'+commit+'?recursive=1'))
    if s['truncated']:raise ValueError('incomplete official Git tree')
    return s
def labels_only(b):
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as h:
        header=h.read(352)
        e='<' if struct.unpack_from('<i',header)[0]==348 else '>'
        assert struct.unpack_from(e+'i',header)[0]==348
        n=struct.unpack_from(e+'8h',header,40)
        typ=struct.unpack_from(e+'h',header,70)[0]
        data_offset,sl,ic=struct.unpack_from(e+'fff',header,108)
        assert n[0]==3 and data_offset>=352 and sl in (0.,1.) and ic==0.
        dt=np.dtype(e+{2:'u1',4:'i2',8:'i4',256:'i1',512:'u2',768:'u4'}[typ])
        h.read(int(data_offset)-352)
        out=set()
        count=0
        zlen=n[1]; tumor=np.zeros(zlen,dtype=bool); kidney=np.zeros(zlen,dtype=bool); carry=b''
        while 1:
            t=h.read(8*1024*1024)
            if not t:break
            t=carry+t
            cut=(len(t)//(zlen*dt.itemsize))*zlen*dt.itemsize
            carry=t[cut:]
            a=np.frombuffer(t,dtype=dt,count=cut//dt.itemsize)
            if a.size==0:continue
            zx=a.reshape(-1,zlen)
            tumor|=(zx==2).any(axis=0)
            kidney|=(zx==1).any(axis=0)
            count+=len(a)
            lo,hi=int(a.min()),int(a.max())
            if lo>=0 and hi<=3:
                out.update(k for k in range(lo,hi+1) if k not in out and (a==k).any())
            else:
                out.update(np.unique(a).tolist())
        assert not carry and count==int(np.prod(n[1:4])),(count,n)
        return {'nvox':count,'shape':list(n[1:4]),'label_codes':sorted(out),'axial_slices':zlen,'tumor_positive_axial_slices':int(tumor.sum()),'kidney_positive_axial_slices':int(kidney.sum()),'zooms':list(struct.unpack_from(e+'8f',header,76)[1:4])}
def aliases(q,pat):
    return {m.group(1):row for row in q['tree'] if row['type']=='blob' and (m:=re.fullmatch(pat,row['path']))}
def run():
    specs={19:('kits19','master',r'data/(case_\d{5})/segmentation\.nii\.gz'),
           21:('kits21','master',r'kits21/data/(case_\d{5})/aggregated_MAJ_seg\.nii\.gz'),
           23:('kits23','main',r'dataset/(case_\d{5})/segmentation\.nii\.gz')}
    def registry(pair):
        y,(repo,br,pat)=pair
        rev=PIN[y]
        t=tree(repo,rev)
        return y,(repo,rev,t['sha'],aliases(t,pat))
    with ThreadPoolExecutor(3) as x:reg=dict(x.map(registry,specs.items()))
    tuples={i:dict(repo=m[0],branch_commit=m[1],tree_sha=m[2],n_segmentation_paths=len(m[3])) for i,m in reg.items()}
    keys={y:set(a[3]) for y,a in reg.items()}
    tuples['case_key_intersections']={'19_inside_21':len(keys[19]&keys[21]),'19_inside_23':len(keys[19]&keys[23]),
       '21_inside_23':len(keys[21]&keys[23]),
       'old_official_19_90_test_in_new_21_mask_pool':sum(f'case_{k:05}' in keys[21] for k in range(210,300)),
       'old_official_19_90_test_in_new_23_mask_pool':sum(f'case_{k:05}' in keys[23] for k in range(210,300))}
    req=[(19,key) for key in sorted(keys[19])]
    req+= [(y,f'case_{i:05}') for i in (0,5,9,49,89,129,169,209,210,299) for y in (21,23) if f'case_{i:05}' in keys[y]]
    if len(sys.argv)>1:req=req[:int(sys.argv[1])]
    def task(arg):
        y,k=arg
        repo,rev,_,r=reg[y]
        entry=r[k]; u=f"{RAW}{repo}/{rev}/{entry['path']}"
        try:
            b=get(u)
            sha_git=hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
            assert sha_git==entry['sha'] and len(b)==entry['size']
            return dict(release=y,public_case_key=k,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),**labels_only(b))
        except Exception as e:
            return dict(release=y,public_case_key=k,error_type=type(e).__name__)
    with ThreadPoolExecutor(10) as x: rows=list(x.map(task,req))
    def count(n):
        a=[r for r in rows if r['release']==n and 'label_codes' in r]
        return dict(downloaded=len(a),unique_labels=sorted(set(k for r in a for k in r['label_codes'])),
              label_occurrences=dict(sorted(collections.Counter(k for r in a for k in r['label_codes']).items())),
              total_voxels=sum(r['nvox'] for r in a),
              axial_slices=sum(r['axial_slices'] for r in a),
              tumor_positive_axial_slices=sum(r['tumor_positive_axial_slices'] for r in a),
              kidney_positive_axial_slices=sum(r['kidney_positive_axial_slices'] for r in a),
              errors=sum(r['release']==n and 'error_type' in r for r in rows))
    print(json.dumps(dict(sources=tuples,summary={y:count(y) for y in reg},rows=rows),indent=2))
if __name__=='__main__':run()
