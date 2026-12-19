#!/usr/bin/env python3
"""Fixed bounded noncryptographic RNG check of public source-data summaries."""
import argparse, collections, csv, hashlib, itertools, json, math, random
from pathlib import Path
import numpy as np
import openpyxl
from openpyxl.utils import get_column_letter
from openpyxl.utils.cell import coordinate_to_tuple
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from scipy.special import ndtri
from scipy.spatial import cKDTree
SEEDS=sorted(set(range(200)) | set(range(2020,2027)) | {666,888,1234,12345,5489})
K=14; LAST_OFFSET=256; FILTER_DIM=6; TOL=1e-8
def streams(seed):
    for family,fn in (("NP-MT19937",np.random.RandomState),("NP-PCG64",np.random.default_rng)):
        for dist in ("normal","uniform"):
            yield (family,dist,getattr(fn(seed),dist)(size=LAST_OFFSET+K))
    for dist in ("uniform","gauss","normalvariate"):
        g=random.Random(seed)
        fn={"uniform":g.random,"gauss":lambda:g.gauss(0,1),"normalvariate":lambda:g.normalvariate(0,1)}[dist]
        yield ("PY-MT19937",dist,np.array([fn() for _ in range(LAST_OFFSET+K)]))
    v=seed
    for _ in range(51): v=(69069*v+1)&0xffffffff
    state=[]
    for _ in range(624):
        v=(69069*v+1)&0xffffffff
        state.append(v)
    r=np.random.RandomState()
    r.set_state(("MT19937",np.array(state,dtype=np.uint32),624,0,0.0))
    u=r.randint(0,2**32,size=2*(K+LAST_OFFSET),dtype=np.uint32).astype(float)/2**32
    yield "R-MT19937","uniform",u[:K+LAST_OFFSET]
    yield "R-MT19937","normal-inversion",ndtri((np.floor(2**27*u[::2])+u[1::2])/2**27)
def normalize(x):
    y=x/np.max(np.abs(x),axis=-1,keepdims=True)
    y-=np.mean(y,axis=-1,keepdims=True)
    y/=np.linalg.norm(y,axis=-1,keepdims=True)
    return y*np.where(y[...,0,None]<0,-1,1)
def build():
    p=[]; meta=[]
    for seed in SEEDS:
        for g,d,w in streams(seed):
            p.append(normalize(np.lib.stride_tricks.sliding_window_view(w,K)))
            meta.extend((g,d,seed,j) for j in range(LAST_OFFSET+1))
    q=np.concatenate(p)
    return q,meta,cKDTree(q[:,:FILTER_DIM])
def hits(items,q,meta,tree):
    if not items: return []
    y=normalize(np.array([w for _,w in items],dtype=float))
    found=[]
    for i,js in enumerate(tree.query_ball_point(y[:,:FILTER_DIM],TOL,workers=1)):
        for j in js:
            err=float(np.linalg.norm(y[i]-q[j]))
            if err<=TOL:
                found.append(dict(location=items[i][0],family_distribution_seed_offset=meta[j],normalized_L2=err))
    return found
def num(x): return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)
def loc(sh,axis,i,j):
    a,b=(i,j) if axis=='row' else (j,i)
    return (sh,axis,f"{get_column_letter(b+1)}{a+1}",f"{get_column_letter(b+(K if axis=='row' else 1))}{a+(K if axis=='col' else 1)}")
def actual_extent(path, xml_path):
    extent=[0,0]
    with ZipFile(path) as z:
        with z.open(xml_path) as f:
            for _,node in ET.iterparse(f,events=("end",)):
                if node.tag.endswith("}c"):
                    if any(node.find("{*}"+k) is not None for k in ("v","is","f")):
                        row,col=coordinate_to_tuple(node.get("r"))
                        extent[0]=max(extent[0],row); extent[1]=max(extent[1],col)
                    node.clear()
                if node.tag.endswith("}row"):
                    node.clear()
    return tuple(extent)
def mat_iter(path):
    if path.suffix.lower()=='.csv':
        with path.open(encoding='utf-8-sig',newline='') as f:
            def convert(x):
                try: return float(x)
                except ValueError: return None
            data=[[convert(x) for x in r] for r in csv.reader(f)]
        yield path.name, data, False, None
    else:
        w=openpyxl.load_workbook(path,read_only=True,data_only=True)
        for s in w:
            change=None
            if s.max_row and s.max_column and s.max_row*s.max_column>2_000_000:
                nr,nc=actual_extent(path,s._worksheet_path)
                change={"sheet":s.title,"declared":[s.max_row,s.max_column],"actual":[nr,nc]}
                if nr*nc>2_000_000:
                    yield s.title, [], True,change
                    continue
                data=list(s.iter_rows(min_row=1,min_col=1,max_row=nr,max_col=nc,values_only=True)) if nr and nc else []
            else:
                data=list(s.values)
            yield s.title,data,False,change
def run(path,q,meta,tree):
    controls=[]; extents=[]; pending=[]; out=[]; nall=nelg=nn=ns=0
    for sh,mat,ex,ext in mat_iter(path):
        ns+=1
        if ext: extents.append(ext)
        if ex: controls.append(sh); continue
        nn+=sum(num(x) for r in mat for x in r)
        for axis, lines in (('row',mat),('col',itertools.zip_longest(*mat,fillvalue=None))):
            for i,r in enumerate(lines):
                for is_numeric,lst in itertools.groupby(enumerate(r), key=lambda z:num(z[1])):
                    if not is_numeric:continue
                    run=list(lst)
                    if len(run)<K:continue
                    st=run[0][0]
                    vs=tuple(x for _,x in run)
                    nall+=len(vs)-K+1
                    for j in range(len(vs)-K+1):
                        x=vs[j:j+K]
                        if len(set(x))<11 or sum(v!=int(v) for v in x)<8 or not any(a>b for a,b in zip(x,x[1:])) or not any(a<b for a,b in zip(x,x[1:])):
                            continue
                        nelg+=1; pending.append((loc(sh,axis,i,st+j),x))
                        if len(pending)>=4096:
                            out.extend(hits(pending,q,meta,tree)); pending.clear()
    out.extend(hits(pending,q,meta,tree))
    return dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),sheets=ns,large_declared_sheet_skip=controls,declared_vs_actual_extents=extents,numeric=nn,windows=nall,eligible=nelg,hits=out)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('files',nargs='+',type=Path);p.add_argument('--output',required=True,type=Path);arg=p.parse_args()
    q,m,t=build()
    pos=[((f,d),1.37+2.82*x[7:7+K]) for f,d,x in streams(42)]
    a=hits(pos,q,m,t)
    assert sum(row['family_distribution_seed_offset'][2:]==(42,7) and row['location']==row['family_distribution_seed_offset'][:2] for row in a)==9
    rng_outside=np.random.default_rng(63791)
    outside=hits([(('unindexed PCG64 family seed',i),rng_outside.normal(size=K)) for i in range(512)],q,m,t)
    assert len(outside)==0
    out=[]
    for p in arg.files:
        d=run(p,q,m,t);out.append(d);print(p.name,d['numeric'],d['eligible'],len(d['hits']),d['large_declared_sheet_skip'],d['hits'][:2],flush=True)
    arg.output.write_text(json.dumps(dict(seeds=SEEDS,library_size=len(m),length=K,last_offset=LAST_OFFSET,tolerance=TOL,positive_controls=a,
        excluded_seed_examples=dict(seed=63791,windows=512,hits=len(outside)),files=out),ensure_ascii=False,indent=2)+'\n')
if __name__=='__main__':main()
