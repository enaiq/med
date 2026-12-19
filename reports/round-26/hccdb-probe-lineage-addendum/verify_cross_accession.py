#!/usr/bin/env python3
"""GEO filter and partially verified overlap. All results are aggregate."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv,gzip,hashlib,io,json
from pathlib import Path
from urllib.request import Request,urlopen
import numpy as np

HERE=Path(__file__).resolve().parent
CEL_BUNDLE_SHA256='1e44867caa8ea35cee3fa601325bb49378a5c1f8f6ca13366b8c3298da720efc'


def load(name, manifest, path):
    sig=manifest[name]
    if path:
        b=(path/name).read_bytes()
    else:
        with urlopen(Request(sig['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=145) as r:b=r.read(sig['n_bytes']+1)
    if len(b)!=sig['n_bytes'] or hashlib.sha256(b).hexdigest()!=sig['sha256']:
        raise ValueError(f'Public snapshot differs: {name}')
    return b


def model_map(data):
    out=defaultdict(list);head=None
    for row in io.StringIO(data.decode('utf-8-sig')):
        if row.startswith('ID\t') and 'RosettaGeneModelID' in row:
            head=next(csv.reader([row],delimiter='\t'))
            continue
        if head and not row.startswith(('!','#','^')):
            r=next(csv.reader([row],delimiter='\t'))
            if len(r)!=len(head):continue
            d=dict(zip(head,r));k=d['RosettaGeneModelID'].strip()
            if k and k not in ('NA','-','0','---'):out[k].append(d['ID'])
    return out


def read_matrix(data, mapping):
    out={}; labels={}; ns=0; stage=0
    with gzip.open(io.BytesIO(data),'rt') as r:
        for line in r:
            if stage==0:
                if line.startswith(('!Sample_geo_accession','!Sample_supplementary_file','!Sample_characteristics_ch1')):
                    f,*v=next(csv.reader([line],delimiter='\t'))
                    if f!='!Sample_characteristics_ch1':labels[f]=v
                    elif v[0].startswith('tissue:'):labels['tissue']=[x.split(':',1)[1].strip().lower() for x in v]
                if line.startswith('!series_matrix_table_begin'):stage=1
            elif stage==1:
                ns=len(line.strip().split('\t'))-1;stage=2
            elif line.startswith('!series_matrix_table_end'):break
            else:
                k,_,val=line.partition('\t');k=k.strip('"')
                if k in mapping:
                    a=np.fromstring(val.replace('"','').strip(),sep='\t',dtype=np.float64)
                    if len(a)==ns:out[mapping[k]]=a
    return out,labels


def transformed(data, tissues):
    v=np.log2(np.maximum(data,1e-9))
    adj=np.array([('non-tumor' in x or 'non_tumor' in x or 'non tumor' in x) for x in tissues])
    v = v-np.mean(v[:,adj],axis=1,keepdims=True)
    v = v-np.mean(v,axis=0,keepdims=True)
    return v / np.maximum(np.linalg.norm(v,axis=0,keepdims=True),1e-9)


def raw(path,name,url):
    if path: b=(path/name).read_bytes()
    else:
        url=url.replace('ftp://','https://',1)
        if not url.startswith('https://ftp.ncbi.nlm.nih.gov/'):
            raise ValueError('GEO does not list an official public CEL link')
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:b=r.read(28000001)
    if len(b)>28000000:raise ValueError('Raw source exceeds bounded read')
    ung=gzip.decompress(b)
    return hashlib.sha256(b).digest(),hashlib.sha256(ung).digest(),len(ung),ung


def main():
    p=argparse.ArgumentParser();p.add_argument('--source-dir',type=Path); opt=p.parse_args()
    manifest=json.loads((HERE/'cross-accession-sources.json').read_text())
    with ThreadPoolExecutor(max_workers=4) as e:
        data=dict(zip(manifest,e.map(lambda name:load(name,manifest,opt.source_dir),manifest)))
    X=model_map(data['gpl6793.geo']);Y=model_map(data['gpl10687.geo'])
    keys=sorted((k for k in X.keys()&Y.keys() if len(X[k])==len(Y[k])==1),
                key=lambda k:hashlib.sha256(k.encode()).hexdigest())
    A,a=read_matrix(data['gse22058-matrix.gz'],{X[k][0]:k for k in keys})
    B,b=read_matrix(data['gse25097-matrix.gz'],{Y[k][0]:k for k in keys})
    J=[k for k in keys if k in A and k in B]
    v=np.array([A[k] for k in J]);w=np.array([B[k] for k in J])
    ok=np.all(np.isfinite(v),axis=1)&np.all(np.isfinite(w),axis=1)&(np.std(v,axis=1)>1e-9)&(np.std(w,axis=1)>1e-9)
    x=transformed(v[ok],a['tissue']);y=transformed(w[ok],b['tissue'])
    r=x.T@y; b1=np.argmax(r,axis=1);top=np.max(r,axis=1); order=np.argsort(top)
    select=[int(order[0]),int(order[len(order)//2]),int(order[-1])]
    qs=[(i,int(b1[i]),l) for i,l in zip(select,('lowest','middle','highest'))]
    qs.append((select[-1],int(np.argsort(r[select[-1]])[-2]),'highest_runner_up_control'))
    def pair(item):
        k,(i,j,label)=item
        u=raw(opt.source_dir,f'optional-run-{k}-first.cel.gz',a['!Sample_supplementary_file'][i])
        v=raw(opt.source_dir,f'optional-run-{k}-second.cel.gz',b['!Sample_supplementary_file'][j])
        return label,u[1],v[1],{'correlation':round(float(r[i,j]),9),'gzip_whole_bytes_equal':u[0]==v[0],
                      'decompressed_CEL_byte_for_byte_equal':u[3]==v[3],
                      'decompressed_CEL_whole_bytes_equal_by_sha256':u[1]==v[1],
                      'decompressed_CEL_lengths_equal':u[2]==v[2]}
    with ThreadPoolExecutor(max_workers=4) as e: packed=list(e.map(pair,enumerate(qs)))
    blob=hashlib.sha256()
    for label, one, two, stat in packed:
        blob.update(one)
        blob.update(two)
    if blob.hexdigest()!=CEL_BUNDLE_SHA256:
        raise ValueError('Public decompressed CEL inputs differ from the frozen aggregate')
    check={label:stats for label,one,two,stats in packed}
    cat=json.loads(data['hcc-catalog.json'])['result']
    used={f['dataset']:f['metaDiff'] for f in cat if f['dataset'] in ('HCCDB1','HCCDB3')}
    print(json.dumps({'frozen_decompressed_CEL_bundle_sha256':CEL_BUNDLE_SHA256,
          'common_one_to_one_raw_probe_models':len(keys),
          'valid_standardized_comparison_probe_models':int(np.sum(ok)),
          'GSE22058_sources':r.shape[0],'GSE25097_sources':r.shape[1],
          'distinct_GSE25097_top_candidates':len(set(b1)),
          'top_candidate_median_R':round(float(np.median(top)),9),
          'top_candidate_tissue_class_agrees':int(sum(('tumor' in a['tissue'][i] and 'non-tumor' not in a['tissue'][i])
                    ==(b['tissue'][j]=='tumor liver') for i,j in enumerate(b1))),
          'HCCDB_catalogue_metaDiff_flags':used,'raw_checked_pairs':check},indent=2,sort_keys=True))
if __name__=='__main__':main()
