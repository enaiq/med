#!/usr/bin/env python3
"""Count MIAS labels from the author's PDF in the Cambridge original ZIP.
Requires Poppler pdftotext. HTTP partial downloads avoid copying any PGM file.
"""
from urllib.request import Request, urlopen
from collections import Counter, defaultdict
from pathlib import PurePosixPath
from hashlib import sha256
import json, re, subprocess, zipfile

class RemoteZip:
    def __init__(self,url,size):
        self.url=url;self.size=size;self.pos=0;self.blocks={};self.network_bytes=0
    def tell(self):
        return self.pos
    def seekable(self):
        return True
    def seek(self, offset, whence=0):
        self.pos=offset+(self.pos if whence==1 else self.size if whence==2 else 0)
        if self.pos<0:
            raise ValueError('negative position')
        return self.pos
    def read(self, want=-1):
        end=min(self.size,self.pos+want) if want>=0 else self.size
        if self.pos>=end:return b''
        start=self.pos
        n=262144
        assert end-start<10*n, 'Select only the archive catalogue and truth files'
        buf=[]
        while self.pos<end:
            block=self.pos//n;lo=block*n;hi=min(lo+n,self.size)
            if block not in self.blocks:
                for _ in range(3):
                    try:
                        h={'Range':f'bytes={lo}-{hi-1}','User-Agent':'Mozilla/5.0 appendix-replication','Accept-Encoding':'identity'}
                        with urlopen(Request(self.url,headers=h),timeout=18) as r:
                            if r.status!=206 or r.headers['Content-Range']!=f'bytes {lo}-{hi-1}/{self.size}':
                                raise OSError('unexpected Content-Range')
                            b=r.read()
                        if len(b)!=hi-lo:raise OSError('truncated Content-Range')
                        break
                    except OSError as ex:
                        fail=ex
                else:
                    raise RuntimeError('official archive block unavailable') from fail
                self.blocks[block]=b;self.network_bytes+=len(b)
            stop=min(end,hi)
            buf.append(self.blocks[block][self.pos-lo:stop-lo])
            self.pos=stop
        out=b''.join(buf)
        assert len(out)==end-start
        return out

URL='https://api.repository.cam.ac.uk/server/api/core/bitstreams/5960ab2b-5ea2-4db1-96ac-15b3605e7485/content'
SIZE=1617327652
PDF='MIASDBv1.21/00README.pdf'
def main():
    remote=RemoteZip(URL,SIZE)
    with zipfile.ZipFile(remote) as z:
        files={PurePosixPath(x).stem.lower() for x in z.namelist() if x.lower().endswith('.pgm')}
        b=z.read(PDF)
    pdftxt=subprocess.run(['pdftotext','-layout','-','-'],input=b,capture_output=True,check=True).stdout.decode('utf-8')
    labels=defaultdict(set); types=defaultdict(set); row_types=Counter(); row_sev=Counter()
    for line in pdftxt.splitlines():
        m=re.match(r'^\s*(mdb\d{3}[lr][smlx])\s+([DGF])\s+(NORM|CALC|CIRC|SPIC|MISC|ARCH|ASYM)\b(?:\s+([BM])\b)?',line,re.I)
        if not m:continue
        ref,_,kind,state=m.groups()
        kind=kind.upper();state=state or 'N'
        assert (kind=='NORM')==(state=='N'), 'Table label misses severity'
        labels[ref.lower()].add(state)
        types[ref.lower()].add(kind)
        row_types[kind]+=1;row_sev[state]+=1
    assert len(files)==322 and set(labels)==files
    c=Counter('/'.join(sorted(v)) for v in labels.values())
    print(json.dumps({'archive':URL,'zip_bytes':SIZE,'author_truth_PDF':PDF,'pdf_bytes':len(b),
                     'pdf_sha256':sha256(b).hexdigest(),'range_bytes_downloaded':remote.network_bytes,
                     'number_of_deposited_pgm_images':len(files),'truth_annotation_rows':sum(row_sev.values()),
                     'truth_by_annotation_rows':dict(sorted(row_sev.items())),
                     'truth_by_unique_film':dict(sorted(c.items())),
                     'unique_films_with_any_malignant':sum('M' in v for v in labels.values()),
                     'unique_films_with_any_benign':sum('B' in v for v in labels.values()),
                     'lesion_types_by_unique_film':dict(sorted(Counter('/'.join(sorted(x)) for x in types.values()).items())),
                     'lesion_types_by_annotation':dict(sorted(row_types.items())),
                     'published_MIAs_benign_malignant':[207,85]},indent=2,ensure_ascii=False))
if __name__=='__main__':
    main()
