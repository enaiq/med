#!/usr/bin/env python3
"""Verify the Figshare ZIP directory, then enumerate slide-split overlap."""
import argparse
import io
import json
import re
import subprocess
import tempfile
import unicodedata
import urllib.request
import zipfile
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
url="https://ndownloader.figshare.com/files/39640159"
size=39365931382
class HTTPRange(io.RawIOBase):
 def __init__(self): self.pos=0; self.range_cache=None
 def seekable(self): return True
 def readable(self): return True
 def tell(self): return self.pos
 def seek(self,offset,whence=io.SEEK_SET):
  self.pos=offset if whence==io.SEEK_SET else (self.pos+offset if whence==io.SEEK_CUR else size+offset)
  if self.pos<0: raise ValueError(self.pos)
  return self.pos
 def _readrange(self,start,end):
  assert 0<=start<=end<size and end-start<8*1024*1024
  with urllib.request.urlopen(urllib.request.Request(url,headers={"Range":f"bytes={start}-{end}"}),timeout=40) as res:
   if res.status!=206 or res.headers.get("Content-Range")!=f"bytes {start}-{end}/{size}":raise RuntimeError((res.status,res.headers.get("Content-Range")))
   b=res.read(end-start+2)
   assert len(b)==end-start+1
   return b
 def read(self,n=-1):
  if n==-1:n=size-self.pos
  if n<=0 or self.pos>=size:return b""
  start=self.pos;end=min(start+n-1,size-1)
  if self.range_cache is None or not (self.range_cache[0]<=start<=end<=self.range_cache[1]):
   x,y=(max(0,end-262143),end) if end>=size-262144 else (start,end)
   self.range_cache=(x,y,self._readrange(x,y))
  x,y,b=self.range_cache
  self.pos=end+1
  return b[start-x:end-x+1]

papers = {
 "sophie_source":"https://www.nature.com/articles/s41597-023-02585-2.pdf",
 "melan_dx":"https://www.nature.com/articles/s41746-026-02357-3.pdf",
}
pinned_sha = {
 "sophie_source":"2828b008eef5857147827aa83797a85394f9b6e13b6a59a567ef134c15f8f53e",
 "melan_dx":"1ef40343df28a44b7465df9f6a509e790d7930219e4bc9b82d1fd7c080fa0f39",
}

def source_checks(paths,td):
    for key,fp in paths.items():
        if fp is None:
            fp=td/(key+".pdf")
            with urllib.request.urlopen(papers[key],timeout=60) as f:
                fp.write_bytes(f.read(20*1024*1024))
        d=hashlib.sha256(fp.read_bytes()).hexdigest()
        assert d==pinned_sha[key],(key,d)
        p=13 if key=="melan_dx" else 3
        raw=subprocess.check_output(["pdftotext","-f",str(p),"-l",str(p),"-raw",str(fp),"-"],text=True)
        norm=" ".join(unicodedata.normalize("NFKC",raw).split())
        if key=="melan_dx":
            assert all(k in norm for k in ["dataset containing 51 WSIs","(20 slides)","(31 slides)","five times","0.951 ROC AUC","0.890 accuracy"])
        else:
            assert all(k in norm for k in ["61 H&E slides from 58 patients","diagnosed as SN, 18 as SM, and 10","SM_0015A","SM_0015B","SM_0016A","SM_0016B","SM_0016C"])

def by_class(fp):
    d={k:Counter() for k in ("SN","SM","STUMP")}
    with zipfile.ZipFile(fp) as z:
        files=z.infolist()
        for row in files:
            name=row.filename.rpartition("/")[2]
            if not name.lower().endswith(".tif"):
                continue
            p=re.fullmatch(r"(SN|SM|STUMP)_(\d+)([A-Z]?)\.tif",name)
            assert p
            d[p.group(1)][p.group(2)]+=1
    # Publish aggregates, not patient keys or specimen filenames.
    out={k:{"slides":sum(c.values()),"patients":len(c),
            "slides_per_patient_histogram":dict(sorted(Counter(c.values()).items()))} for k,c in d.items()}
    assert [(x["slides"],x["patients"]) for x in out.values()]==[(30,30),(21,18),(10,10)]
    return out,len(files)

def exact_split(n,m,clusters,other_test=0):
    assert clusters==[2,3]
    z=comb(n,m)
    distribution=Counter()
    for i in range(3):
        for j in range(4):
            r=m-i-j
            if not 0<=r<=n-5:continue
            multiplicity=comb(2,i)*comb(3,j)*comb(n-5,r)
            overlaps=(0<i<2)+(0<j<3)
            shared_test_slides=(i if 0<i<2 else 0)+(j if 0<j<3 else 0)
            unique_test_patients=m+other_test-max(0,i-1)-max(0,j-1)
            distribution[(overlaps,shared_test_slides,unique_test_patients)]+=multiplicity
    assert sum(distribution.values())==z
    p=Fraction(sum(v for (a,b,c),v in distribution.items() if a>0),z)
    e=Fraction(sum(b*v for (a,b,c),v in distribution.items()),z)
    return {
        "slides_randomly_assigned":n,"test_slides_among_these":m,
        "additional_test_slides_from_independent_single_slide_cases":other_test,
        "population_of_splits":z,"p_any_test_train_same_patient_exact":str(p),
        "p_any_per_split":float(p),"p_any_across_five_independent_splits":float(1-(1-p)**5),
        "expected_number_of_test_slides_from_training_patients":float(e),
        "distribution":[{"crossed_patients":a,"test_slides_from_training_patients":b,"unique_test_patients":c,"assignments":v}
                        for (a,b,c),v in sorted(distribution.items())],
    }

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--archive",type=Path,help="Optional local original archive; default reads only the public ZIP directory")
    ap.add_argument("--verify-published-pdfs",action="store_true",help="Also check article text and the original paper PDF where downloaded")
    ap.add_argument("--original-paper-pdf",type=Path)
    ap.add_argument("--melan-dx-pdf",type=Path)
    o=ap.parse_args()
    if o.verify_published_pdfs:
        with tempfile.TemporaryDirectory(prefix="sophie-audit-") as d:
            source_checks({"sophie_source":o.original_paper_pdf,"melan_dx":o.melan_dx_pdf},Path(d))
    with (o.archive.open("rb") if o.archive else HTTPRange()) as fp:
        grouping,entries=by_class(fp)
    double,triple=[k for k,v in grouping["SM"]["slides_per_patient_histogram"].items() if k>1]
    clusters=[double,triple]
    report={
        "published_pdf_hashes_sha256":pinned_sha,"published_pdf_sources":papers,
        "archive":{"doi":"10.6084/m9.figshare.22290775.v1","file_url":url,
                   "size_bytes":size,"directory_entries":entries,
                   "figshare_md5":"c3e143e35bf5c1388224bc95a7b9caa9"},
        "archive_counts_after_filename_patient_grouping":grouping,
        "binary_subset":{"whole_slide_images":51,"unique_patients":48,"train_slides":31,"test_slides":20,"repeated_runs":5},
        "repeated_Spitzoid_Melanoma_patient_cluster_sizes_sourced_from_paper":clusters,
        "slide_split_counterfactuals":{
            "unstratified":exact_split(51,20,clusters),
            "fixed_8_SM_12_SN":exact_split(21,8,clusters,12),
            "fixed_9_SM_11_SN":exact_split(21,9,clusters,11),
            "patient_grouped":{"p_shared_patients":0},
        },
        "equal_weight_mean_accuracy_as_correct_slides_over_5_times_20":{"MUSK+Melan-Dx":89,"MUSK":87},
        "minimum_possible_accuracy_after_removing_at_most_15_shared_test_appearances_if_published_mean_uses_100_total_appearances":{
            "MUSK+Melan-Dx":float(Fraction(89-15,100-15)),
            "MUSK":float(Fraction(87-15,100-15))},
    }
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()

