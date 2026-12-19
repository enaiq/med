#!/usr/bin/env python3
"""Audit the annotated CPTAC-CM subset against official archive metadata."""
import argparse,io,re,urllib.request,zipfile,json,collections,hashlib,math
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import pandas as pd
class HTTPRange(io.RawIOBase):
 def __init__(self,url,size): self.pos=0; self.range_cache=None; self.url=url; self.size=size
 def seekable(self): return True
 def readable(self): return True
 def tell(self): return self.pos
 def seek(self,offset,whence=io.SEEK_SET):
  self.pos=offset if whence==io.SEEK_SET else (self.pos+offset if whence==io.SEEK_CUR else self.size+offset)
  if self.pos<0: raise ValueError(self.pos)
  return self.pos
 def _readrange(self,start,end):
  assert 0<=start<=end<self.size and end-start<8*1024*1024
  with urllib.request.urlopen(urllib.request.Request(self.url,headers={"Range":f"bytes={start}-{end}"}),timeout=40) as res:
   if res.status!=206 or res.headers.get("Content-Range")!=f"bytes {start}-{end}/{self.size}":raise RuntimeError((res.status,res.headers.get("Content-Range")))
   b=res.read(end-start+2)
   assert len(b)==end-start+1
   return b
 def read(self,n=-1):
  if n==-1:n=self.size-self.pos
  if n<=0 or self.pos>=self.size:return b""
  start=self.pos;end=min(start+n-1,self.size-1)
  if self.range_cache is None or not (self.range_cache[0]<=start<=end<=self.range_cache[1]):
   x,y=(max(0,end-262143),end) if end>=self.size-262144 else (start,end)
   self.range_cache=(x,y,self._readrange(x,y))
  x,y,b=self.range_cache
  self.pos=end+1
  return b[start-x:end-x+1]

URL_TBL="https://www.nature.com/articles/s41597-026-08123-0/tables/1"
URL_PATH="https://pathdb.cancerimagingarchive.net/system/files/collectionmetadata/202407/cptac_metadata_07-09-2024.csv"
ARCHES=[
 ("SSM",32749864,65733445,9978063897),
 ("NM",32748578,65725220,8149150124),
 ("LMM",32748457,65724829,5020738793),
 ("ALM",32749508,65731097,1323845541),
]

def fetch(url,cap):
    with urllib.request.urlopen(url,timeout=35) as f:
        data=f.read(cap+1)
        assert len(data)<=cap
        return data

def key(x):
    k=x.rpartition("/")[2].removesuffix(".svs")
    assert re.fullmatch(r"C3[A-Z]-\d{5}-\d+",k)
    return k

def archive(s):
    name,item,asset,l=s
    u=f"https://ndownloader.figshare.com/files/{asset}"
    with zipfile.ZipFile(HTTPRange(u,l)) as z:
        rows=z.infolist()
    keys=[key(a.filename) for a in rows if a.filename.lower().endswith(".svs")]
    assert len(keys)==len(set(keys))
    return name,{"doi":f"10.6084/m9.figshare.{item}.v1","file_url":u,"bytes":l,
                 "directory_entries":len(rows),"unique_svs_files":len(keys)},set(keys)

def hist(rows):
    return dict(sorted(collections.Counter(rows).items()))

def cross(a,b):
    c=collections.Counter(zip(a,b))
    return [{"published":x,"tcia":y,"slides":n} for (x,y),n in sorted(c.items())]

def one_dec_pct_in_tenths(k,n):
    return int(Fraction(1000*k,n)+Fraction(1,2))

def fisher(a,b,c,d):
    n=a+b+c+d;r=a+b;k=a+c
    den=math.comb(n,r)
    pm=lambda x:math.comb(k,x)*math.comb(n-k,r-x)
    obs=pm(a)
    return float(Fraction(sum(pm(x) for x in range(max(0,r-(n-k)),min(r,k)+1) if pm(x)<=obs),den))

def pearson(a,b,c,d):
    cs=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return math.erfc(math.sqrt(cs/2))

def demo_check(reduced_n,x,listed_small,large_n,listed_large,pvalue,target_p):
    assert one_dec_pct_in_tenths(x,reduced_n)==listed_small
    full,=[i for i in range(large_n+1) if one_dec_pct_in_tenths(i,large_n)==listed_large]
    p=pvalue(x,reduced_n-x,full,large_n-full)
    other=[]
    for n in range(1,large_n+1):
        for k in range(n+1):
            if one_dec_pct_in_tenths(k,n)!=listed_large:continue
            q=pvalue(x,reduced_n-x,k,n-k)
            if int(100*q+0.5)==target_p:
                other.append({"numerator":k,"denominator":n,"p":q})
    return {"included":[x,reduced_n-x],"excluded_full_denominator":[full,large_n-full],
            "published_p":target_p/100,"computed_p":p,
            "p_rounded_to_two_decimals":round(p,2),
            "fits_printed_p_by_varying_only_excluded_nonmissing_n_up_to_322":other}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--table-html",type=Path)
    ap.add_argument("--pathdb-csv",type=Path)
    args=ap.parse_args()
    c_data=args.table_html.read_bytes() if args.table_html else fetch(URL_TBL,3_000_000)
    p_data=args.pathdb_csv.read_bytes() if args.pathdb_csv else fetch(URL_PATH,10_000_000)
    tables=pd.read_html(io.BytesIO(c_data))
    table,=[t for t in tables if set(t.columns)>={"ID","THT","Race","Sex"}]
    parent=pd.read_csv(io.BytesIO(p_data),dtype=str).fillna("")
    parent=parent[parent.Tumor=="CM"]
    assert (len(parent),parent.Slide_ID.nunique(),parent.Case_ID.nunique())==(777,777,182)
    assert (len(table),table.ID.nunique())==(82,82)
    child=table.merge(parent,left_on="ID",right_on="Slide_ID",validate="one_to_one")
    assert (len(child),child.Case_ID.nunique(),child.Specimen_ID.nunique())==(82,32,82)
    grouped=child.groupby("Case_ID")
    normal=child[child.Specimen_Type=="normal_tissue"]
    sex_diff=child[(child.Gender!="Not Reported")&(child.Gender!=child.Sex)]
    race_diff=child[(child.Race_y!="Not Reported")&(child.Race_y!=child.Race_x)]
    rel=parent[parent.Case_ID.isin(set(child.Case_ID))&~parent.Slide_ID.isin(set(child.Slide_ID))]
    ar_data={}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for k,meta,ids in pool.map(archive,ARCHES):
            tableclass=set(table.loc[table.THT==k,"ID"])
            assert ids==tableclass
            meta["svs_exact_key_matches_to_published_subtype"]=len(ids&tableclass)
            ar_data[k]=meta
    manifest_derived = "\n".join(str(v) for v in sorted(zip(child.ID,child.THT,child.Sex,child.Race_x)))
    result={
        "sources":{"table_1":URL_TBL,"official_tcia_pathdb_csv":URL_PATH,
                   "primary_dataset_collection_notes":"https://www.cancerimagingarchive.net/collection/cptac-cm/",
                   "table_1_selected_fields_canonical_sha256":hashlib.sha256(manifest_derived.encode()).hexdigest(),
                   "pathdb_csv_sha256":hashlib.sha256(p_data).hexdigest()},
        "historical_v11_as_described_in_paper":{"slides":404,"patients":92,"reported_excluded_normal_control_slides":114},
        "current_tcia_pathdb_rows_matched_to_v12_aggregate":{"slides":len(parent),"patients":parent.Case_ID.nunique()},
        "published_curated_set":{"slides":len(child),"patients":child.Case_ID.nunique(),
                                 "slide_counts_by_number_of_slides_per_patient":hist(grouped.size()),
                                 "patients_with_more_than_one_published_subtype":int((grouped.THT.nunique()>1).sum()),
                                 "selected_patients_with_additional_nonselected_slides_in_current_catalog":rel.Case_ID.nunique(),
                                 "selected_subtype_slide_counts":hist(child.THT),"archive_matches":ar_data},
        "pathdb_specimen_type_among_curated_slides":hist(child.Specimen_Type),
        "curated_LMM_which_current_catalog_calls_normal_tissue":{
            "n_slides":len(normal),"n_patients":normal.Case_ID.nunique(),
            "published_subtypes":hist(normal.THT),
            "current_disease_histology_field":hist(normal.Tumor_Histological_Type)},
        "sex_metadata":{"known_mismatching_slides":len(sex_diff),"known_mismatching_patients":sex_diff.Case_ID.nunique(),
                        "table_1_vs_current_tcia_counts":cross(child.Sex,child.Gender),
                        "current_tcia_other_rows_for_mismatch_patient_have_recorded_values":
                        sorted(set(parent.loc[parent.Case_ID.isin(sex_diff.Case_ID)&~parent.Slide_ID.isin(sex_diff.Slide_ID),"Gender"]))},
        "race_metadata":{"known_mismatching_slides":len(race_diff),"known_mismatching_patients":race_diff.Case_ID.nunique(),
                        "table_1_vs_current_tcia_counts":cross(child.Race_x,child.Race_y)},
        "as_printed_v11_full_denominator_statistics":{
            "sex_Pearson_no_correction":demo_check(82,int((table.Sex=="Male").sum()),646,322,568,pearson,19),
            "race_two_sided_Fisher_exact":demo_check(82,int((table.Race=="White").sum()),988,322,932,fisher,13)
        },
    }
    print(json.dumps(result,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()

