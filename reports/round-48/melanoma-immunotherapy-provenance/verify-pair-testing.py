#!/usr/bin/env python3
"""Match reported one-sided hypergeometric tests and recompute BH from all source pairs."""
import argparse, collections, csv, functools, hashlib, json, math, struct, subprocess, tempfile
from fractions import Fraction
from pathlib import Path

ap=argparse.ArgumentParser()
ap.add_argument("input")
ap.add_argument("backend",help="precompiled pair-histogram executable")
a=ap.parse_args()
d=Path(a.input)

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def read(name,n):
    with (d/name).open(encoding="utf-8-sig",newline="") as f:
        cs=csv.reader(f)
        h=next(cs)
        assert len(h)==n+1 and len(set(h[1:]))==n
        arr={r[0]:tuple(float(v) for v in r[1:]) for r in cs}
    assert len(arr)==15041 and all(len(x)==n and all(math.isfinite(t) for t in x) for x in arr.values())
    return h[1:],arr

nr_titles,nr=read("gao-s4.csv",23)
r_titles,rr=read("gao-s5.csv",10)
assert nr.keys()==rr.keys()
ordered=sorted(nr)
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/"geno.bin"
    with p.open("wb") as f:
        f.write(struct.pack("<I",len(ordered)))
        for g in ordered:f.write(struct.pack("<33d",*(nr[g]+rr[g])))
    raw=subprocess.check_output([str(Path(a.backend).resolve()),str(p)],text=True)
hist={(int(i),int(j)):int(n) for i,j,n in csv.reader(raw.splitlines())}

@functools.lru_cache(None)
def p_raw(i,j):
    t=i+j
    return Fraction(sum(math.comb(23,k)*math.comb(10,t-k)
                        for k in range(i,min(23,t)+1) if 0<=t-k<=10),math.comb(33,t))
def dr(x):return Fraction(x[0],23)-Fraction(x[1],10)
bands=collections.Counter()
for k,n in hist.items():
    if n: bands[p_raw(*k)]+=n
factor=sum(bands.values())
rank=factor
lowest=Fraction(1)
qadj={}
for p,n in sorted(bands.items(),reverse=True):
    lowest=min(lowest,p*factor/rank)
    qadj[p]=lowest
    rank-=n
assert rank==0
thr=Fraction(1,20)
delta=Fraction(7,10)
pair_names=[
 ("ABCC5","ARID1B"),("ZNF577","MAP3K7CL"),("IFT46","PHF3"),("TXNDC17","DNPEP"),
 ("NSG1","SOAT1"),("KNOP1","NCBP1"),("KNOP1","NUP43"),("KNOP1","THOC2"),
 ("AACS","HIVEP2"),("TMPRSS2","GPR88"),("ZNF211","PPP1R16B"),
 ("ELMOD2","AFF1"),("KMT5A","MED22"),("ZNF577","PHLPP2"),("TTLL4","AHCTF1")]
printed=['0.0000007','0.0000007','0.0000031','0.0000025','0.0000108','0.0000108',
         '0.0000108','0.0000108','0.0000108','0.0000108','0.0000132','0.0000132',
         '0.0000132','0.0000132','0.0000132']
tab={}
for (u,v),pub in zip(pair_names,printed):
    i=sum(a>b for a,b in zip(nr[u],nr[v]));j=sum(a>b for a,b in zip(rr[u],rr[v]))
    p=p_raw(i,j)
    tab[u+" > "+v]={"nr_greater":i,"r_greater":j,"one_tail_p":float(p),"BH":float(qadj[p]),
        "paper_adjusted_p_text":pub,"paper_equals_rounded_unadjusted_p":f"{float(p):.7f}"==pub,
        "paper_equals_rounded_BH":f"{float(qadj[p]):.7f}"==pub}
by_delta={}
for step in range(70,91,5):
    t=Fraction(step,100)
    by_delta[str(float(t))]={"one_tail_p_pass":sum(n for k,n in hist.items() if dr(k)>=t and p_raw(*k)<=thr),
        "BH_pass":sum(n for k,n in hist.items() if n and dr(k)>=t and qadj[p_raw(*k)]<=thr)}
out={"source_hashes":{n:digest(d/n) for n in ["gao-s4.csv","gao-s5.csv","gao-s10.r","gao-s13.r","gao-s16.r"]},
     "genes":len(nr),"pairs_unordered_total":len(nr)*(len(nr)-1)//2,"nonresponder_expression_columns":len(nr_titles),
     "responder_expression_columns":len(r_titles),"stable_tested_pairs":factor,
     "raw_le_0_05":sum(n for p,n in bands.items() if p<=thr),
     "BH_le_0_05":sum(n for p,n in bands.items() if qadj[p]<=thr),
     "BH_le_0_05_strict_delta_gt_0_70":sum(n for k,n in hist.items() if n and qadj[p_raw(*k)]<=thr and dr(k)>delta),
     "no_gene_expression_values_or_patient_ids_in_output":True,
     "min_raw_p":float(min(bands)),"min_BH":float(min(qadj.values())),"selected_pair_table":tab,
     "delta_threshold_sensitivity":by_delta,"stable_count_histogram":{f"{i}:{j}":n for (i,j),n in hist.items()}}
print(json.dumps(out,indent=2,sort_keys=True,allow_nan=False))
