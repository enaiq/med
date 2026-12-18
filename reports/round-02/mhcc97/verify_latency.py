#!/usr/bin/env python3
"""Verify the journal PDF fingerprint, extract the cited fields, recompute finite bounds and Fisher exact; writes no source records."""
import re,hashlib,io,itertools,math,statistics,json,sys,urllib.request
from pathlib import Path
from decimal import Decimal as D,ROUND_HALF_UP
from fractions import Fraction as F
import fitz  # PyMuPDF
URL='https://bsdwebstorage.blob.core.windows.net/ejournals-1007-9327/WJGv7i5.pdf'
b=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urllib.request.urlopen(URL,timeout=120).read()
assert hashlib.sha256(b).hexdigest()=='8a952ac6db47e7db710d7e05f34c6fce4c0aa8d4c1931b465d01f4028d9e4a68'
pdf=fitz.open(stream=b,filetype='pdf');norm=lambda s:re.sub(r'\s+','',s).lower()
for k,need in {38:['0.28/0.25'],39:['each of 5 nude mice','from the day of injection till the day of definite tumor mass'],40:['5 nude mice for each clone were used','(20-25) (21.3±2.5)','(5-10) (6.4±2.2)'],42:['0.28%/0.25']}.items():
 text=norm(pdf[k-1].get_text())
 for s in need:assert norm(s) in text,(k,s)
def rnd1(x):return D(str(x)).quantize(D('0.1'),rounding=ROUND_HALF_UP)
def enum(n,lo,hi,m,sd):
 data=[x for x in itertools.combinations_with_replacement(range(lo,hi+1),n) if x[0]==lo and x[-1]==hi]
 okm=[x for x in data if rnd1(statistics.mean(x))==rnd1(m)]
 ok=[x for x in okm if rnd1(statistics.stdev(x))==rnd1(sd)]
 return {'sorted_samples_with_range':len(data),'match_mean':len(okm),'match_mean_sd':len(ok),'illustrative_match':ok[0] if ok else None}
# At fixed sum T after subtracting 20, taking mass from a smaller interior entry to a larger entry increases sum of squares.
# On the interval T in [6.25,6.75] the extremizer is [0,0,0,T-5,5]. The resulting quadratic variance is convex.
def max_sd_at_m(m):
 t=5*(m-20);return math.sqrt((25+(t-5)**2-t*t/5)/4)
bounds=[max_sd_at_m(m) for m in [21.25,21.35]]
# conditional on 14 lung-metastasis-positive outcomes among the 20 mice, split in groups of 10.
weight=lambda x:math.comb(14,x)*math.comb(6,10-x)
possible=range(4,11)
fisher=F(sum(weight(x) for x in possible if weight(x)<=weight(10)),math.comb(20,10))
result={'five_clone25':enum(5,20,25,21.3,2.5),'five_clone8':enum(5,5,10,6.4,2.2),'hypothetical_four_clone25':enum(4,20,25,21.3,2.5),'continuous_n5_max_sample_sd_over_mean_rounding_bin':max(bounds),'fisher_two_sided_fraction':str(fisher),'fisher_two_sided':float(fisher),'proportions_if_percent_literal':str(D('.56')+D('.0028')+D('.16')),'proportions_if_fraction':str(D('.56')+D('.28')+D('.16'))}
assert result['five_clone25']['match_mean']==0 and result['five_clone8']['match_mean_sd']==1 and result['hypothetical_four_clone25']['match_mean_sd']==1 and max(bounds)<2.45
print(json.dumps(result,indent=2))

