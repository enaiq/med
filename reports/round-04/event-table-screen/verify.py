#!/usr/bin/env python3
"""Compare 2x2 binary clinical P-values from the locked follow-up sample."""
import argparse, concurrent.futures, collections, hashlib, json, math, re, time
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import urllib.error, urllib.request, xml.etree.ElementTree as ET
import math
def fisher(a,b,c,d):
 n=a+b+c+d;r=a+b;k=a+c
 xx=range(max(0,k-(n-r)),min(r,k)+1)
 def way(x):return math.comb(r,x)*math.comb(n-r,k-x)
 ar=way(a);return sum(y for y in map(way,xx) if y<=ar)/math.comb(n,k)
def x2(a,b,c,d,correct=False):
 N=a+b+c+d; den=(a+b)*(a+c)*(b+d)*(c+d)
 if not den:return None
 z=max(abs(a*d-b*c)-N/2,0) if correct else a*d-b*c
 return math.erfc(math.sqrt(N*z*z/(2*den)))
def compare(n,m,a,c):
 return [fisher(a,n-a,c,m-c),x2(a,n-a,c,m-c),x2(a,n-a,c,m-c,True),fisher(a,n,c,m)]

def match(out,print_p):
 if out is None: return False
 if print_p.startswith('<'):return out<float(print_p[1:])
 if print_p.startswith('>'):return out>float(print_p[1:])
 digits=len(print_p.split(".")[1]) if "." in print_p else 0
 return format(out,".%df"%digits)==print_p
def summarize(rows):
 sums={};out=[]
 for r in rows:
  n,m,x,y=(r[k] for k in ("n_A","n_B","x_A","x_B"))
  p=r["printed_P"]; vals=compare(n,m,x,y); b=[match(v,p) for v in vals]
  standard=any(b[:3]); profile=b[3]
  out.append(dict(r,correct_Fisher=vals[0],correct_Pearson=vals[1],correct_Yates=vals[2],full_N_Fisher=vals[3],matches=b,classification="both" if standard and profile else "standard_only" if standard else "pattern_only" if profile else "neither"))
  s=sums.setdefault(r["pmc"],collections.Counter())
  s["n"]+=1
  for j,v in enumerate(b):s["hist_"+str(j)]+=int(v)
  s[out[-1]["classification"]]+=1
 return out,sums

def double_round_at_4(x):
    return Decimal(str(x)).quantize(Decimal(".0001"),rounding=ROUND_HALF_UP).quantize(
        Decimal(".001"),rounding=ROUND_HALF_UP)


def source_check(source_info,rows):
    ids={r["pmc"] for r in rows}
    def get_one(e):
        rec=e["source"]
        for k in range(4):
            try:
                with urllib.request.urlopen(rec["url"],timeout=40) as res:b=res.read()
                break
            except (urllib.error.URLError,TimeoutError):
                if k==3:raise
                time.sleep(k+1)
        assert len(b)==rec["bytes"] and hashlib.sha256(b).hexdigest()==rec["sha256"]
        return e["pmcid"],ET.fromstring(b)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        docs=dict(pool.map(get_one,(x for x in source_info["roster"] if x["pmcid"] in ids)))
    def cells(article,tid):
        t=article.find('.//*[@id="%s"]'%tid)
        return [[" ".join("".join(c.itertext()).split()) for c in tr] for tr in t.findall(".//tr")]
    def count(label):
        return int(re.search("\\d+",label).group())
    neo=docs["PMC13392285"]
    src_neo=[(label,count(a)+count(b),count(c)+count(d),p) for label,a,b,c,d,p in
             [r for r in cells(neo,"T3") if len(r)==6]]
    audit_neo=[(o["event"].split(" / ")[1],o["x_A"],o["x_B"],o["printed_P"]) for o in rows
               if o["pmc"]=="PMC13392285" and o["locator"]=="Table 3"]
    assert src_neo==audit_neo and len(audit_neo)==30
    for tid,loc in [("T4","Table 4."),("T5","Table 5.")]:
        pre=docs["PMC12857758"]
        src_pre=[(label,count(a),count(b),p) for label,a,b,p in
                 [r for r in cells(pre,tid) if len(r)==4 and re.match(r"^[0-9]",r[1])]]
        audit_pre=[(o["event"].split(" / ")[-1],o["x_A"],o["x_B"],o["printed_P"]) for o in rows
                   if o["pmc"]=="PMC12857758" and o["locator"]==loc]
        assert src_pre==audit_pre
    return sorted(docs)


def check(rows,scipy=False):
    out,case=summarize(rows)
    a=[x for x in out if x["scope"]=="primary"]
    assert len(a)==64
    cases=collections.Counter(e["classification"] for e in a)
    assert cases==dict(standard_only=38,both=20,pattern_only=1,neither=5)
    primary_only=[x for x in a if x["classification"]=="pattern_only"]
    assert len(primary_only)==1 and primary_only[0]["event"].endswith("Anorexia")
    assert sum(Decimal(x["printed_P"])==double_round_at_4(x["correct_Fisher"]) for x in a
               if x["classification"] in ("pattern_only","neither"))==5
    if scipy:
        from scipy.stats import fisher_exact
        for x in out:
            a,n,b,m=(x[k] for k in ("x_A","n_A","x_B","n_B"))
            correct=fisher_exact([[a,n-a],[b,m-b]],alternative="two-sided").pvalue
            alt=fisher_exact([[a,n],[b,m]],alternative="two-sided").pvalue
            assert math.isclose(correct,x["correct_Fisher"],rel_tol=2e-9)
            assert math.isclose(alt,x["full_N_Fisher"],rel_tol=2e-9)
    return {"primary_rows":sum(cases.values()),"primary_classifications":dict(cases),"per_study":case,
            "exploratory_rows":len(out)-sum(cases.values()),"comparisons":out}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true",help="verify XML hashes and recheck both complete toxicity table source extractions")
    p.add_argument("--scipy",action="store_true",help="cross-check two exact Fisher implementations")
    a=p.parse_args()
    group=Path(__file__).resolve().parent
    observations=json.loads((group/"published-rows.json").read_text())
    rec=check(observations,a.scipy)
    if a.sources:rec["source_xml_verified"]=source_check(json.loads((group/"sampling.json").read_text()),observations)
    print(json.dumps(rec,ensure_ascii=False,indent=2))


if __name__=="__main__":main()
