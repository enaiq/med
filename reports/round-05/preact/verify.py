#!/usr/bin/env python3
"""PREACT: recompute four published pathology comparisons and alternative estimands."""
import argparse, concurrent.futures, hashlib, json, math, re, time
from pathlib import Path
import urllib.error, urllib.request, xml.etree.ElementTree as ET


def fisher_rxk(a,b):
    # 2 x k Fisher–Freeman–Halton conditional test. Probability ordering
    # with exact integer weights avoids tie loss; k=2 is ordinary Fisher.
    r=sum(a);m=[x+y for x,y in zip(a,b)];n=sum(m)
    wp=[[math.comb(x,k) for k in range(x+1)] for x in m]
    observed=math.prod(w[i] for w,i in zip(wp,a))
    other=[sum(m[i+1:]) for i in range(len(m))]
    numerator=0
    def go(i,s,w):
        nonlocal numerator
        if i==len(m)-1:
            if 0<=s<=m[i]:
                v=w*wp[i][s]
                if v<=observed:numerator+=v
            return
        for x in range(max(0,s-other[i]),min(m[i],s)+1):
            go(i+1,s-x,w*wp[i][x])
    go(0,r,1)
    return numerator/math.comb(n,r)


def chi_surv(x,df):
    if not x:return 1.
    y=x/2; target=df/2
    shape=1 if df%2==0 else .5
    p=math.exp(-y) if df%2==0 else math.erfc(math.sqrt(y))
    while shape<target:
        p+=math.exp(shape*math.log(y)-y-math.lgamma(shape+1))
        shape+=1
    return p


def pearson(a,b):
    n=sum(a)+sum(b)
    margins=[x+y for x,y in zip(a,b)]
    obs=[a,b]
    expected=[[k*sum(row)/n for k in margins] for row in obs]
    chi2=sum((x-y)**2/y for row,e in zip(obs,expected) for x,y in zip(row,e) if y)
    df=len([x for x in margins if x])-1
    return chi_surv(chi2,df)


def yates(a,b):
    x,xx=a;y,yy=b;n=sum(a)+sum(b)
    den=(x+xx)*(y+yy)*(x+y)*(xx+yy)
    chi2=n*max(0,abs(x*yy-y*xx)-n/2)**2/den if den else 0.
    return chi_surv(chi2,1)


from math import sqrt,erfc
def ways(n,caps):
 if len(caps)==1:
  if 0<=n<=caps[0]:yield (n,)
  return
 for q in range(max(0,n-sum(caps[1:])),min(n,caps[0])+1):
  for tail in ways(n-q,caps[1:]):yield (q,)+tail

def cmh(a,b,ns,ms,cc=False):
 E=V=0;N=sum(a)
 for x,y,n,m in zip(a,b,ns,ms):
  R=n+m; k=x+y
  E+=n*k/R; V+=math.prod([n,m,k,R-k])/(R*R*(R-1))
 d=abs(N-E)-(.5 if cc else 0.)
 return erfc(max(d,0)/sqrt(2*V))

def explore(ns,ms,sa,sb,target,cc=False):
 import numpy as np
 import scipy.special as sp
 left=list(ways(sa,ns));right=np.array(list(ways(sb,ms)))
 ns=np.array(ns);ms=np.array(ms);N=ns+ms
 counts=0; lo=1;hi=0; witness=None
 for a in left:
  st=right+np.array(a);E=np.sum(st*ns/N,axis=1);V=np.sum(st*(N-st)*ns*ms/(N*N*(N-1)),axis=1)
  Ps=sp.erfc(np.maximum(np.abs(sa-E)-(.5 if cc else 0),0.) / np.sqrt(2*V))
  lo=min(lo,float(Ps.min()));hi=max(hi,float(Ps.max()))
  good=np.flatnonzero((Ps>=target-.0005)&(Ps<target+.0005));counts+=len(good)
  if len(good) and (witness is None or abs(Ps[good[0]]-target)<abs(witness[2]-target)):
   i=int(good[np.argmin(np.abs(Ps[good]-target))])
   witness=[list(a),right[i].tolist(),float(Ps[i])]
 return dict(min_p=lo,max_p=hi,n_rounds_to_p=counts,total_configurations=len(left)*len(right),witness=witness)


def checks(m,do_strata,compare_scipy):
    groups=m["cohorts"]; counts=m["table3"]; output={"binary":{}, "global":{}}
    for key,ep in counts["binary"].items():
        x,y=ep["events"]
        rows={}
        for cohort,(n,q) in groups.items():
            if cohort=="R0":continue
            a,b=[x,n-x],[y,q-y]
            f,p,yp=fisher_rxk(a,b),pearson(a,b),yates(a,b)
            rows[cohort]={"Fisher":f,"Pearson":p,"Pearson_Yates":yp}
            if compare_scipy:
                from scipy.stats import fisher_exact,chi2_contingency
                assert math.isclose(f,fisher_exact([a,b]).pvalue,rel_tol=1e-10)
                assert math.isclose(p,chi2_contingency([a,b],correction=False).pvalue,rel_tol=1e-10)
                assert math.isclose(yp,chi2_contingency([a,b],correction=True).pvalue,rel_tol=1e-10)
        output["binary"][key]=rows
    for key,ep in counts["global"].items():
        a,b=ep["a"],ep["b"];rows={}
        for cohort,(n,q) in groups.items():
            if cohort=="R0":continue
            assert n>=sum(a) and q>=sum(b)
            aa,bb=a+([n-sum(a)] if n>sum(a) or q>sum(b) else []),b+([q-sum(b)] if n>sum(a) or q>sum(b) else [])
            f,p=fisher_rxk(aa,bb),pearson(aa,bb)
            rows[cohort]={"Fisher_Freeman_Halton":f,"Pearson":p}
            if compare_scipy:
                assert math.isclose(p,chi2_contingency([aa,bb],correction=False).pvalue,rel_tol=1e-10)
        output["global"][key]=rows
    assert round(output["binary"]["pCR"]["mITT"]["Fisher"],3)==.011
    assert all(round(v["Fisher"],3)!=.052 for v in output["binary"]["R0"].values())
    assert all(round(v["Fisher_Freeman_Halton"],3)!=.052 for v in output["global"]["R"].values())
    assert all(round(v["Fisher"],3)!=.339 for v in output["binary"]["ypT0_T1"].values())
    assert all(round(v["Fisher_Freeman_Halton"],3)!=.339 for v in output["global"]["T"].values())
    wits=m["lauren"]["witnesses"]
    output["cmh_synthetic_witnesses"]={}
    for k,w in wits.items():
        assert [sum(w["a_totals"]),sum(w["b_totals"])]==groups[w["population"]]
        assert all(0<=tok<=cap for arm,perm in [("a","A"),("b","B")] for tok,cap in zip(w[arm+"_totals"],m["lauren"]["public_mITT_arm_"+perm]))
        name="R0" if k.startswith("R0") else "ypT0_T1"
        assert [sum(w["a_event_totals"]),sum(w["b_event_totals"])]==counts["binary"][name]["events"]
        assert all(0<=x<=n for arm in ("a","b") for x,n in zip(w[arm+"_event_totals"],w[arm+"_totals"]))
        p=cmh(w["a_event_totals"],w["b_event_totals"],w["a_totals"],w["b_totals"])
        assert math.isclose(p,w["p"],rel_tol=1e-10)
        assert round(p,3)==counts["binary"][name]["published_p_paired_in_prose"]
        output["cmh_synthetic_witnesses"][k]=p
    if do_strata:
        N,M=(m["lauren"]["public_mITT_arm_"+x] for x in ("A","B"))
        out={}
        for endpoint in ["R0","ypT0_T1","ypN0"]:
            r=counts["binary"][endpoint];x,y=r["events"];p=r["published_p_paired_in_prose"]
            out[endpoint]={k:explore(N,M,x,y,p,is_cc) for k,is_cc in (("without_continuity",False),("with_continuity",True))}
        assert out["ypT0_T1"]["without_continuity"]["total_configurations"]==1088360
        assert all(v["max_p"]<.07 for v in out["ypT0_T1"].values())
        output["cmh_mITT_exhaustive"]=out
    return output


def source_check(m,folder):
    entries=m["primary_artifacts"]
    def fetch(v):
        if folder:
            b=(folder/v["url"].rsplit("/",1)[-1]).read_bytes()
        else:
            for j in range(4):
                try:
                    with urllib.request.urlopen(v["url"],timeout=44) as r:b=r.read()
                    break
                except (urllib.error.URLError,TimeoutError):
                    if j==3:raise
                    time.sleep(j+1)
        assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"],v["url"]
        return b
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:data=dict(zip(entries,pool.map(fetch,entries.values())))
    root=ET.fromstring(data["article_xml"]); prot=ET.fromstring(data["protocol_xml"])
    def tx(x):return " ".join("".join(x.itertext()).split())
    table=root.find('.//*[@id="T3"]')
    actual={}
    for row in table.findall(".//tr"):
        values=[tx(c) for c in row]
        if len(values)>=3 and values[1] and re.match(r"^\d+ \(",values[1]):
            actual[values[0].split()[0]]=[int(x.split()[0]) for x in values[1:3]]
    for ep in m["table3"]["global"].values():
        assert [[a,b] for a,b in zip(ep["a"],ep["b"])]==[actual[k] for k in ep["levels"]]
    assert actual["pCR"]==[12,2]
    expected=m["lauren"]
    table1=root.find('.//*[@id="T1"]')
    lr={}
    for row in table1.findall(".//tr"):
        values=[tx(c) for c in row]
        if len(values)>=3 and (label:=values[0].split()[0].lower() if values[0] else None) in expected["levels"]:
            lr[label]=[int(x.split()[0]) for x in values[1:3]]
    assert [lr[i] for i in expected["levels"]]==[list(z) for z in zip(expected["public_mITT_arm_A"],expected["public_mITT_arm_B"])]
    assert "chi-square test" in tx(prot.find('.//*[@id="Sec16"]'))
    assert "Fisher’s exact test was ultimately" in tx(root.find('.//*[@id="sec8"]'))
    reg=json.loads(data["current_registry"])
    assert reg["protocolSection"]["designModule"]["enrollmentInfo"]=={"count":204,"type":"ACTUAL"}
    return sorted(data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    p.add_argument("--directory",type=Path,help="read named source downloads instead of making network requests")
    p.add_argument("--strata",action="store_true",help="enumerate all feasible joint counts with the published mITT Lauren margins; SciPy and NumPy used for speed")
    p.add_argument("--scipy",action="store_true",help="cross-check standard dichotomous and multinomial Pearson against SciPy")
    a=p.parse_args()
    m=json.loads(Path(__file__).with_name("evidence.json").read_text())
    out=checks(m,a.strata,a.scipy)
    if a.sources or a.directory:out["source_files_verified"]=source_check(m,a.directory)
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=="__main__":main()
