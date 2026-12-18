#!/usr/bin/env python3
"""STRATEGIC-1: audit published confidence intervals and arm denominators."""
import argparse, concurrent.futures, hashlib, json, math, re, subprocess, time
from pathlib import Path
from statistics import NormalDist
import urllib.request, urllib.error, xml.etree.ElementTree as ET


def inverse(fn,t,lo,hi,increasing):
    for i in range(64):
        mid=(lo+hi)/2
        if (fn(mid)<t)==increasing:lo=mid
        else:hi=mid
    return (lo+hi)/2


def binomial_ci(x,n):
    def s(p,a,b):
        return sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(a,b+1))
    return [inverse(lambda p:s(p,x,n),.025,0,1,True) if x else 0.,
            inverse(lambda p:s(p,0,x),.025,0,1,False) if x<n else 1.]


def poisson_ci(x,n):
    def cdf(mu,k):
        w=math.exp(-mu);v=w
        for j in range(1,k+1):w*=mu/j;v+=w
        return v
    hi=max(50.,2*x+50.)
    lower=inverse(lambda mu:1-cdf(mu,x-1),.025,0,hi,True) if x else 0.
    upper=inverse(lambda mu:cdf(mu,x),.025,0,hi,False)
    return [lower/n,upper/n]


def report_ci(ci):return [round(100*v,1) for v in ci]


def log_wald_or(a,n,b,m):
    cc=(1/a+1/(n-a)+1/b+1/(m-b))**.5
    log=math.log((b/(m-b))/(a/(n-a)));z=NormalDist().inv_cdf(.975)
    return dict(or_=math.exp(log),lcl=math.exp(log-z*cc),ucl=math.exp(log+z*cc),p=math.erfc(abs(log)/cc/math.sqrt(2)))


def audit(m,scipy=False):
    f=m["fields"]; cols=[]
    for row in f["interval_examples"]:
        x,n=row["events"],row["n"];cp=binomial_ci(x,n);g=poisson_ci(x,n)
        assert report_ci(g if row["stage"]=="reintroduction" else cp)==row["printed_pct_ci"]
        assert report_ci(cp if row["stage"]=="reintroduction" else g)!=row["printed_pct_ci"]
        if scipy:
            from scipy.stats import binomtest,chi2
            r=binomtest(x,n).proportion_ci(method="exact")
            assert all(math.isclose(a,b,abs_tol=1e-10) for a,b in zip(cp,r))
            z=[.5*chi2.ppf(.025,2*x)/n,.5*chi2.ppf(.975,2*x+2)/n]
            assert all(math.isclose(a,b,abs_tol=1e-10) for a,b in zip(g,z))
        cols.append(dict(row,clopper_pearson_pct=[100*a for a in cp],poisson_rate_pct=[100*a for a in g]))
    k=f["L2_left_table2"]; a=k["arm_A"]
    possible=[]
    for n in range(1,a["printed_n"]+1):
        for x in range(n+1):
            if round(100*x/n,1)==a["printed_pct"] and report_ci(binomial_ci(x,n))==a["printed_pct_ci"]:
                possible.append([x,n])
    assert possible==[[10,60]]
    assert not any(round(100*x/a["printed_n"],1)==a["printed_pct"] for x in range(a["printed_n"]+1))
    b=k["arm_B"]; w=log_wald_or(*possible[0],b["events"],b["printed_n"])
    assert [round(w[x],2) for x in ["or_","lcl","ucl"]]==k["printed_or_ci"]
    assert round(w["p"],3)==k["printed_p"]
    x=f["median_follow_up_main_months"]; l,u=f["median_follow_up_main_ci_months"]
    assert l>x and u>l
    return {"treatment_interval_examples":cols,"L2_left_A_count_pair_if_binomial_CP":possible,
            "L2_left_B_vs_A_log_Wald":w,"follow_up_lower_bound_minus_reported_median_months":l-x}


def originals(m,folder):
    def get(rec):
        u=rec["url"]
        if folder:
            b=(folder/u.rsplit("/",1)[-1]).read_bytes()
        else:
            for i in range(4):
                try:
                    with urllib.request.urlopen(u,timeout=35) as r:b=r.read()
                    break
                except (urllib.error.URLError,TimeoutError):
                    if i==3: raise
                    time.sleep(1+i)
        assert len(b)==rec["bytes"] and hashlib.sha256(b).hexdigest()==rec["sha256"],u
        return b
    m=m["primary_artifacts"]
    with concurrent.futures.ThreadPoolExecutor(5) as pool:data=dict(zip(m,pool.map(get,m.values())))
    root=ET.fromstring(data["xml"])
    def tx(x):return " ".join("".join(x.itertext()).split())
    tbl=root.find('.//*[@id="Tab2"]')
    rows=[[tx(c) for c in t] for t in tbl.findall(".//tr")]
    assert any("16.7 (8.3-28.5)" in v and "n = 61" in v for row in rows for v in row)
    p=[tx(v) for v in root.findall(".//body//p")]
    assert any(all(k in x for k in ["27 of 46","38.7-85.4","19 of 60","19.1-49.5"]) for x in p)
    assert any("median follow-up of 68.4 months (95% CI, 76.45-97.97)" in x for x in p)
    doc=subprocess.check_output(["pdftotext","-layout","-","-"],input=data["protocol"]).decode(errors="replace")
    assert "Follow-up will be estimated using the reverse Kaplan-Meier method" in " ".join(doc.split())
    return sorted(data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true",help="check original files, XML and official protocol PDF; needs pdftotext")
    p.add_argument("--directory",type=Path,help="reuse originals from a local folder")
    p.add_argument("--scipy",action="store_true",help="cross-check exact probability inversion using another implementation")
    a=p.parse_args()
    m=json.loads(Path(__file__).with_name("evidence.json").read_text())
    out=audit(m,a.scipy)
    if a.sources or a.directory:out["originals_verified"]=originals(m,a.directory)
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=="__main__":main()
