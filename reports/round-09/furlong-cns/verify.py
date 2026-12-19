#!/usr/bin/env python3
"""Round 09 FURLONG counts, CIs, exact tests and illustrative Wald path."""
import argparse
from hashlib import sha256
import json
from math import comb, erfc, exp, fsum, log, log1p, sqrt
from pathlib import Path
import re
import subprocess
import unicodedata

def cdf(n,x,p):
    return fsum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(x+1))

def invert(n,x,target):
    lo,hi=0.0,1.0
    for _ in range(65):
        m=(lo+hi)/2
        if cdf(n,x,m)>target:
            lo=m
        else:
            hi=m
    return (lo+hi)/2

def cp(x,n):
    return (0 if x==0 else invert(n,x-1,.975), 1 if x==n else invert(n,x,.025))

def distribution(n1,n0,failures):
    return [comb(n1,k)*comb(n0,failures-k)/comb(n1+n0,failures)
            if k<=n1 and 0<=failures-k<=n0 else 0
            for k in range(failures+1)]

def p_values_from_zero(dist):
    return dist[0],sum(q for q in dist if q<=dist[0]+1e-12)

def convolve(a,b):
    p=[0.0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            p[i+j]+=u*v
    return p

def scoring(n1,n0,y0,iterations=18):
    # Using separate group logits is reparameterization of intercept+treatment.
    e0=e1=0.0
    out=[]
    for k in range(1,iterations+1):
        p0=1/(1+exp(-e0)); p1=1/(1+exp(-e1))
        e0+=(y0-n0*p0)/(n0*p0*(1-p0))
        e1+=1/p1  # n1 successes, n1 trials
        p0=1/(1+exp(-e0)); p1=1/(1+exp(-e1))
        b=e1-e0
        se=sqrt(1/(n1*p1*(1-p1))+1/(n0*p0*(1-p0)))
        ll=y0*log(p0)+(n0-y0)*log1p(-p0)+n1*log(p1)
        out.append((k,b,se,erfc(b/se/sqrt(2)),ll))
    return out

def calculations(d):
    a=d["cfas"]
    assert sum(a["jto_full_text_counts"])==a["jto_full_text_table1_total"]==127
    assert a["asco_abstract_total"]==a["jto_abstract_total"]==133
    assert d["chinjoncol_locators"]["published_cfas_total"]==133
    assert a["jto_full_text_counts"]==a["journal_figure1a_baseline_at_risk"]==a["main_suppS4A_irc_baseline_cohort"]
    for risk,censored,expected in zip(a["figure_at_risk"],a["figure_cumulative_censored"],a["journal_figure1a_events"]):
        events=[r-nr-(nc-c) for r,nr,c,nc in zip(risk,risk[1:],censored,censored[1:])]
        assert min(events)>=0
        assert sum(events)==expected
        print(f"Figure 1A: baseline={risk[0]}, final censored={censored[-1]}, events={sum(events)}, "
              f"interval event counts={events}")

    x=d["cefr"]
    t,c=x["n"]
    table=x["table2_results_CR_PR_SD_PD_NOT_EVALUABLE_NOT_EVALUATED"]
    assert [sum(row) for row in table]==[t,c]
    assert [sum(row[:2]) for row in table]==x["orr_counts"]
    assert [sum(row[:3]) for row in table]==x["dcr_counts"]
    for outcome,count,n in [("ORR treatment",21,t),("ORR control",24,c),("DCR treatment",23,t),("DCR control",31,c),("CI contrast",27,c)]:
        lo,hi=cp(count,n)
        print(f"{outcome}: {count}/{n}={100*count/n:.6f}%; "
              f"exact 95% CI {100*lo:.6f}%–{100*hi:.6f}%")
    assert [round(100*v) for v in cp(27,37)]==x["orr_gef_ci_full_text_pct"]
    assert [47.5,79.8]==[round(100*v,1) for v in cp(24,37)]

    d1,d0=x["dcr_counts"]
    f=c-d0
    right,two=p_values_from_zero(distribution(t,c,f))
    p_pool=(d1+d0)/(t+c)
    rd=d1/t-d0/c
    z=rd/sqrt(p_pool*(1-p_pool)*(1/t+1/c))
    pearson=erfc(abs(z)/sqrt(2))
    assert round(two,6)==.073321 and round(pearson,6)==.041779
    print(f"DCR: observed risk difference {100*rd:.6f} pp; one-sided exact {right:.9f}; "
          f"two-sided exact {two:.9f}; ordinary Pearson {pearson:.9f}.")
    gen=list(x["subtype_orr_counts_and_denoms"].values())
    caps=[v["gef"][1]-v["gef"][0] for v in gen]
    assert caps==[3,10]
    for h in range(max(0,f-caps[1]),min(f,caps[0])+1):
        dist=convolve(distribution(gen[0]["fur"][1],gen[0]["gef"][1],h),
                      distribution(gen[1]["fur"][1],gen[1]["gef"][1],f-h))
        p1,p2=p_values_from_zero(dist)
        print(f"Fixed genotype margins, control failure split {h}/{f-h}: "
              f"one-sided {p1:.9f}, probability-ordered two-sided {p2:.9f}")
    hist=scoring(t,c,d0)
    assert round(hist[11][3],6)==.939965 and round(hist[12][3],6)==.960416
    for j in [8,12,13,18]:
        k,b,se,p,ll=hist[j-1]
        print(f"Illustrative iteration {k}: beta={b:.6f}, SE={se:.6f}, "
              f"Wald P={p:.6f}, log-likelihood={ll:.9f}")

def check_sources(path,d):
    filenames={
        "main_article_appendix2_pdf":"1-s2.0-S2213260022001680-mmc2.pdf",
        "cns_full_figure1_jpg":"1-s2.0-S1556086422014964-gr1_lrg.jpg",
        "chinjoncol_pdf":"1772159602805038441.pdf"
    }
    for k,name in filenames.items():
        b=(path/name).read_bytes()
        assert sha256(b).hexdigest()==d["sha256"][k],name
        if k=="chinjoncol_pdf":
            pdf=subprocess.run(["pdftotext","-layout","-","-"],input=b,capture_output=True,check=True)
            pages=[re.sub(r"\s+","",unicodedata.normalize("NFKC",s))
                   for s in pdf.stdout.decode().split("\f")]
            assert "FURLONG研究中脑转移亚组事后" in pages[9]
            for a in ["续表2","FURLONG","24/37","31/37","0.9420","56~86"]:
                assert a in pages[12],a
        print("Original file hash verified:",name)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals",type=Path)
    options=p.parse_args()
    d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    calculations(d)
    if options.originals:
        check_sources(options.originals,d)
