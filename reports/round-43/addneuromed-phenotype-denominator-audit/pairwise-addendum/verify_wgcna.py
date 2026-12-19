#!/usr/bin/env python3
"""Show the behavior of full-row vs pairwise n on synthetic values."""
import argparse, hashlib, json, re
from pathlib import Path
from urllib.request import Request, urlopen
import fitz
import numpy as np
from scipy.stats import pearsonr, t

HERE=Path(__file__).resolve().parent


def source(directory):
    item=json.loads((HERE/"wgcna-sources.json").read_text())["verified_input"]
    if directory:
        b=(directory/item["file"]).read_bytes()
    else:
        req=Request(item["url"],headers={"User-Agent":"Publication aggregate audit/1.0"})
        with urlopen(req,timeout=50) as h:
            b=h.read()
    assert hashlib.sha256(b).hexdigest()==item["sha256"]
    with fitz.open(stream=b,filetype="pdf") as d:
        s=" ".join(d[1].get_text().split())
    for pat in (r'nSamples\s*=\s*nrow\(datExpr\)',
                r'cor\(MEs,\s*datTraits,\s*use\s*=\s*"p"\)',
                r'corPvalueStudent\(moduleTraitCor,\s*nSamples\)',
                r'signif\(moduleTraitCor,\s*2\)',
                r'signif\(moduleTraitPvalue,\s*1\)'):
        assert re.search(pat,s),pat
    return {"sample_n":"whole expression matrix row count", "r":"pairwise available",
            "rounding_significant_digits":{"r":2,"p":1}}


def decimal(x):
    return float(f"{x:.12g}")


def signed_r_at_printed_center(p,n,sign):
    q=t.isf(p/2,n-2)
    return float(sign*q/np.sqrt(q*q+n-2))


def p_student(r,n):
    return 2*t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2)


def generate_synthetic(r,N,n,scheme):
    # Same n, but different missing locations; the sample correlation is exactly r by construction.
    if scheme=="first_n":
        ii=np.arange(n)
    elif scheme=="evenly_spaced":
        ii=np.floor(np.arange(n)*N/n).astype(int)
    else:
        raise ValueError(scheme)
    x=np.arange(1,N+1,dtype=float)
    xx=x[ii]-x[ii].mean()
    u=xx/np.linalg.norm(xx)
    z=np.where(np.arange(n)%2==0,1.,-1.)
    z-=z.mean()
    v=z-u*(z@u)
    v/=np.linalg.norm(v)
    y=np.full(N,np.nan)
    y[ii]=r*u+np.sqrt(1-r*r)*v
    paired=np.isfinite(x)&np.isfinite(y)
    actual=pearsonr(x[paired],y[paired]).statistic
    ps=p_student(actual,len(x)); pp=p_student(actual,int(paired.sum()))
    assert np.isclose(actual,r,rtol=1e-12,atol=1e-12)
    assert np.isclose(pp,pearsonr(x[paired],y[paired]).pvalue,rtol=1e-12,atol=1e-14)
    return {"placement":scheme,"all_rows":len(x), "paired_complete":int(paired.sum()),"r":decimal(actual),
            "p_whole_row_scalar":decimal(ps),"p_pairwise_complete":decimal(pp)}


def run(directory):
    workflow=source(directory)
    cases=[
      ("Fig2a","tan–ROD",415,144,-.24,5e-7),
      ("Fig2a","orange–ERC(R)",415,132,-.28,7e-9),
      ("Fig3a","lightcyan–Hip(L)",411,120,-.23,3e-6),
      ("Fig3a","lightcyan–Hip(R)",411,120,-.24,1e-6)]
    rows=[]
    for fig,lab,N,n,r,p in cases:
        fine=signed_r_at_printed_center(p,N,np.sign(r))
        assert round(fine,2)==r
        S=[generate_synthetic(fine,N,n,placement) for placement in ("first_n","evenly_spaced")]
        assert all(np.isclose(s["p_whole_row_scalar"],p,rtol=2e-12,atol=0)for s in S)
        control=generate_synthetic(fine,N,N,"first_n")
        assert np.isclose(control["p_whole_row_scalar"],control["p_pairwise_complete"],rtol=0,atol=0)
        ratio=S[0]["p_pairwise_complete"]/S[0]["p_whole_row_scalar"]
        rows.append({"figure":fig,"cell":lab,"printed_r":r,"printed_p":p,
                     "synthetic_r_choice":decimal(fine),"coverage_sensitivity":S,
                     "fully_observed_control":control,"ratio_pairwise_p_to_whole_row_p":decimal(ratio)})
    return {"tutorial_checked":workflow,"all_vectors_constructed_synthetically":True,"examples":rows}


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",type=Path)
    print(json.dumps(run(ap.parse_args().source_dir),ensure_ascii=False,indent=2,sort_keys=True))
