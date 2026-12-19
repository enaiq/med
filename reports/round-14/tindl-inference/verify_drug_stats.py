#!/usr/bin/env python3
"""Audit TINDL's 14-drug rank-test unit using official table and figure snapshots."""
import argparse, hashlib, io, json, math, re
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import numpy as np
from openpyxl import load_workbook
from scipy.stats import t, combine_pvalues
from PIL import Image

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC10787192.1/"
FILES={
    "article":(PMC+"PMC10787192.1.xml","article.xml","6ac5634f72643c430b3e37e438b27bb376094ddaf6f202a1d59a88b3f747562c"),
    "S1":(PMC+"mmc15.xlsx","s15.xlsx","ff197e39e01a671738ae1f9d0a6548e9174cf4764adbe825cd767c498cbcfdea"),
    "S2":(PMC+"mmc16.xlsx","s16.xlsx","91bd2a6defa293a8a92a3fb8c89470b03e75d9e12bb899defb47f29f587a990a"),
    "figure3":("https://ars.els-cdn.com/content/image/1-s2.0-S1672022923000323-gr3_lrg.jpg","original-fig.jpg",
               "757757eac804bde98d01faed040db9e2a97e6e791d6075c144d7ef2afc52a3ad")}
# Left panel, approximate TINDL y marker centers, from unresized official 2953 x 3448 image.
# Intervals are deliberately wider than visually estimated centers at overlaid symbols.
Y={
    "Cisplatin":[398,422],"Paclitaxel":[415,441],"Etoposide":[544,575],"Cyclophosphamide":[583,616],
    "Doxorubicin":[618,649],"Gemcitabine":[622,654],"Docetaxel":[644,672],"Bleomycin":[649,680],
    "Temozolomide":[653,689],"Irinotecan":[694,730],"Pemetrexed":[712,739],
    "Vinorelbine":[720,752],"Oxaliplatin":[736,764],"Tamoxifen":[807,833]}

def load(k,root):
    url,p,h=FILES[k]
    if root is not None:b=(root/p).read_bytes()
    else:
        with urlopen(Request(url,headers={"User-Agent":"Independent reproducibility audit/1.0"}),timeout=35) as s:
            b=s.read(8*1024*1024)
    if hashlib.sha256(b).hexdigest()!=h:raise ValueError("Source hash mismatch for "+k)
    return b
def article_text(x):
    return " ".join("".join(x.itertext()).split())
def p_t(r,n):
    return float(2*t.sf(abs(r)*math.sqrt((n-2)/(1-r*r)),df=n-2)) if abs(r)<1 else 0.
def exact_dist(n):
    # Integer Spearman permutation distribution when both variables have distinct ranks.
    smax=n*(n+1)*(2*n+1)//6
    dp=np.zeros((1<<n,smax+1),dtype=np.int64);dp[0,0]=1
    for mask in range((1<<n)-1):
        i=mask.bit_count()+1
        for j in range(n):
            if not (mask>>j)&1:
                k=i*(j+1)
                dp[mask|1<<j,k:]+=dp[mask,:smax+1-k]
    dist=dp[-1]; fact=math.factorial(n);assert int(dist.sum())==fact
    coeff={1-12*(smax-j)/(n*(n*n-1)):int(v) for j,v in enumerate(dist) if v}
    def pexact(r):
        return sum(c for k,c in coeff.items() if abs(k)+1e-12>=abs(r))/fact
    return coeff,pexact
def figure_rank_envelope(auroc,pexact):
    names=set(Y)
    assert set(auroc)==names and len(set(auroc.values()))==14
    forward={k:{z for z in names if Y[z][1]<Y[k][0]} for k in names}
    arank={j:i+1 for i,j in enumerate(sorted(names,key=auroc.get))}
    found=[]
    def dfs(o,remaining):
        if not remaining:
            d=sum((len(names)-i-arank[x])**2 for i,x in enumerate(o))
            found.append(1-6*d/(14*195));return
        for k in sorted(remaining):
            if not (forward[k]&remaining):dfs(o+[k],remaining-{k})
    dfs([],names)
    vmax=max(abs(q) for q in found)
    return {"x_bounds_of_left_axes_pixels":[291,991],"y_origin":"image top; higher values on chart correspond to smaller pixels",
      "marker_center_y_pixels_uncertainty_intervals":Y,
      "allowed_rank_orders":len(found),"rho_bounds":[min(found),max(found)],
      "minimum_possible_conventional_two_sided_p":p_t(vmax,14),
      "minimum_possible_exact_two_sided_p_untied":pexact(vmax),
      "unit":"one per plotted drug mean; visual bounds, not underlying raw runs"}
def wilcoxon(n,k):
    v=[1]
    for a in range(1,n+1):
        v=[(v[i] if i<len(v) else 0)+(v[i-a] if 0<=i-a<len(v) else 0) for i in range(len(v)+a)]
    assert sum(v)==2**n
    return sum(v[:k+1])/2**n
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--cache-dir",type=Path)
    loc=p.parse_args().cache_dir
    b={k:load(k,loc) for k in FILES}
    assert Image.open(io.BytesIO(b["figure3"])).size==(2953,3448)
    sec=ET.fromstring(b["article"])
    para=next(article_text(x) for x in sec.iter("p")
              if "negative Spearman rank correlation" in article_text(x))
    assert "0.17" in para and "3.93E" in para and "different drugs" in para
    w1=load_workbook(io.BytesIO(b["S1"]),read_only=True,data_only=True)
    w2=load_workbook(io.BytesIO(b["S2"]),read_only=True,data_only=True)
    s1=list(w1["TCGA_Labeled_Unlabeled"].values)[2:16]; assert len(s1)==14
    a={v[0].strip("'"):v[1] for v in list(w2["vsOther (AUROC)"].values)[2:16]}
    ss=list(w2["vsOther (MWU)"].values)[2:16]
    dl=list(w2["vsDL (MWU)"].values)[2:16]
    pvals=sorted(float(r[1]) for r in ss)
    k=0
    for i,q in enumerate(pvals):
        if q>0.05/(14-i):break
        k+=1
    d,exact=exact_dist(14)
    rs=sorted(r for r in d if -.175<=r<-.165)
    nrng=[n for n in range(3,501) if p_t(.175,n)<=.03935 and p_t(.165,n)>=.03925]
    n1rng=[n for n in range(3,501) if p_t(.175,n)/2<=.03935 and p_t(.165,n)/2>=.03925]
    r140=math.sqrt(float(t.isf(.0393/2,138))**2/(138+float(t.isf(.0393/2,138))**2))
    record={"doi":"10.1016/j.gpb.2023.01.006",
            "frozen_sources":{k:{"url":v[0],"sha256":v[2]} for k,v in FILES.items()},
            "printed_correlation":{"rho":-0.17,"P":.0393},
            "drug_units":14,"individual_model_initializations_per_drug":10,
            "t_approx_two_sided_p_at_n14_for_displayed_r":p_t(.17,14),
            "n14_range_t_approx_two_sided_p_with_r_rounding":[p_t(.175,14),p_t(.165,14)],
            "n14_exact_two_sided_p_for_possible_untied_drug_correlations":[[r,exact(r)] for r in rs],
            "integer_n_compatible_with_reported_rounded_r_and_p_common_two_sided_approx_range":[min(nrng),max(nrng)],
            "integer_n_compatible_if_one_sided_approx_range":[min(n1rng),max(n1rng)],
            "absolute_r_at_n140_given_printed_p_0_0393":r140,
            "relative_unit_control_figure3_signed_rank_n14":{
                "rank_sum_0_exact_one_sided_p":wilcoxon(14,0),"rank_sum_4_exact_one_sided_p":wilcoxon(14,4)},
            "figure_mean_rank_sensitivity":figure_rank_envelope(a,exact),
            "S1_labeled_drug_case_memberships_not_unique_people":sum(int(r[1])for r in s1),
            "S2_TINDL_headline_count_p_lt_0_05":sum(q<.05 for q in pvals),"S2_TINDL_combined_fisher_p":float(combine_pvalues(pvals).pvalue),
            "S2_TINDL_holm_0_05_drug_positions_count":k,
            "S2_TINDL_Bonferroni_min_p_over_drugs":14*pvals[0],
            "S2_GAT_combined_fisher_p_versus_tindl":float(combine_pvalues([r[7] for r in dl]).pvalue)}
    print(json.dumps(record,indent=2,ensure_ascii=False))
if __name__=="__main__":main()
