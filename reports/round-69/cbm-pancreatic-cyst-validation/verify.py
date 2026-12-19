#!/usr/bin/env python3
"""Recalculate the public aggregate tables. Python 3 + SciPy + PyMuPDF."""
import argparse
import hashlib
import json
import math
import re
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import fitz
import numpy as np
from scipy.stats import chi2_contingency, fisher_exact, norm, t

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9630525.1/"
SOURCES = {
    "PMC9630525.1.xml": "2d831a42847b94a74c9f858063c6effef742a02122b80ef1d9b31595b374b273",
    "PMC9630525.1.pdf": "f1e6b49485715bbc5cdec34484e75914bcbf54bc61cf52f0db15c04c8dfed3e4",
}

def read(name, local):
    if local is None:
        req = urllib.request.Request(BASE + name, headers={"User-Agent":"Public aggregate replication (DOI 10.20892/j.issn.2095-3941.2022.0258)"})
        with urllib.request.urlopen(req, timeout=60) as f:
            data = f.read()
    else:
        data = (local / name).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SOURCES[name]:
        raise ValueError(f"{name} SHA-256: {digest} != {SOURCES[name]}")
    return data

def element_text(e):
    return " ".join("".join(e.itertext()).split())

def tab(root, name):
    table = root.find(f".//table-wrap[@id='{name}']")
    return [[element_text(c) for c in row] for row in table.findall(".//tr")]

def integer(cell):
    return int(re.match(r"\d+", cell).group())

def percent(cell):
    return re.search(r"\(([\d.]+)\)",cell).group(1)

def same(x, printed, digits):
    rounded = Decimal(str(x)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)
    return rounded == Decimal(printed)

def match_p(v, label):
    label = label.rstrip("*").strip()
    return v < float(label[1:].strip()) if label.startswith("<") else same(v,label,3)

def rounded(v):
    return float(f"{v:.12g}")

def lp_and_logistic(b0, m0, b1, m1):
    n0, n1 = b0+m0, b1+m1
    p0, p1 = m0/n0, m1/n1
    d = p1-p0
    df = n0+n1-2
    se = math.sqrt((n0*p0*(1-p0) + n1*p1*(1-p1))/df * (1/n0+1/n1))
    # Independent OLS normal-equation route over four aggregate sufficient statistics.
    xx=np.array([[n0+n1,n1],[n1,n1]],dtype=float)
    xy=np.array([m0+m1,m1],dtype=float)
    beta=np.linalg.solve(xx,xy)
    mse=(m0+m1-float(beta@xy))/df
    se_ols=math.sqrt(float(np.linalg.inv(xx)[1,1])*mse)
    assert math.isclose(float(beta[1]),d,rel_tol=1e-12,abs_tol=1e-12)
    assert math.isclose(se_ols,se,rel_tol=1e-12,abs_tol=1e-12)
    unpooled = math.sqrt(p0*(1-p0)/(n0-1) + p1*(1-p1)/(n1-1))
    z, tt = float(norm.ppf(.975)), float(t.ppf(.975,df))
    pt = float(2*t.sf(abs(d/se),df))
    pn = float(2*norm.sf(abs(d/se)))
    lp_normal = [math.exp(d), math.exp(d-z*se), math.exp(d+z*se)]
    lp_t = [math.exp(d), math.exp(d-tt*se), math.exp(d+tt*se)]
    lp_unpooled = [math.exp(d), math.exp(d-z*unpooled), math.exp(d+z*unpooled)]
    log_or = math.log(m1*b0/(m0*b1))
    log_se = math.sqrt(1/m0+1/m1+1/b0+1/b1)
    logit = [math.exp(v) for v in [log_or, log_or-z*log_se, log_or+z*log_se]]
    p_logit = float(2*norm.sf(abs(log_or/log_se)))
    table = [[b0,m0],[b1,m1]]
    rr = p1/p0
    rr_se = math.sqrt(1/m0-1/n0+1/m1-1/n1)
    return {
        "exp_linear_pooled_normal_ci_t_p":lp_normal+[pt],
        "exp_linear_pooled_t_ci_t_p":lp_t+[pt],
        "exp_linear_pooled_normal_ci_normal_p":lp_normal+[pn],
        "exp_linear_unpooled_normal_ci_normal_p":lp_unpooled+[float(2*norm.sf(abs(d/unpooled)))],
        "unadjusted_logistic_wald":logit+[p_logit],
        "unadjusted_logistic_wald_ci_pearson_score_p":logit+[float(chi2_contingency(table,correction=False).pvalue)],
        "unadjusted_logistic_wald_ci_fisher_p":logit+[float(fisher_exact(table).pvalue)],
        "unadjusted_risk_ratio_wald":[rr, rr*math.exp(-z*rr_se),rr*math.exp(z*rr_se),float(2*norm.sf(abs(math.log(rr)/rr_se)))],
    }

def table1(root):
    body=tab(root,"tb001")
    assert body[0][4:]==["Malignant (%)","OR (95% CI)","P"]
    targets=list(map(integer,body[1][3:5]))
    assert len(body[2:]) == 66 and targets == [121,83]
    rows, totals, gates, literal_crp=[],{}, {},None
    for i in range(2,len(body),2):
        x,y=body[i:i+2]
        b0,m0,b1,m1 = [integer(c) for c in x[3:5]+y[3:5]]
        assert [b0+m0,b1+m1] == [integer(x[2]),integer(y[2])]
        if [b0+b1,m0+m1] != targets:
            assert x[0].startswith("CRP ") and [b0+b1,m0+m1] == targets[::-1] and literal_crp is None
            pcs = [percent(c) for c in x[3:5]+y[3:5]]
            raw = [b0,m0,b1,m1]
            literal_fit = lp_and_logistic(*raw)["exp_linear_pooled_normal_ci_t_p"]
            literal_crp = {"published_counts_b0_m0_b1_m1":raw, "published_cell_percent":pcs,
                           "denominators_for_printed_percent":[83,121,83,121],
                           "all_4_percents_match_opposite_denominators":all(same(100*n/d,p,1) for n,p,d in zip(raw,pcs,[83,121,83,121])),
                           "literal_linear_fingerprint":[rounded(v) for v in literal_fit]}
            b0,m0,b1,m1=m0,b0,m1,b1
        assert [b0+b1,m0+m1] == targets
        m = re.fullmatch(r"([\d.]+) \(([\d.]+)[–-]([\d.]+)\)",x[5])
        assert m,x
        printed=list(m.groups())+[x[6]]
        fits=lp_and_logistic(b0,m0,b1,m1)
        row={"table1_data_rows":[i-1,i], "variable":x[0],"levels":[x[1],y[1]],
             "counts_b0_m0_b1_m1":[b0,m0,b1,m1],"display_or_lower_upper_p":printed}
        for key,val in fits.items():
            matched=[same(q,s,2) for q,s in zip(val[:3],printed[:3])]+[match_p(val[3],printed[3])]
            counts=totals.setdefault(key,Counter())
            counts.update(a for a,m in zip(["point","lower","upper","p","all_4"],matched+[all(matched)]) if m)
            gates.setdefault(key,set())
            if val[3]<.15: gates[key].add(x[0])
        row["exp_linear_pooled_normal_ci_t_p"] = [rounded(v) for v in fits["exp_linear_pooled_normal_ci_t_p"]]
        row["unadjusted_logistic_wald"] = [rounded(v) for v in fits["unadjusted_logistic_wald"]]
        rows.append(row)
    expected = {"point","lower","upper","p","all_4"}
    totals = {k:{m:v[m] for m in sorted(expected)} for k,v in totals.items()}
    key="exp_linear_pooled_normal_ci_t_p"
    gate_out={k:{"count":len(v),"linear_only":sorted(gates[key]-v),"alternative_only":sorted(v-gates[key])} for k,v in gates.items()}
    assert literal_crp is not None and literal_crp["all_4_percents_match_opposite_denominators"]
    assert set(totals[key].values()) == {33}
    return {"cohort_benign_malignant":targets,"comparisons":len(rows),"match_counts":totals,"screen_p_lt_0_15":gate_out,
            "crp_as_printed_control":literal_crp,"rows":rows}

def table2(root):
    body=tab(root,"tb002")
    matched=Counter()
    for i in range(2,len(body),2):
        x,y=body[i:i+2]
        data=[list(map(integer,c[3:5])) for c in [x,y]]
        assert [sum(a) for a in zip(*data)]==[204,86]
        for name,p in [("pearson",chi2_contingency(data,correction=False).pvalue),
                       ("pearson_yates",chi2_contingency(data,correction=True).pvalue),
                       ("fisher_two_sided",fisher_exact(data).pvalue)]:
            matched[name] += int(same(float(p),x[5],3))
    x,y=next((body[i:i+2] for i in range(2,len(body),2) if body[i][0].startswith("MCHC ")))
    return {"number_of_tests":(len(body)-2)//2,"p_match_counts":dict(matched),
            "mchc_levels":[x[1],y[1]],"high_counts_development_validation":list(map(integer,y[3:5]))}

def table3(root):
    body=tab(root,"tb003")
    assert body[1][1:3]==["< 0.5","≥ 0.5"]
    assert [body[i][0] for i in [4,5,8,9,12,13]] == ["No. of benign","No. of malignant"]*3
    b=[[int(y) for y in body[i][1:3]] for i in [4,8]]
    m=[[int(y) for y in body[i][1:3]] for i in [5,9]]
    assert [sum(r) for r in zip(*b)] == list(map(int,body[12][1:3]))
    assert [sum(r) for r in zip(*m)] == list(map(int,body[13][1:3]))
    ev=sum(map(sum,m)); ne=sum(map(sum,b))
    assert [ev,ne]==[83,121]
    def classification(tp,tn,pos,neg):
        return {"true_positive":tp,"true_negative":tn,"positives":pos,"negatives":neg,
                "sensitivity":rounded(tp/pos),"specificity":rounded(tn/neg),"accuracy":rounded((tp+tn)/(pos+neg))}
    validation=[]
    for tp in range(34):
        for tn in range(54):
            vals=classification(tp,tn,33,53)
            if all(same(100*vals[k], p, 1) for k,p in zip(["sensitivity","specificity","accuracy"],["93.9","84.9","88.4"])):
                validation.append(vals)
    # Conditional sign-null: fix discordant totals separately in cases/controls.
    # The integer numerator compares the exact NRI tails without float ties.
    de=m[0][1]+m[1][0]; dn=b[0][1]+b[1][0]
    obs=abs((m[0][1]-m[1][0])*ne+(b[1][0]-b[0][1])*ev)
    extreme=sum(math.comb(de,x)*math.comb(dn,y) for x in range(de+1) for y in range(dn+1)
                if abs((2*x-de)*ne+(2*y-dn)*ev)>=obs)
    return {"threshold_probability":"0.5","malignant_reclassification":m,"benign_reclassification":b,
            "independent_exact_two_sided_conditional_sign_test":{"discordant_malignant_benign":[de,dn],"extreme_allocations":extreme,
                "all_allocations":2**(de+dn),"p":rounded(extreme/2**(de+dn))},
            "event_nri":rounded((m[0][1]-m[1][0])/ev),
            "nonevent_nri":rounded((b[1][0]-b[0][1])/ne),
            "nri":rounded((m[0][1]-m[1][0])/ev+(b[1][0]-b[0][1])/ne),
            "baseline_development":classification(sum(m[1]),sum(b[0]),ev,ne),
            "nomogram_development":classification(m[0][1]+m[1][1],b[0][0]+b[1][0],ev,ne),
            "external_matrix_from_body_reported_metrics":validation}

def points_pdf(data):
    doc=fitz.open(stream=data,filetype="pdf")
    p=doc[7]
    words=p.get_text("words")
    def wordval(s, ylo,yhi):
        a,=[w for w in words if w[4]==s and ylo<w[1]<yhi]
        return (a[0]+a[2])/2
    t1=wordval("0",493,495); t2=wordval("550",493,495)
    p1=wordval("0",348,351); p2=wordval("100",348,351)
    m=[w for w in words if w[4]=="345.5" and 420<w[1]<440]
    symbols=[w for w in words if w[4] in ["≤",">"] and 420<w[1]<443]
    assert len(m)==2 and any(w[4]==">" and abs(w[1]-421)<1 for w in symbols)
    upper=min(m,key=lambda a:a[1])
    above,=[w for w in symbols if w[4]==">" and abs(w[1]-upper[1])<.6]
    high_center=(above[0]+upper[2])/2
    # PDF extracted word merges both 0.5 and 0.6; take first three glyphs.
    chars=[]
    for b in p.get_text("rawdict")["blocks"]:
        for l in b.get("lines",[]):
            if 509<l["bbox"][1]<511:
                cs=[c for s in l["spans"] for c in s["chars"]]
                joined="".join(c["c"] for c in cs)
                match=re.search(r"0\.5",joined)
                if match: chars.extend(cs[match.start():match.end()])
    assert "".join(c["c"] for c in chars)=="0.5"
    xhalf=(chars[0]["bbox"][0]+chars[-1]["bbox"][2])/2
    def total(x): return (x-t1)/(t2-t1)*550
    x4=wordval("0.4",509,511)
    x_t=t1+(t2-t1)*192.5/550
    assert x4 < x_t < xhalf
    return {"pdf_1_based_page":8,"journal_page":1510,"figure":"2B","mchc_label":345.5,
            "approx_mchc_high_points_from_label_center":round((high_center-p1)/(p2-p1)*100,2),
            "approx_p_half_total_points_from_label_center":round(total(xhalf),2),
            "approx_p_0_4_total_points_from_label_center":round(total(x4),2),
            "text_reported_youden_score":192.5,"glyph_centers_x_pdf_points":{"total_0":round(t1,3),"total_550":round(t2,3),"probability_0_4":round(x4,3),"probability_0_5":round(xhalf,3),"score_192_5":round(x_t,3)}}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path,help="Directory of two official snapshots; otherwise fetch the public URLs")
    args=p.parse_args()
    xml=read("PMC9630525.1.xml",args.source_dir); pdf=read("PMC9630525.1.pdf",args.source_dir)
    root=ET.fromstring(xml)
    abstract=element_text(root.find(".//article-meta/abstract"))
    fraction=re.search(r"33 \(([\d.]+)%\)",abstract)
    assert fraction and fraction.group(1)=="38.7"
    print(json.dumps({
        "DOI":"10.20892/j.issn.2095-3941.2022.0258","source_sha256":SOURCES,
        "table1":table1(root),"table2":table2(root),"table3":table3(root),"figure2b":points_pdf(pdf),
        "validation_prevalence":{"malignant":33,"total":86,"printed_abstract_percent":float(fraction.group(1)),
                                 "implied_percent":rounded(3300/86)},
    },ensure_ascii=False,indent=2))
if __name__=="__main__":
    main()
