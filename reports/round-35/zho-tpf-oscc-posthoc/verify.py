#!/usr/bin/env python3
"""Verify the NCT01542931 clinical and publication audit from aggregate evidence."""
import argparse
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
from statistics import NormalDist
from urllib.request import Request, urlopen
from zipfile import ZipFile

Z95 = NormalDist().inv_cdf(.975)

def p2(z):
    return math.erfc(abs(z)/math.sqrt(2))

def approx_wald(h, ci):
    l,u=ci
    s=math.log(u/l)/(2*Z95)
    return math.sqrt(l*u),p2(math.log(h)/s),p2(math.log(math.sqrt(l*u))/s)

def chi2_2x2(a,b,c,d):
    x=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return x,math.erfc(math.sqrt(x/2))

def read_source(url, sha):
    with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=24) as fh:
        data=fh.read()
    assert hashlib.sha256(data).hexdigest()==sha
    print("Original-source SHA-256 confirmed:",sha,url)
    return data

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true")
    a=p.parse_args()
    d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    f=d["roc"]["files"]
    assert f["S1"]["rows"]==f["S4"]["rows"] and f["S1"]["sha"]!=f["S4"]["sha"]
    assert f["S1"]["rows"]!=f["S2"]["rows"] and f["S1"]["rows"]!=f["S3"]["rows"]
    print("Equal OS/DMFS workbook data cells:", sum(map(len,f["S1"]["rows"][1:31])))
    for r,img in zip(d["roc"]["endpoints"],d["roc"]["figure_reading"]["pixels"]):
        assert r["panel"]==img[1]
        rows=f[r["sheet"]]["rows"]
        vals=rows[1:-1]
        assert len(vals)==30 and "top 30" in rows[-1][0]
        assert all(abs(v[2]+v[3]-1-v[4])<1e-13 for v in vals)
        j=max(v[4] for v in vals)
        assert j==vals[0][4]
        limit=.5+j-j*j/2
        assert r["published_auc"]-.0005>limit
        assert vals[0][2]<img[5]
        print(r["endpoint"],"max Youden %.9f AUC bound %.9f published %.3f" % (j,limit,r["published_auc"]),
              "| sheet sensitivity %.6f; image %.5f–%.5f" % (vals[0][2],img[5],img[6]))

    n=d["cohorts"]["dn2024"]
    sums=lambda p,q: [x+y for x,y in zip(n[p],n[q])]
    byage=sums("table1_age_lt60","table1_age_ge60")
    assert byage==sums("table1_female","table1_male")==sums("table1_stageIII","table1_stageIVA")==[62,66,73,55]
    assert sum(n["table1_age_lt60"])==168 and sum(n["table1_age_ge60"])==88
    assert n["text_dnlr_2x2"]==[62,66,55,73]
    done=n["table2_completed_dnlr_2x2"]
    assert done[2]>n["text_dnlr_2x2"][2] and all(x<=y for x,y in zip(done,byage))
    print("Low/high by control/TPF. Table 1:",byage,"prose:",n["text_dnlr_2x2"],"Table 2 complete:",done)
    print("Control and TPF stage tests:",chi2_2x2(50,12,43,23),chi2_2x2(49,24,35,20))
    for k,r in n["stageIII_low_dnlr_logrank"].items():
        assert abs(math.erfc(math.sqrt(r[0]/2))-r[1])<.0006
        print("Stage III + low dNLR",k,"P recalculated from reported chi-square",
              math.erfc(math.sqrt(r[0]/2)))

    r=d["cohorts"]["lnr"]
    min_frac=r["min_positive_nodes"]/r["maximum_nodes_examined_per_positive_case"]
    assert r["fig_caption_cutoff"]<min_frac<r["body_cutoff"]
    assert r["pN_positive"]==r["positive_low"]+r["positive_high"]
    print("LNR bound %.3f; caption classifies high/low pN+ = %d/0; text %d/%d" %
          (min_frac,r["pN_positive"],r["positive_high"],r["positive_low"]))
    s=d["stats"]
    c=s["dn_dfs_control"]
    assert c["china_2023_ci"]==c["journal_table4_ci"]
    assert c["hr"]>c["preprint_ci"][1] and c["journal_body_ci"]==c["journal_abstract_ci"][::-1]
    b=s["table4_control_bmi_overweight_os"]
    assert b["hr"]<b["ci"][0]
    for label in ("table6_tpf_dnlr_dfs","table6_tpf_dnlr_lrfs_control"):
        z=s[label]
        print(label,"point %.3f, interval %s, printed P %.3f; log-Wald centre, point P, centre P" %
              (z["hr"],z["ci"],z["p"]),approx_wald(z["hr"],z["ci"]))

    if a.sources:
        src=d["originals"]
        dna=src["dn"]; lnr=src["lnr"]
        raw=read_source(dna["supp"],dna["supp_sha256"])
        with ZipFile(BytesIO(raw)) as data:
            for k,m in f.items():
                name="supplementary table "+k+".xlsx"
                assert hashlib.sha256(data.read(name)).hexdigest()==m["sha"]
                print("Workbook bytes confirmed",name,m["sha"])
        read_source(dna["fig1"],dna["fig1_sha256"])
        read_source(lnr["fig1"],lnr["fig1_sha256"])

if __name__=="__main__":
    main()
