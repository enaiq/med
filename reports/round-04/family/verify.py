#!/usr/bin/env python3
"""Reproduce FAMILY CI comparisons, with optional original-file checks."""
import argparse, concurrent.futures, hashlib, json, math, re, subprocess, time
from pathlib import Path
from statistics import NormalDist
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET


def clopper_pearson(x,n,alpha=.05):
    def probability(a,b,p):
        return sum(math.comb(n,k)*p**k*(1-p)**(n-k) for k in range(a,b+1))
    def root(fn, increasing):
        l,h=0.,1.
        for _ in range(64):
            m=(l+h)/2.
            if (fn(m)<alpha/2)==increasing: l=m
            else: h=m
        return (l+h)/2.
    return (root(lambda p:probability(x,n,p),True) if x else 0.,
            root(lambda p:probability(0,x,p),False) if x<n else 1.)


def rounded_interval_results(fields,check_scipy=False):
    nd=NormalDist(); z=nd.inv_cdf(.975); out=[]
    for r in fields["proportion_fields"]:
        x,n=r["events"],r["n"]
        cp=clopper_pearson(x,n)
        if check_scipy:
            from scipy.stats import binomtest
            ref=binomtest(x,n).proportion_ci(method="exact")
            assert all(math.isclose(i,j,abs_tol=2e-10) for i,j in zip(cp,ref))
        p=x/n; e=z*math.sqrt(p*(1-p)/n)
        result=dict(r,CP_95_pct=[100*b for b in cp],Wald_95_pct=[100*(p-e),100*(p+e)])
        assert [round(100*b,1) for b in cp]!=r["published_95_pct"]
        if r["outcome"]=="CBR" and r["arm"]=="Fulvestrant":
            assert [round(b,1) for b in result["Wald_95_pct"]]==r["published_95_pct"]
        out.append(result)
    return out


def between_arm_p(fields):
    rows=fields["proportion_fields"]
    got={}
    for a,c in zip(rows[::2],rows[1::2]):
        x,y=a["events"],c["events"]; n,m=a["n"],c["n"]
        x2=(n+m)*(x*(m-y)-y*(n-x))**2/(n*m*(x+y)*(n+m-x-y))
        got[a["outcome"]]=math.erfc(math.sqrt(x2/2))
    assert {k:round(v,3) for k,v in got.items()}=={"ORR":.347,"CBR":.023}
    return got


def cox_bounds(fields):
    main=fields["pfs_hr_from_abstract_results_discussion_Table2_Fig2"]
    forest=fields["pfs_hr_from_Fig4_Overall"]
    assert main[:2]==forest[:2] and main[3]==forest[3] and main[2]!=forest[2]
    H,L,U,_=main
    h=.005   # Half width of rounding to two decimals, conservatively inclusive.
    left_max=math.log((H+h)/(L-h))
    right_min=math.log((U-h)/(H+h))
    max_left_q=math.expm1(left_max)-left_max
    min_right_q=math.expm1(-right_min)+right_min
    min_center_main=math.sqrt((L-h)*(U-h))
    min_center_forest=math.sqrt((L-h)*(forest[2]-h))
    max_center_forest=math.sqrt((L+h)*(forest[2]+h))
    assert min_center_main>H+h
    assert min_center_forest<=H+h and max_center_forest>=H-h
    assert min_right_q>max_left_q
    return {"wald_HR_printing_interval":[H-h,H+h],"main_min_possible_wald_center":min_center_main,
            "forest_possible_wald_center":[min_center_forest,max_center_forest],
            "main_lr_max_left_log_distance":left_max,"main_lr_min_right_log_distance":right_min,
            "main_lr_upper_left_loss_divided_by_information":max_left_q,
            "main_lr_lower_right_loss_divided_by_information":min_right_q}


def source_checks(m,local=None):
    def get(v):
        if local:
            b=(local/v["url"].rsplit("/",1)[-1]).read_bytes()
        else:
            for retry in range(4):
                try:
                    with urllib.request.urlopen(v["url"],timeout=45) as res:b=res.read()
                    break
                except (urllib.error.URLError,TimeoutError):
                    if retry==3:raise
                    time.sleep(1+retry)
        assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"]
        return b
    m=m["primary_artifacts"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: data=dict(zip(m,pool.map(get,m.values())))
    root=ET.fromstring(data["article_xml"])
    base_table=root.find('.//*[@id="Tab1"]')
    rows=[[ " ".join("".join(c.itertext()).split()) for c in row] for row in base_table.findall(".//tr")]
    assert ["≥20%","79 (75.2)","74 (70.4)"] in rows and ["<20%","26 (24.8)","31 (29.6)"] in rows
    table=root.find('.//*[@id="Tab2"]')
    table_rows={k:v for k,*v in [[" ".join("".join(c.itertext()).split()) for c in x] for x in table.findall(".//tr")] if k}
    assert table_rows["ORR"]==["12 (11.4)","8 (7.6)","0.347"]
    assert table_rows["CBR"]==["101 (96.2)","92 (87.6)","0.023"]
    assert all(s in " ".join(table_rows["PFS"]) for s in ("0.003","0.63","0.47–0.99"))
    assert ["5.2–17.6","2.5-12.8",""] in [[" ".join("".join(c.itertext()).split()) for c in x][1:] for x in table.findall(".//tr")]
    assert ["92.5–99.9","81.2–94.0",""] in [[" ".join("".join(c.itertext()).split()) for c in x][1:] for x in table.findall(".//tr")]
    sap=subprocess.check_output(["pdftotext","-layout","-","-"],input=data["protocol_with_sap"]).decode(errors="replace")
    hit=0
    for p in sap.split(chr(12)):
        a=" ".join(p.split())
        if re.search(r"ORR and CBR.{1,170}Clopper-Pearson",a,re.IGNORECASE):hit+=1
    assert hit>=2
    return sorted(data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true",help="verify source hashes, XML rows and protocol text; pdftotext required")
    p.add_argument("--directory",type=Path,help="use copies named as in evidence.json instead of downloading")
    p.add_argument("--scipy",action="store_true",help="also compare binomial endpoints to SciPy")
    a=p.parse_args()
    m=json.loads(Path(__file__).with_name("evidence.json").read_text())
    out={"proportions":rounded_interval_results(m["source_fields"],a.scipy),
         "cox_rounding_and_profile_bounds":cox_bounds(m["source_fields"]),
         "between_arm_pearson_p":between_arm_p(m["source_fields"])}
    if a.sources or a.directory:out["originals_verified"]=source_checks(m,a.directory)
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=="__main__":main()
