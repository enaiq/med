#!/usr/bin/env python3
"""Check published aggregate survival, recurrence, and endpoint roles; no patient records."""
import argparse
import fractions
import hashlib
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import urllib.request
import xml.etree.ElementTree as E

H = Path(__file__).resolve().parent
F = fractions.Fraction


def squish(s):
    s = s.replace("·", ".").replace("•", ".").replace("−", "-")
    return " ".join(s.split())


def flat(e):
    return squish("".join(e.itertext()))


class HtmlText(HTMLParser):
    def __init__(self):
        super().__init__()
        self.data = []

    def handle_data(self, t):
        self.data.append(t)


def html(p):
    g = HtmlText()
    g.feed(p.read_text())
    return squish(" ".join(g.data))


def get_pdf(p, first, last, crop=()):
    return subprocess.check_output(["pdftotext","-layout","-f",str(first),"-l",str(last),*crop,str(p),"-"],
                                   stderr=subprocess.DEVNULL).decode("utf-8")


def words(text, *wanted):
    t = squish(text)
    for x in wanted:
        assert x in t, x


def raw(root, s, sources):
    for file, meta in sources["verification_inputs"].items():
        b = (root/file).read_bytes()
        if meta.get("pinned_sha256"):
            assert hashlib.sha256(b).hexdigest() == meta["pinned_sha256"], file
    exp = {5:(17,18),7:(17,34),9:(27,36),11:(7,16)}
    for page,(a,b) in exp.items():
        t = get_pdf(root/"post-supp.pdf",page,page)
        assert re.search(rf"Postoperative recurrence\s+{a}\(\S+\)\s+{b}\(\S+\)",t),page
    t=get_pdf(root/"post-supp.pdf",7,7)
    assert re.search(r"Locoregional recurrence\s+4\(4.4\)\s+30\(18.0\)\s+0.0001",t)
    assert re.search(r"Locoregional only\s+3\s+20",t)
    assert re.search(r"Locoregional \+ distant\s+4\s+10",t)
    x=E.parse(root/"post-pubmed.xml")
    t=" ".join(flat(a) for a in x.findall(".//Article/Abstract/AbstractText"))
    words(t,"274","279","55 deaths","38 deaths","34 events","52 events","81.7%","82.0%","0.41-0.97")
    for p in ["post-fig1.jpg","post-fig2.jpg"]:
        assert (root/p).read_bytes()[:2]==bytes([255,216]),p

    x=E.parse(root/"calgb23.xml")
    t=flat(x.getroot())
    words(t,"primary end point was disease-free survival","death from any cause","63.6% (95% CI, 57.9 to 68.8)","64.1% (95% CI, 58.5 to 69.0)",
          "0.83 to 1.24","all deaths were censored","70.2% (95% CI, 64.6 to 75.1)","71.2% (95% CI, 65.8 to 75.9)",
          "5 patients were converted","10 from their assigned sublobar resection to lobar resection")
    words(flat(E.parse(root/"calgb-erratum.xml").getroot()),"Nodal stations sampled","Nodes sampled")
    words(html(root/"cctg-2022.html"),"0.999","0.816 - 1.224","63.9%","64.3%")
    z=json.loads((root/"calgb-reg.json").read_text())["protocolSection"]
    assert z["identificationModule"]["nctId"]=="NCT00499330"
    assert z["designModule"]["studyType"]=="INTERVENTIONAL"
    assert "randomized" in z["identificationModule"]["officialTitle"].lower()
    assert "randomized to 1 of 2 treatment arms" in z["descriptionModule"]["detailedDescription"]
    assert any("disease free survival" in w["measure"].lower().replace("-"," ") for w in z["outcomesModule"]["primaryOutcomes"])
    z=E.parse(root/"jcog22-pubmed.xml")
    t=" ".join(flat(e) for e in z.findall(".//Article/Abstract/AbstractText"))
    words(t,"minimisation method","primary endpoint was overall survival","relapse-free survival","1106 patients","0.663","0.0082","3.5%")
    t=get_pdf(root/"jcog-protocol.pdf",2,4)
    assert re.search(r"Primary endpoint\s*：\s*全生存期間",t)
    assert "無再発生存期間" in t
    t=get_pdf(root/"jcog-csr.pdf",6,6)
    words(t,"0.663","0.0082","0.9889","83.6%","79.8%","0.864","11.2%")
    words(html(root/"japan-reg.html"),"UMIN000002317","randomised trial")

    t=re.sub(r"\s+","",get_pdf(root/"cjco-http.pdf",2,2))
    words(t,"按倾向匹配法分为","回报率仅为3.5%","94.3%")
    for yr,page in [(2023,"2049"),(2024,"817")]:
        t=get_pdf(root/f"cma{yr}.pdf",13,13)
        words(t,page,"无复发生存率","CALGB140503")
    t=get_pdf(root/"cma2024.pdf",13,13,("-x","0","-y","0","-W","308","-H","825"))
    assert "无病生存率" in re.sub(r"\s+","",t)
    t=get_pdf(root/"cma2023.pdf",12,12)
    assert "无病生存率" in t
    words(flat(E.parse(root/"2022-zh-lung.xml").getroot()), "5年无复发生存率分别为63.6%和64.1%")
    words(html(root/"china-cancer-html.html"),"5年无复发生存率在亚肺叶切除组为63.6%","肺叶切除组为64.1%","92.4%和86.1%")
    p=html(root/"local2026.html")
    words(p,"p<0.001","p=0.989","83.0% vs. 79.8%","63.9%和64.3%（HR=1.01）")
    print(f"Verified {len(sources['verification_inputs'])} original public objects.",file=sys.stderr)


def fishers(x,n,y,m):
    k=x+y
    def w(i):return math.comb(n,i)*math.comb(m,k-i)
    return float(F(sum(w(i) for i in range(max(0,k-m),min(n,k)+1) if w(i)<=w(x)),math.comb(n+m,k)))


def pearson(a,n,b,m):
    return math.erfc(math.sqrt((n+m)*(a*m-b*n)**2/(2*n*m*(a+b)*(n+m-a-b))))


def from_ci(hr, ci, level=.95, null=1):
    z=1.959963984540054 if level==.95 else 1.6448536269514722
    se=math.log(ci[1]/ci[0])/(2*z)
    stat=math.log(hr/null)/se
    return {"se_log_hr":se, "two_sided":math.erfc(abs(stat)/math.sqrt(2)), "one_sided_lower":.5*math.erfc(-stat/math.sqrt(2))}


def by_arm(d):
    n,c=d["at_risk"],d["censored"]
    assert len(n)==len(c)==12 and c[0]==n[-1]==0
    ev = [a-b-x for a,b,x in zip(n,n[1:],c[1:])]
    assert all(x>=0 for x in ev)
    assert sum(ev)==n[0]-sum(c)
    lower=upper=F(1)
    for a,cens,x in zip(n[:5],c[1:6],ev[:5]):
        lower*=F(a-cens-x,a-cens)
        upper*=F(a-x,a)
    lo,hi=float(lower*100),float(upper*100)
    label=d["published_km_5y_pct"]
    assert max(lo,label-.05)<=min(hi,label+.05),(lo,hi,d)
    return {"event_counts_by_year":ev,"total_events":sum(ev),"events_through_5y":sum(ev[:5]),
            "censored_total":sum(c),"km_5y_bounds_pct":[lo,hi],"printed_5y_pct":label}


def compute(s):
    h,c,j,zh=[s[k] for k in ["hattori_2024","calgb_140503","jcog_0802_main","chinese_reporting"]]
    groups={k:by_arm(v) for k,v in h["figure_1"].items()}
    assert [groups[k]["total_events"] for k in ["os_lobectomy","os_segmentectomy"]]==h["os_deaths_abstract"]
    rfs_counts=[groups[k]["total_events"] for k in ["rfs_lobectomy","rfs_segmentectomy"]]
    r=h["supplement_postoperative_recurrence"]
    age=[sum(v) for v in zip(r["S2_age_ge70"],r["S3_age_lt70"])]
    sex=[sum(v) for v in zip(r["S4_male"],r["S5_female"])]
    assert age==sex==h["numbers_printed_adjacent_to_rfs_in_abstract"]
    loc=h["supplement_locoregional_recurrence"]
    ages_raw=[sum(v) for v in zip(loc["S2_age_ge70"],loc["S3_age_lt70_print"])]
    sexes=[sum(v) for v in zip(loc["S4_male"],loc["S5_female"])]
    x=sum(loc["S3_young_lobectomy_loco_only_and_both"])
    ages_types=[loc["S2_age_ge70"][0]+x,ages_raw[1]]
    assert ages_types==sexes==loc["abstract"]
    a,b=loc["S3_young_sample"]
    y=loc["S3_age_lt70_print"][1]
    ay=loc["S3_age_lt70_print"][0]
    assert round(100*x/a,1)==loc["S3_young_lobectomy_print_pct"]
    primary=from_ci(j["os_hr"],j["os_ci"])
    last=from_ci(j["final_os_hr"],j["final_os_ci"])
    calgb=from_ci(c["main_dfs_hr"],c["main_dfs_hr_90_ci"],.90,c["noninferiority_hr_margin"])
    assert abs(primary["one_sided_lower"]-j["os_superiority_p"])<.001
    assert primary["one_sided_lower"]>zh["local_2026_os_primary_report_p_upper"]
    for name, (v,w) in [("primary",j["first_local_pct"]),("long",j["final_local_pct"])]:
        a0,b0=j["randomized_n"]
        for k,n in [(v,a0),(w,b0)]:
            assert len([i for i in range(n+1) if round(i/n*100,1)==k])==1
    recdef_gap=[round(r-d,3) for r,d in zip(c["posthoc_rfs_5y_pct"],c["main_dfs_5y_pct"])]
    z=[c["randomized_n"][0]-c["cross_from_sublobar_to_lobar"]+c["cross_from_lobar_to_sublobar"],
       c["randomized_n"][1]-c["cross_from_lobar_to_sublobar"]+c["cross_from_sublobar_to_lobar"]]
    assert z[0]==sum(c["posthoc_actually_received_segment_and_wedge"])
    return {
        "figure1_rebuilt":groups,"hattori_fig_rfs":rfs_counts,"hattori_abstract_following_rfs":age,
        "hattori_figure_minus_true_recurrence_counts":[a-b for a,b in zip(rfs_counts,age)],
        "hattori_locoregional_totals_raw_age_vs_corrected_age_and_sex":[ages_raw,ages_types,sexes],
        "hattori_s3_lobectomy_literal_and_components":{"published_n":ay,"implied_n":x,"denominator":a,"published_count_over_denominator_pct":100*ay/a,"implied_count_over_denominator_pct":100*x/a,
         "fisher_two_sided_with_published_count":fishers(ay,a,y,b),"fisher_two_sided_with_component_count":fishers(x,a,y,b),
         "pearson_with_published_count":pearson(ay,a,y,b),"pearson_with_component_count":pearson(x,a,y,b)},
        "calgb_rfs_minus_dfs_percentage_points":recdef_gap,"calgb_after_crossovers_sublobar_lobar":z,
        "calgb_ni_margin_ci_based_normal_approximation":calgb,"jcog_os_primary_ci_based_normal_approximation":primary,
        "jcog_os_ten_year_ci_based_normal_approximation":last,
        "jcog_rfs_ci_based_normal_approximation":from_ci(j["rfs_hr"],j["rfs_ci"]),
        "jcog_ten_year_domestic_vs_original_segment_pp":round(zh["local_2026_os_10y_pct"][0]-j["os_10y_pct"][0],3)
    }


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--raw-dir",type=Path)
    p.add_argument("--fetch",action="store_true")
    a=p.parse_args()
    s=json.loads((H/"source-values.json").read_text()); sources=json.loads((H/"sources.json").read_text())
    if a.fetch:
        assert a.raw_dir is not None,"--fetch needs --raw-dir"
        a.raw_dir.mkdir(parents=True,exist_ok=True)
        for name,meta in sources["verification_inputs"].items():
            p=a.raw_dir/name
            if not p.exists():
                req=urllib.request.Request(meta["url"],headers={"User-Agent":"Mozilla/5.0 (public research audit)"})
                with urllib.request.urlopen(req,timeout=65) as r:p.write_bytes(r.read())
    if a.raw_dir:
        raw(a.raw_dir,s,sources)
    print(json.dumps(compute(s),ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
