#!/usr/bin/env python3
"""POLARIX aggregate-data audit. Python standard library; --sources uses pdftotext."""
import argparse
import csv
import concurrent.futures
import hashlib
import html
import io
import json
import math
import pathlib
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET

Z95 = 1.959963984540054
T95_DF1 = 12.706204736432095

def fail_unless(ok, label):
    if not ok:
        raise AssertionError(label)

def normal_prop(x, n):
    p = x / n
    v = p * (1-p) / n
    h = Z95 * math.sqrt(v)
    return p, v, (p-h, p+h)

def pool_two(a, b):
    ps = [a[0], b[0]]
    w = [1/a[1], 1/b[1]]
    W = sum(w)
    m = sum(a*b for a,b in zip(ps,w)) / W
    q = sum(w*(p-m)**2 for w,p in zip(w,ps))
    fail_unless(q < 1, "DL tau² is zero for these two rows")
    hk = math.sqrt(q/W)
    t = m/hk
    return dict(point=m, weight1_percent=100*w[0]/W, Q=q,
                Q_p=math.erfc(math.sqrt(q/2)), hksj_CI=(m-T95_DF1*hk,m+T95_DF1*hk),
                hksj_t=t, hksj_p=2*math.atan(1/abs(t))/math.pi)

def rounded_p(x, y):
    return 1 - (100-x)/(100-y)

def geo_interaction(rows):
    logs = [math.log(r["pfs_hr"][0]) for r in rows]
    vs = [(math.log(r["pfs_hr"][2]/r["pfs_hr"][1]) / (2*Z95))**2 for r in rows]
    nw = sum(1/v for v in vs[1:])
    pooled_other = sum(l/v for l,v in zip(logs[1:],vs[1:]))/nw
    delta = logs[0]-pooled_other
    se = math.sqrt(vs[0]+1/nw)
    return {"other_HR":math.exp(pooled_other), "HR_ratio":math.exp(delta),
            "CI":[math.exp(delta-Z95*se),math.exp(delta+Z95*se)],
            "nominal_p":math.erfc(abs(delta/se)/math.sqrt(2))}

def calculation(e):
    t=e["displayed"]
    gl=t["global_eot_bicr_cr"]
    ws=t["westin_eot_irc_cr"]
    w=normal_prop(ws["cr"],ws["n"])
    k=gl["cr"][0]
    ext=t["expanded"]["n"][0]
    g=gl["n"][0]
    meta_p=t["meta_rct_morschhauser_cr_ci"]
    a=normal_prop(k,ext)
    wrong=pool_two(a,w)
    clean=pool_two(normal_prop(k,g),w)
    def roundmatch(p,v):
        return round(v[0],2)==p[0] and tuple(round(x,2) for x in v[2])==tuple(p[1:])
    def match(x):
        s=normal_prop(x,ext)
        if not roundmatch(meta_p,s):
            return False
        a=pool_two(s,w)
        H=t["meta_rct_HK"]
        return (round(a["weight1_percent"],2)==t["meta_rct_morschhauser_weight_pct"]
                and round(100-a["weight1_percent"],2)==t["meta_rct_westin_weight_pct"]
                and round(a["Q"],2)==t["meta_rct_Q"]["q"]
                and round(a["Q_p"],3)==t["meta_rct_Q"]["p"]
                and (round(a["point"],2),*[round(h,2) for h in a["hksj_CI"]])==(H["value"],H["lcl"],H["ucl"])
                and round(a["hksj_t"],2)==H["t"]
                and round(a["hksj_p"],3)==H["p"])
    match_counts=[x for x in range(1,ext) if match(x)]
    fail_unless(match_counts==[343] and roundmatch(t["meta_rct_westin_cr_ci"],w),
                "unique Fig.1A reconstructed numerator and Westin control")
    tt=t["meta_table1_N"]
    cr_total=sum(t["meta_cr_fig_table1_N"])
    fail_unless(sum(tt)==3912 and sum(tt)-g==t["meta_total"], "total Table 1")
    fail_unless(cr_total==2192 and cr_total-ext+g==t["meta_cr_published_N"], "CR selected total")
    supp=t["asia_supp_s2"]
    ext_increment=ext-g
    a0=supp["bicr_eot_cr"][0]-(supp["n"][0]-ext_increment)
    asia=t["asia"]
    check_part=sum(asia[k] for k in ("mainland","taiwan","japan","korea"))
    fail_unless(sum(asia["n"])==check_part==asia["global_overlap"]+asia["extension"]==281, "Asia ITT")
    fail_unless(sum(supp["n"])==asia["mainland"]+asia["taiwan"]==165 and asia["extension"]==121,"geographic S2 vs extension")
    fail_unless(sum(t["expanded"]["n"])==sum(t["global"]["n"])+asia["extension"],"expanded ITT")
    fail_unless(sum(z["n"] for z in t["risk_by_region_fda_v1"])==sum(t["global"]["n"]) and t["asian_race_in_global_n"]==169,
                "disjoint geographic strata vs separately recorded race")
    safety=t["early_safety"]
    def perc(ns, ks):
        return [round(100*k/n,1) for n,k in zip(ns,ks)]
    s=perc(safety["n"],safety["safety_ae_any_dose_discontinued"])
    fail_unless(s==safety["blood_any_dose_pct"]==safety["asco_any_dose_pct"]==list(reversed(safety["eha_any_dose_pct"])),"AE reversal and pre-final control")
    f=t["asia_five_year_icml"]
    fail_unless(perc(f["n"],f["poster_counts"])==f["deaths_percent"] and perc(f["n"],f["abstract_text_deaths"])==[9.9,15.0],
                "5-year reported deaths and percentages")
    for n,p,death_count in zip(f["n"],f["deaths_percent"],f["poster_counts"]):
        fail_unless([i for i in range(n+1) if round(100*i/n,1)==p]==[death_count],"unique counts at the published precision")
    fail_unless((k+a0,k+ext_increment)==(390,403),"conditional expanded CR bounds")
    return dict(
          meta=dict(actual_display_fingerprint=wrong, row_cross_denominator=a,
                    other_randomized_row=w, one_same_source_sensitivity=clean,
                    candidate_numerators_at_n500=match_counts, table_rows_total=sum(tt),
                    table_rows_without_overlap=sum(tt)-g,
                    CR_by_expanded_rows=cr_total, CR_by_global_old_rows=cr_total-ext+g,
                    same_EOT_classifier_bound_n=(k+a0,k+ext_increment),
                    same_EOT_classifier_bound_rate=((k+a0)/ext,(k+ext_increment)/ext),
                    approximate_gap_if_RWE_rate_held_fixed=t["meta_cr_rwe_rate"]-clean["point"]),
          subgroups=dict(asia_pfs24_rrr=rounded_p(*asia["pfs24"]),
                         global_pfs24_rrr=rounded_p(*t["global"]["pfs24"]),
                         asia_os24_rrr=rounded_p(*asia["os24"]),
                         asia_threshold_unrounded=1-(1-t["global"]["pfs_hr"][0])/2,
                         asia_share_from_global=asia["global_overlap"]/sum(asia["n"]),
                         exploratory_same_cutoff_region=geo_interaction(t["risk_by_region_fda_v1"])),
          meetings=dict(ICML_abstract_fraction_percent=perc(f["n"],f["abstract_text_deaths"]),
                        ICML_poster_fraction_percent=perc(f["n"],f["poster_counts"]),
                        EHA_end_drug_positive_control=s,
                        first_cutoff_AE_study_exit_percent=perc(safety["n"],safety["safety_ae_study_withdrawal"]),
                        first_cutoff_AE_peripheral_neuropathy_percent=perc(safety["n"],safety["blood_peripheral_neuropathy_n"])))

def fetch(item):
    req=urllib.request.Request(item["url"],headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=40) as r:
        b=r.read()
    h=hashlib.sha256(b).hexdigest()
    if "sha256" in item:
        fail_unless(h==item["sha256"],"SHA256: "+item["url"])
    return b

def line(x):
    return re.sub(r"\s+"," "," ".join(x.itertext())).strip()

def pdf(b,p,stop=None):
    return subprocess.check_output(["pdftotext","-layout","-f",str(p),"-l",str(stop or p),"-","-"],
                                   input=b,timeout=30).decode()

def clean_html(b):
    x=b.decode()
    x=re.sub(r"\\u([0-9a-fA-F]{4})",lambda m:chr(int(m[1],16)),x)
    return re.sub(r"\s+","",html.unescape(re.sub(r"<[^>]+>","",x)))

def verify_sources(data):
    sources=data["sources"]
    destinations=["meta_xml","meta_fig1","ema","fda","westin","asia_xml","asia_supp","jco",
                  "cn2023","cn2025_text","registry","eha","icml","bmj","bmj_peer"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as pool:
        b=dict(zip(destinations,pool.map(fetch,[sources[k] for k in destinations])))
    for k in ("westin","asia_xml","jco","meta_xml","eha","bmj"):
        fail_unless(ET.fromstring(b[k]).tag=="article","raw JATS source: "+k)
    root=ET.fromstring(b["meta_xml"])
    table=root.find('.//table-wrap[@id="Tab1"]')
    tr=table.findall(".//tr")
    nn=[int(line(z[3])) for z in tr[1:]]
    fail_unless(nn==data["displayed"]["meta_table1_N"] and line(tr[2][13])=="", "review's Table1 N and expanded CR blank")
    fail_unless("2132 patients" in line(root) and "3472 total patients" in line(root),"review aggregate Ns")
    fail_unless(any("CR rate" in line(z) and "17 (77.3)" in line(z)
                    for z in ET.fromstring(b["westin"]).findall(".//tr")), "Westin CR row")
    p2=line(ET.fromstring(b["asia_xml"]).find('.//table-wrap[@id="tbl2"]'))
    fail_unless(all(tok in p2 for tok in ("74.2 (65.7-82.7)","66.5 (57.3-75.6)","91.1 (85.7-96.5)","88.7 (82.6-94.8)")),
                "Asia Table 2 KM")
    rt=line(ET.fromstring(b["asia_xml"]))
    fail_unless("0.87" in rt and "160 were from Asia" in rt and "121 patients" in rt
                and "no formal hypothesis testing" in rt,"Asia statistical method and overlap")
    asu=pdf(b["asia_supp"],8,9)
    fail_unless(re.search(r"n=79.{0,35}n=86",asu) and "66 (83.5)" in asu and asu.count("58.3 (")==2
                and "Included 150 patients from mainland China and 15 patients from Taiwan" in asu, "Supplement S2")
    jco=line(ET.fromstring(b["jco"]))
    fail_unless("n = 121" in jco and "N = 1,000" in jco and "n = 500" in jco, "JCO expanded total")
    regulatory=pdf(b["ema"],93,95)
    regulatory_s=re.sub(r"\s+"," ",regulatory)
    fail_unless("92.2%" in regulatory_s and "88.7%" in regulatory_s
                and b["ema"].startswith(b"%PDF"), "EMA archived PDF and milestone OS")
    # Table 20's exact CR cells and FDA Figure 3 geographic rows were checked on publisher PDF renders;
    # on some pdftotext builds they are embedded as graphical tables. File SHA pins both originals.
    fail_unless("Protocol v5 (3 December 2019)" in pdf(b["fda"],48), "FDA chronology")
    for k in ("cn2023","cn2025_text"):
        st=clean_html(b[k])
        fail_unless("患者2年疾病进展风险下降36%" in st and "更佳的PFS终点改善" in st, "Chinese original or conference-site full-text mirror: "+k)
    j=json.loads(b["registry"])
    m=j["protocolSection"]["statusModule"]
    p=j["protocolSection"]["outcomesModule"]
    fail_unless(m["studyFirstPostDateStruct"]["date"]=="2017-09-07" and m["startDateStruct"]["date"]=="2017-11-16"
                and "Progression-Free Survival" in p["primaryOutcomes"][0]["measure"],"live Trial registry")
    eha=line(ET.fromstring(b["eha"]))
    fail_unless("7.2% vs 5.0%" in eha and "June 28, 2021" in eha, "EHA printed text")
    conf=pdf(b["icml"],185)
    fail_unless("14 deaths, 14.9%" in conf and "21 deaths, 21.4%" in conf, "ICML printed abstract")
    reply=pdf(b["bmj_peer"],5,6)
    fail_unless("160 were Asian in the global study" in reply, "known overlap author response")
    fail_unless("independent of the global cohort" in line(ET.fromstring(b["bmj"])), "BMJ published wording")
    return {"sources_checked":destinations,"visual_reference_links":["meta_fig1","ema","fda","icml_poster","asco"]}

def verify_catalogs(n):
    found={}
    matches={}
    for name,item in n["catalogs"].items():
        b=fetch(item)
        rd=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        fail_unless(len(rd)==item["n"],f"catalog row count: {name}")
        matches[name]=[x[item["field"]] for x in rd
                       if any(t.lower() in x[item["field"]].lower() for t in n["terms"])]
        found[name]=len(rd)
    fail_unless(not any(matches.values()),"unexpected overlap with fetched catalog snapshot")
    return {"rows":found,"matching_entries":matches}

def run():
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources",action="store_true")
    ap.add_argument("--catalogs",action="store_true")
    a=ap.parse_args()
    d=json.loads(globals()["EVIDENCE_REPLAY"]) if "EVIDENCE_REPLAY" in globals() else json.loads(
        pathlib.Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    r=calculation(d)
    if a.sources:
        r["public_source_checks"]=verify_sources(d)
    if a.catalogs:
        r["catalog_checks"]=verify_catalogs(d["novelty"])
    print(json.dumps(r,ensure_ascii=False,indent=2))
if __name__=="__main__":
    run()
