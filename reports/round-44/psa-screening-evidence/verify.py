#!/usr/bin/env python3
"""Reproduce public clinical evidence checks. Python 3; pdftotext needed for --raw-dir."""
import argparse
from itertools import permutations
from pathlib import Path
from fractions import Fraction
import hashlib, json, math, re, subprocess
import xml.etree.ElementTree as ET

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--raw-dir", type=Path, help="download sources.json frozen members here before validation")
a=p.parse_args()
here=Path(__file__).resolve().parent
x=json.loads((here/"source-values.json").read_text())
raw=a.raw_dir
def must(c,msg):
    if not c: raise ValueError(msg)
def qty(s): return int(s.replace(",",""))
def num(n):
    if isinstance(n,Fraction): return round(float(n),9)
    return round(n,9)
def ws(s): return re.sub(r"\s+"," ",s).strip()
def line_text(t): return ws("".join(t.itertext()))
def check(haystack, utterances, source):
    for u in utterances:
        must(u in haystack, f"{source}: missing {u!r}")
def readpdf(f):
    return subprocess.check_output(["pdftotext","-layout",str(raw/f),"-"]).decode()
def getpub(f):
    p=ET.parse(raw/f)
    return {i.findtext(".//PMID"): ws(" ".join(line_text(e) for e in i.findall(".//AbstractText")))
            for i in p.findall(".//PubmedArticle")}
def rawcheck():
    sources=json.loads((here/"sources.json").read_text())
    for src in sources["frozen"]:
        b=(raw/src["file"]).read_bytes()
        must(b and len(b)==src["bytes"] and hashlib.sha256(b).hexdigest()==src["sha256"],
             "Unexpected source bytes: "+src["file"])
    # China Oncology mapped with the two-column printed page. Cross-check tokens after visual review.
    s=readpdf("chin-2021.pdf").split("\f")[1]
    left=ws(" ".join(row[:51] for row in s.splitlines()))
    right=ws(" ".join(row[48:] for row in s.splitlines()))
    check(left, ["0.34/1 000人年","0.54/1 000人年","下降了21%","无统计学意义","11、13和16年"],"China Oncology 2021 p436")
    check(right,["271人（12.7%）","57名（2.64%）","2 159名","34例"],"China Oncology 2021 p436")
    n=readpdf("chin-2022.pdf")
    check(ws(n),["前列腺癌筛查频率","4 202 人","301 人","0.74% 和 0.43%","且有前列腺癌家族史","10.1093/jnci/djm101","10.1016/j.eururo.2011.08.002"],"China Cancer questions 5, 7, refs")
    w=ws(readpdf("chin-caca.pdf"))
    check(w,["0.43/1 000","0.54/1 000","0.69~0.91","P=0.001","CHERRY","早期诊断率","纳入中国男性"],"CACA 2026")
    u=ws(readpdf("uro-2024.pdf"))
    check(u,["of the Rotterdam cohort (n = 1134)","54% and the incidence of metastatic disease progression","by 52%","1.64, p < 0.0001","123(5):854–60"],"UroPrecision p165, 176")
    e16=ws(readpdf("erspc-16.pdf"))
    check(e16,["p < 0.001) at 16 yr","570 at 16 yr compared with 742","0.053","1947 (963–inf)","NND was 18"],"ERSPC 2019")
    e23=ws(readpdf("erspc-23.pdf"))
    check(e23,["27 vs. 31 extra cases per 1000 men","628 (419–1481)","456 (306–943)"],"ERSPC 23-year Table 2")
    n13=ET.parse(raw/"erspc13.xml")
    wrap=next(z for z in n13.findall(".//table-wrap") if z.findtext("label")=="Tables 2a and 2b")
    rows=[[line_text(c) for c in row.findall("td")] for row in wrap.findall(".//tr")]
    k=next(row for row in rows if "825018" in "".join(row).replace(",","").replace(" ","") and "p =" in "".join(row))
    must([qty(k[i]) for i in (1,2,4,5)]==[355,825018,545,1011192],"ERSPC Table 2b 13y raw counts")
    must([k[3],k[6]]==["0.43","0.54"],"ERSPC Table 2b printed rates")
    ef=getpub("pub-verify.xml")
    phrases={
         "19297566":["162,243","1410","48 additional", "adjusted P=0.04","0.65 to 0.98"],
         "22417251":["rate ratio, 0.79","P=0.001"],
         "25108889":["781","one per 27", "0·79 (0·69-0·91)"],
         "30824296":["p<0.001) at 16yr","570 at 16yr","reduced to 18"],
         "41160819":["456 men","628 men"],
         "17728218":["men in the screening arm","n = 4202","n = 13301","552 (13.14%)","31 (0.74%)","5 (0.12%)","15 (0.11%)"],
         "21840117":["n=4202","n=13 301","0.57","1.46"],
         "19297565":["76,693","After 7 years","67% complete"],
         "22228146":["76 685","1.09, 95% CI = 0.87 to 1.36","57% to 13 years"],
         "31715663":["2 159","271 cases (12.6%)","57 subjects (21.0%)","271 PSA-suspicious"],
    }
    for pmid,terms in phrases.items(): check(ef[pmid],terms,pmid)
    ep=getpub("pub-rotterdam.xml")
    check(ep["30420254"],["A total of 1134 men","0.46 (95% confidence interval [CI]: 0.19-1.11)","0.48 (95% CI: 0.17-1.36)"],"Osses 2019")
    check(ep["20598634"],["12.7%","8.2%","0.17-0.64"],"Göteborg 2010")
    cj=ET.parse(raw/"cherry.xml")
    txt=[line_text(v) for v in cj.findall(".//p")]
    s=" ".join(txt)
    check(s,["3,177,289 person-years","20,781 men died","6.78 per 1000 PYs","All statistics on screening strategy were restricted","n=75,362","HR 11.94; 95% CI 7.69-18.54","HR 0.30; 95% CI 0.16-0.57"],"CHERRY JATS")
    guide=next(z for z in cj.findall(".//ref") if z.findtext("label")=="18")
    check(" ".join(guide.itertext()),["10.3760/cma.j.cn112152-20211226-00975"],"CHERRY, ref18")
    tab=next(t for t in cj.findall(".//table-wrap") if t.findtext("label")=="Table 2")
    rowmap={}
    for row in tab.findall(".//tr"):
        cells=[line_text(t) for t in row.findall("td")]
        if len(cells)==10: rowmap.setdefault(cells[1],set()).add(cells[2])
    for k,v in {"Never":"345,579 (82.1)","Ever":"75,362 (17.9)","≥3":"20,149 (26.7)","Quadrennial":"3650 (4.8)","Annual":"4682 (6.2)"}.items():
        must(v in rowmap.get(k,set()), "CHERRY Table 2 "+k)
    app=readpdf("cherry-app.pdf")
    row=re.compile(r"^\s*(\d)-yr\s+([\d,]+)\s+([\d,]+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*\((\d+\.\d+)[–-](\d+\.\d+)\)\s*$",re.M)
    active_re=re.compile(r"^\s*(Ever|2|≥3|Yes|[1-4]-yr|≥3|≥75)\s+([\d,]+)\s+([\d,]+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*\((\d+\.\d+)[–-](\d+\.\d+)\)\s*$",re.M)
    funrow=re.compile(r"At least (annual|biennial|triennial|quadrennial) screening\*[\s\n]+No[ \t]+([\d,]+)[ \t]+([\d,]+)[ \t]+([\d.]+)[ \t]+1.00\s*\n\s*Yes[ \t]+([\d,]+)[ \t]+([\d,]+)[ \t]+([\d.]+)")
    denom_re=re.compile(r"^\s*(Never|Ever)\s+([\d,]+)\s+([\d,]+)\s+(\d+\.\d+)",re.M)
    scans={}
    for i in (2,3,4):
        k=f"S{i}"
        sec=app.split(f"Table {k}. Crude",2)[-1].split("\f",1)[0]
        mm=row.findall(sec)
        ms=funrow.findall(sec)
        dn=denom_re.findall(sec)
        must([[qty(m[1]),qty(m[2])] for m in mm]==x["cherry"]["interval_rows"][k],"interval "+k)
        must([[float(z) for z in m[4:]] for m in mm]==x["cherry"]["interval_estimates"][k],"interval HR "+k)
        must([[qty(m[4]),qty(m[5])] for m in ms]==x["cherry"]["frequency_positive_rows"][k],"frequencies "+k)
        must([[qty(m[1]),qty(m[2])] for m in dn]==x["cherry"]["groups"][k],"ever/never "+k)
        scans[k]=[(m[0],tuple(float(z) for z in m[4:])) for m in active_re.findall(sec)]
        if i==2: must([qty(ms[2][4]),qty(ms[2][5]),float(ms[2][6])]==x["cherry"]["selected_rate_checks"]["S2_triennial_yes"],"S2 triennial")
        if i==4:
            must([qty(ms[0][1]),qty(ms[0][2]),float(ms[0][3])]==x["cherry"]["selected_rate_checks"]["S4_annual_no"],"S4 annual No")
            must([qty(ms[0][4]),qty(ms[0][5]),float(ms[0][6])]==x["cherry"]["selected_rate_checks"]["S4_annual_yes"],"S4 annual Yes")
    must([v[0] for v in scans["S2"]]==[v[0] for v in scans["S3"]],"active rows aligned")
    same=[p[0] for p,q in zip(scans["S2"],scans["S3"]) if p==q]
    must(same==["1-yr","2-yr","3-yr","4-yr"],"cross-endpoint original HR scan")
    check(ws(app),["0.76 (0.42-1.40) .04","0.54 (0.13-2.32) .41","4-yr N/A N/A N/A N/A N/A N/A",
                   "11.94 (7.69-18.54)","0.30 (0.16-0.57)","35.87 (31.82-40.85)"],"CHERRY adjusted supplement")
    must(len(scans["S2"])==len(scans["S4"]), "parallel S2–S4 candidate row counts")
    return len(scans["S2"])

# Uniform calculations on the registered printed tables.
c=x["cherry"]; e=x["erspc"]; b=x["china_biopsy"]; iv=x["interval"]; rt=x["rotterdam_pilot"]
o={}
candidates=[]
for pmt in permutations(range(4)):
    per={}
    for k,v in c["interval_rows"].items():
        calc=[[sum(v[j][i] for j in pmt[:n]) for i in range(2)] for n in range(1,5)]
        obs=c["frequency_positive_rows"][k]
        per[k]={"calc_event_PY":calc,"obs_event_PY":obs, "matches":sum(v==w for a,b in zip(calc,obs) for v,w in zip(a,b))}
    candidates.append((sum(v["matches"] for v in per.values()), [j+1 for j in pmt],per))
candidates.sort(reverse=True,key=lambda p:p[0])
first=candidates[0]
must(first[0]==23 and first[1]==[4,3,2,1] and len([a for a in candidates if a[0]==23])==1,"permutation invariant")
o["cherry_nested_frequency_fingerprint"]={"permutations":len(candidates),"best":first[1],"best_count":first[0],"next_best":candidates[1][0],"cells_per_permutation":24,"endpoints":first[2]}
o["cherry_corresponding_HR_component_matches_S2_S3"]=sum(p==q for a,b in zip(c["interval_estimates"]["S2"],c["interval_estimates"]["S3"]) for p,q in zip(a,b))
o["cherry_corresponding_HR_component_matches_S2_S4"]=sum(p==q for a,b in zip(c["interval_estimates"]["S2"],c["interval_estimates"]["S4"]) for p,q in zip(a,b))
o["cherry_endpoint_denominators"]={}
for k,pairs in c["groups"].items():
    n,py=map(sum,zip(*pairs))
    o["cherry_endpoint_denominators"][c["event_types"][k]]={"n":n,"py":py,"rate_per_1000":num(Fraction(n*1000,py))}
must(c["ever"]+c["never"]==c["reported_created_total"] and sum(c["number_of_tests"])==c["ever"],"CHERRY strata closures")
o["cherry_all_cause_rate_if_incidence_denominator_used"]=num(Fraction(20781000,3177289))
o["cherry_local_rate_checks"]={k:{"count":v[0],"py":v[1],"printed":v[2],"recalculated":num(Fraction(v[0]*1000,v[1])),
      "range_if_PY_rounded_to_nearest_int":[num(v[0]*1000/(v[1]+.5)),num(v[0]*1000/(v[1]-.5))]}
     for k,v in c["selected_rate_checks"].items()}
cc=c["print_S6_two_versus_one"]
p_wald=lambda h,l,u: math.erfc(abs(math.log(h))*3.919927969080108/(math.sqrt(2)*math.log(u/l)))
# Independent half-cent display rectangles (not fitted weights).
o["cherry_S6_two_vs_one_log_Wald"]={"printed_p":cc[3],"reconstructed_p":num(p_wald(*cc[:3])),"p_range_at_display_rounding":[num(p_wald(cc[0]-.005,cc[1]+.005,cc[2]-.005)),num(p_wald(cc[0]+.005,cc[1]-.005,cc[2]+.005))]}
o["cherry_S3_zero_event_1_yr"]=c["interval_rows"]["S3"][0]
o["cherry_table2_ever_fraction_pct"]=num(100*c["ever"]/c["reported_created_total"])
o["erspc_13_rate_per_1000"]= [num(Fraction(1000*d,py)) for d,py in e["13_year_death_and_person_time"]]
o["erspc_2021_rate_ratio"]=num(Fraction(34,54))
o["erspc_2021_implied_reduction_pct"]=num(100*(1-Fraction(34,54)))
o["erspc_2021_implied_reduction_rounding_pct"]=[num(100*(1-.345/.535)),num(100*(1-.335/.545))]
o["erspc_2026_implied_reduction_rounding_pct"]=[num(100*(1-.435/.535)),num(100*(1-.425/.545))]
o["erspc_2021_estimate_compatibility"]={"point_from_printed_rate_ratio":o["erspc_2021_rate_ratio"],"CI_in_original_13_year":e["first_reports"][2]["ci"]}
o["china_biopsy_pct"]={"among_PSA_positive":num(100*b["biopsy"]/b["psa_positive"]),"among_all_screened":num(100*b["biopsy"]/b["n"]),
   "PSA_positive_among_all":num(100*b["psa_positive"]/b["n"]),"diagnosed_among_biopsied":num(100*b["diagnosed"]/b["biopsy"]),
   "diagnosed_among_all":num(100*b["diagnosed"]/b["n"])}
o["national_2y_vs_4y_intervals_cumulative_pct"]={k:[num(100*z/n) for z,n in zip(iv[k],iv["n"])] for k in ["all_cancers","interval_cancers","aggressive_interval_cancers"]}
o["rotterdam_pilot_endpoint_reduction_pct"]={
  "orig_death":round(100*(1-rt["original_death_rr"][0])),
  "orig_metastasis":round(100*(1-rt["original_metastasis_rr"][0])),
  "china_print_death_metastasis":rt["consensus_death_metastasis_reduction"]
}
if raw is not None: rawcheck()
print(json.dumps(o,ensure_ascii=False,indent=2,sort_keys=True))

