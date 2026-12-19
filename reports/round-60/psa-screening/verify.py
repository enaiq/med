#!/usr/bin/env python3
"""Publication audit; reads public aggregates and checks original anchors."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from html.parser import HTMLParser
from math import comb, sqrt, log, ceil
from pathlib import Path
import json,re,subprocess,unicodedata
from urllib.request import Request,urlopen
import xml.etree.ElementTree as ET
p=ArgumentParser();p.add_argument("--raw-dir",type=Path);p.add_argument("--fetch",type=Path);a=p.parse_args()
here=Path(__file__).resolve().parent
src=json.loads((here/"sources.json").read_text())
S=json.loads((here/"source-values.json").read_text())
E=S["erspc"];G=S["gulati"];I=S["ilic"];H=S["shanghai"];P=S["impact"];C=S["cap"];B=S["beijing"];Z=S["taizhou"]
def pct(n,d):return n/d*100
def fisher_two(a,b,c,d):
    n=a+b+c+d; column=a+c; row=a+b
    observed=comb(column,a)*comb(n-column,row-a)
    weights=[]
    for k in range(max(0,row-(n-column)),min(row,column)+1):
        w=comb(column,k)*comb(n-column,row-k)
        if w<=observed:weights.append(w)
    return sum(weights)/comb(n,row)
rates=[1000*d/y for d,y in zip(E["year13_deaths"],E["year13_person_years"])]
assert [round(x,2) for x in rates]==E["year13_results_rates"]
assert E["year13_n_before_early_deaths"]-E["before_screening_deaths"]==E["year13_n_no_france"]
assert all(k["ci"][1]<1 for k in E["core_facts"])
assert round(1000/E["year13_cases_reduction_per1000_randomized"])==E["year13_NNI"]
comp={}
for n in ("fixed18","adaptive22"):
    old,new=G["annual8"],G[n]
    comp[n]={
        "tests_percent_reduction":100*(1-new["tests"]/old["tests"]),
        "num_false_positive_tests_percent_reduction":100*(1-new["false_tests"]/old["false_tests"]),
        "delta_any_false_positive_percentage_points":new["false_any_pct"]-old["false_any_pct"],
        "delta_overdiagnosis_percentage_points":new["overdiag_pct"]-old["overdiag_pct"],
        "delta_prostate_cancer_mortality_percentage_points":new["pcmort_pct"]-old["pcmort_pct"]
    }
assert round(comp["adaptive22"]["tests_percent_reduction"])==59
assert round(comp["fixed18"]["tests_percent_reduction"])==48
assert sum(P["groups"])-P["shared_controls"]==P["unique"]
f=fisher_two(37,11,6,9)
assert round(f,3)==0.011
assert sum(C["arm_randomized"])==C["randomized"]
assert sum(C["analyzed_10"])==408825 and sum(C["followup_data_15"])==408721
def widest_ci(tr):
    lo,hi=tr["ci"]
    se=log((hi+0.005)/(lo-0.005))/(2*1.959963984540054)
    return {"max_log_SE_allowing_rounding":se,"at_least_n_for_binary_wald":ceil((4/se)**2),
       "n_upper_full_study":B["screened"],"n_min_SE_full_study":4/sqrt(B["screened"]),
       "n_min_SE_at_funnel_candidate":4/sqrt(tr["funnel_possible_n"])}
est={r["name"]:widest_ci(r) for r in B["compliance_or"]}
assert all(r["at_least_n_for_binary_wald"]>B["screened"] for r in est.values())
bins=Z["ages_histogram_image_50to83"]
groups=[sum(bins[:10]),sum(bins[10:20]),sum(bins[20:30]),sum(bins[30:])]
assert groups==Z["ages_table_pie"] and sum(groups)==Z["screened"]
assert Z["eligible"]-Z["excluded"]-Z["declined"]==Z["screened"]
assert sum(Z["tpsa_groups"])==Z["screened"]
assert Z["grey_before_retest"]-Z["grey_retest_below4"]-Z["grey_retest_fpsa_ratio_exclusion"]+Z["tpsa_groups"][2]==Z["noninvasive"]
assert Z["noninvasive"]-Z["followup_only"]-Z["declined_biopsy"]==Z["biopsy"]
watch={
 "erspc13":{"cohort_before_and_after_early_deaths":[E["year13_n_before_early_deaths"],E["year13_n_no_france"]],
    "observed_pca_death_per_1000py":rates,"direct_ratio_of_observed_rates":rates[0]/rates[1],
    "published_relative_reduction":E["cn2021_reduction"],"cn2021_printed_rates_relative_reduction_if_direct_ratio":1-E["cn2021_screen_and_control_rates"][0]/E["cn2021_screen_and_control_rates"][1],
    "rounded_rate_difference_from_original_aggregates":round(rates[0]-rates[1],2),
    "core_publication_RRs":E["core_facts"],"later_locked_nine_year_not_same_comparator":E["truncated_2014_at_9"],"reciprocal_nni_from_arr":1000/E["year13_cases_reduction_per1000_randomized"],
    "gote_share_of_standalone_report_by_erspc_sweden_count":pct(E["sweden_core"],E["gote_total_after_exclusions"])},
 "gulati_changes_vs_row8":comp,
 "ilic_five_trial_vs_erspc_only":I,
 "shanghai_pct":{k:pct(n,d) for k,n,d in [
    ("PSA_positive_among_screened",H["positive"],H["screened"]),("biopsied_among_screened",H["biopsied"],H["screened"]),
    ("biopsied_among_PSA_positive",H["biopsied"],H["positive"]),("biopsy_cancer_PP",H["cancer"],H["biopsied"]),
    ("all_cancer_detected",H["cancer"],H["screened"])]},
 "ottawa_normal_pct":pct(S["ottawa"]["normalized"],S["ottawa"]["referred"]),
 "impact":{"n_slots":sum(P["groups"]),"n_unique":P["unique"],"shared":P["shared_controls"],"cancer_per1000_patient_years":[1000*P["carrier_biopsy_cases"]/sum(P["carrier_personyears"]),1000*P["control_biopsy_cases"]/sum(P["control_personyears"])],
    "conditional_risk_group_pct":[pct(n,d) for n,d in zip(P["clinically_significant"],P["classified_cancers"])],
    "fisher_of_conditional_classification":f,
    "all_group_primary_detection_pct":[pct(n,d) for n,d in zip([P["carrier_biopsy_cases"],P["control_biopsy_cases"]],P["eligible_carrier_and_control"]) ]},
 "cap":{"identified":C["identified"],"randomized":C["randomized"],"ten_yr_analysed":sum(C["analyzed_10"]),"fifteen_yr_available":sum(C["followup_data_15"]),"rates_per_publication":[C["disease_rr_10"],C["disease_rr_15"]]},
 "beijing":{"wald_binary_bounds":est,"quartiles_ZH_EN":[B["age_chinese_q"],B["age_english_q"]],"biopsy_cancer_pct":pct(B["biopsy_cancer"],B["biopsied"]),
   "overall_observed_detection_pct":pct(B["biopsy_cancer"]+B["external_cancer"],B["screened"]),
   "mri_uptake_psa_positive_pct":pct(B["mri"],B["psa_positive"]),"psa_positive_pct":pct(B["psa_positive"],B["screened"])},
 "taizhou":{"figure_and_table_age_totals":groups,"text_age_sum":sum(Z["ages_results_text"]),
  "text_vs_fig_count_age50to59":[Z["ages_results_text"][0],groups[0]],"histogram_age50to59_pct":pct(groups[0],Z["screened"]),
  "age60to69_psa_max_dif":Z["maxpsa_60to69_results"]-Z["maxpsa_60to69_table"],
  "age60to69_N1_pct":pct(Z["table3_age60to69_n1"],Z["table3_age60to69_n"]),
  "refusal_per_eligible_vs_per_screened_pct":[pct(Z["fear_count"],Z["eligible"]),pct(Z["fear_count"],Z["screened"])],
  "overall_detected_pct":pct(Z["biopsy_positive"],Z["screened"]),
  "grey_zone_retest_below4_pct":pct(Z["grey_retest_below4"],Z["grey_before_retest"])}
}

def simple(s):
    s=unicodedata.normalize('NFKC',s).replace('&gt;','>').replace('&lt;','<')
    for ch in '–−—‐‑':s=s.replace(ch,'-')
    s=re.sub(r"(?<=\d),(?=\d{3}(?!\d))","",s)
    return ''.join(s.split()).casefold()
def tt(el): return ' '.join(el.itertext())
def ensure(s, terms):
    t=simple(s)
    for term in terms:assert simple(term) in t,term
    return len(terms)
def depdf(p,i,j=None):
    return subprocess.check_output(["pdftotext","-f",str(i),"-l",str(j or i),"-raw",str(p),"-"],text=True)
class Visible(HTMLParser):
    def __init__(self):super().__init__();self.text=[]
    def handle_data(self,d):self.text.append(d)
    def handle_starttag(self,t,aa):
        at=dict(aa)
        if t=="meta" and at.get("name","").startswith("citation_"):self.text.append(at.get("content",""))
def dehtml(p):
    h=p.read_text(encoding="utf-8")
    h=re.sub(r'\\u([a-fA-F0-9]{4})',lambda m:chr(int(m.group(1),16)),h).replace("\\n"," ").replace('\\"','"')
    x=Visible();x.feed(h)
    return ' '.join(x.text)+' '+re.sub(r'<[^>]{1,250}>',' ',h)
def table_rows(x,id):
    return [[' '.join(tt(c).split()) for c in tr] for tr in x.find(".//table-wrap[@id='%s']"%id).findall('.//tr')]
def validation(raw):
    x={}
    def ck(name,anchors,string=None):
        f=raw/name
        if string is None:
            string=tt(ET.parse(f).getroot()) if name.endswith('.xml') else dehtml(f)
        x[name]=x.get(name,0)+ensure(string,anchors)
    ck("cn2021.pdf",["前列腺癌特异性死亡率下降了20%","两组死亡率差异无统计学意义","11、13和16年后","结果差异亦无统计学意义","0.34/1000人年","0.54/1000人年","781","2.64%","34例","12.7%"],depdf(raw/"cn2021.pdf",2))
    ck("cn2021.pdf",["[12]","[13]","[14]","[15]","11 years","13 years","16-year","3292-3297"],depdf(raw/"cn2021.pdf",5,6))
    ck("cn2022.pdf",["419582","2.4%和3.3%","总检测数量降低59%","假阳性结果减少50%","408825","每完成1000例","1.3例前列腺癌死亡","美国一项队列研究","1268","PSA筛查可小幅降低前列腺癌死亡率"],depdf(raw/"cn2022.pdf",10,12))
    ck("cn2022u.pdf",["每完成1000例","1.3例前列腺癌死亡","美国一项队列","1268","PSA筛查可小幅降低前列腺癌死亡率"],depdf(raw/"cn2022u.pdf",13,14))
    ck("cn2022.pdf",["Gulati","Comparative effectiveness of alternative","Lavallée","Mayo Clin Proc"],depdf(raw/"cn2022.pdf",19,23))
    ck("cn2026.html",["10.3760/cma.j.cn112330-20260910-00358","Gulati","10.3760/cma.j.cn112330-20250610-00244","10.11735/j.issn.1004-0242.2022.01.A001"])
    ck("beijing.html",["70(64,74)","70(67,74)","10256","1.17%","58.50%","0.94~0.96","1.02~1.07","0.95","1.04","多因素logistic回归"])
    for f,terms in [
        ("erspc09.xml",["162,243","0.80","0.65 to 0.98","P=0.04"]),
        ("erspc11.xml",["0.79","0.68","0.91","p=0.001"]),
        ("erspc16.xml",["0.80","0.72","0.89","p < 0.001"]),
        ("gu.xml",["2159","271","12.6%","21.0%","1.57%"]),
        ("cap10.xml",["419582","415357","408825","0.96"]),
        ("cap15.xml",["415357","0.69%","0.78%","0.92"]),
        ("lavallee.xml",["Ottawa Regional Prostate Cancer Assessment Clinic","1268","315 patients (24.8%)"]),
        ("impact.xml",["3027","2932 unique","95 individuals contribute","37/48","six/15","19.4 vs 12.0","per 1000 person years"]),
        ("taizhou-s3.xml",["3,524","759","2,029","795","121.3","86.3","five (0.01%)","(15)"]),
        ("ilic.xml",["721718","0.96 (0.85 to 1.08)","0.79 (0.69 to 0.91)","162243"]),
        ("erspc.xml",["355","825018","545","1011192","1.28 per 1,000 men randomized","11,852","27%"]),
        ("gulati.xml",["20.3","10.6","8.3","quinquennial","2.27%","2.23%","2.4%"])]:
        ck(f,terms)
    mats=table_rows(ET.parse(raw/"gulati.xml"),"T1")
    for tag,name in [("8","annual8"),("18","fixed18"),("22(V&L)","adaptive22")]:
        [v]=[row for row in mats if row and simple(row[0])==simple(tag)]
        u=G[name]
        assert [float(v[i].removesuffix('%')) for i in (4,5,6,8,9)]==[u[k] for k in ("tests","false_tests","false_any_pct","overdiag_pct","pcmort_pct")]
    rows=table_rows(ET.parse(raw/"taizhou-s3.xml"),"table1-15579883231161292")
    assert [int(r[1]) for r in rows[1:]]==Z["ages_table_pie"]
    for fn in ("tz-fig1.jpg","tz-fig3.jpg"):
        b=(raw/fn).read_bytes()
        h=sha256(b).hexdigest()
        assert src["frozen_sha256"][fn]==h
        x[fn]=h
    return x
if a.fetch:
    a.fetch.mkdir(parents=True,exist_ok=True)
    def get(it):
        with urlopen(Request(it["raw_url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=24) as f:b=f.read()
        (a.fetch/it["file"]).write_bytes(b)
    with ThreadPoolExecutor(max_workers=4) as t:list(t.map(get,[z for z in src["sources"] if z.get("auto")]))
    a.raw_dir=a.fetch
if a.raw_dir: watch["raw_checks"]=validation(a.raw_dir)
print(json.dumps(watch,indent=2,ensure_ascii=False,sort_keys=True))
