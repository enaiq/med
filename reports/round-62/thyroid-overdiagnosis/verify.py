#!/usr/bin/env python3
"""Thyroid projections: published inputs, transformations and historical subgroup sensitivity."""
import argparse
import hashlib
import html
import json
import re
import subprocess
from decimal import Decimal as D
from pathlib import Path
from xml.etree import ElementTree as ET
HERE=Path(__file__).resolve().parent
V=json.loads((HERE/"source-values.json").read_text(),parse_float=D)
L,S,G,N,I=(V[k] for k in ("li_2021","sun_2026","globocan","nbs_2024","independent_models"))
C=D(10)**8
def r(x,k=9):
    return float(round(x,k))
def pct(x,y):
    return D(100)*D(x)/D(y)
def close(x,y,k):
    return abs(D(x)-D(y))<=D("0.5")/(D(10)**k)
def coincide(x,y):
    return max(x[0],y[0])<=min(x[1],y[1])
def window(x,d):
    e=D("0.5")/(D(10)**d)
    return (x-e,x+e)
U,R = L["estimated_overdiagnosed"][:2], L["estimated_overdiagnosed"][2:]
UN,RN = L["observed_thyroid_cases"][:2], L["observed_thyroid_cases"][2:]
rates=[D(u)/n for u,n in zip(L["estimated_overdiagnosed"],L["observed_thyroid_cases"])]
assert all(close(100*rr,p,1) for rr,p in zip(rates,L["printed_percent"]))
mixed=[D(U[j]+R[j])/(UN[j]+RN[j]) for j in range(2)]
reported_m,reported_f=S["fixed_male_female_overdiagnosis_inputs"]
result=[]
implied_unit_windows=[]
total_over=t3total=t2total=alt_published_ratio_sum=alt_proportional_sum=D(0)
short_compat=[]
for i,y in enumerate(S["Years"]):
    keys={k:v[i] for k,v in S.items() if k.startswith(("table1_","table2_","table3_")) and len(v)==len(S["Years"])}
    m,f,n=(D(keys[k]) for k in ("table1_male_cases","table1_female_cases","table1_total_cases"))
    assert m+f==n
    assert keys["table1_male_deaths"]+keys["table1_female_deaths"]==keys["table1_total_deaths"]
    assert close(pct(f,n),keys["table1_female_pct"],2)
    k=D(keys["table2_cases"])
    q=m*reported_m+f*reported_f
    model_display_diff=k-q
    assert abs(model_display_diff)<1
    nominal_direct=keys["table3_direct_100m"]
    nominal_overdirect=keys["table2_direct_100m"]
    absall=keys["table3_absence_100m"]
    absover=keys["table2_absence_100m"]
    overt=keys["table2_total_100m"]
    allt=keys["table3_total_100m"]
    ub1=tuple(C*x/n for x in window(nominal_direct,2))
    ub2=tuple(C*x/k for x in window(nominal_overdirect,2))
    implied_unit_windows.extend((ub1,ub2))
    assert close(n*15179/C,nominal_direct,2) and close(k*15179/C,nominal_overdirect,2)
    assert nominal_overdirect+absover==overt
    assert nominal_direct+keys["table3_mortality_100m"]+absall==allt
    burden_interval=tuple(100*x/y for x,y in zip(window(overt,2),reversed(window(allt,2))))
    assert coincide(burden_interval,window(keys["table2_pct_of_all"],2))
    short_interval=tuple(x*k/n for x in window(absall,2))
    ok=coincide(short_interval,window(absover,2))
    short_compat.append(ok)
    a=m*mixed[0]+f*mixed[1]
    alt_ratio=overt*a/k # Freeze original cost per overdiagnosed case within year
    alt_prop = a*15179/C + absall*a/n # Independently rebuild direct + proportional absence
    burden_pp=pct(overt,allt)
    alt_pp=pct(alt_ratio,allt)
    alt_prop_pp=pct(alt_prop,allt)
    # Illustrative common rural case fraction sufficient for 80%, under same yearly costs.
    # Uses the printed 77.3/83.1 and 59.2/60.4 values, not population weights.
    w=(m*(reported_m-D("0.592"))+f*(reported_f-D("0.604")))/n
    thresh=(q/n-(D("0.8")*allt/(n*15179/C+absall)))/w
    assert burden_pp>D(80)>alt_pp and burden_pp>D(80)>alt_prop_pp
    result.append({"year":y,"total_cases":int(n),"printed_overdiagnosed_cases":int(k),
        "city_coefficients_implied_count":r(q,3),"printed_minus_city_count":r(model_display_diff,3),
        "printed_overdiagnosis_pct_of_cost_from_printed_cny":r(burden_pp),
        "printed_all_direct_cost_per_case_cny":r(C*nominal_direct/n),
        "printed_attributed_direct_cost_per_case_cny":r(C*nominal_overdirect/k),
        "absence_proportional_from_unrounded_input_range_compatible":ok,
        "historical_35_registry_mix_estimated_cases":r(a),
        "historical_35_mix_at_same_per_case_cost_100m_cny":r(alt_ratio),
        "historical_35_mix_at_same_per_case_cost_pct":r(alt_pp),
        "historical_35_mix_proportional_absence_rebuilt_pct":r(alt_prop_pp),
        "hypothetical_common_rural_case_share_to_reach_80_pct":r(thresh*100)})
    total_over+=k
    t3total+=allt
    t2total+=overt
    alt_published_ratio_sum+=alt_ratio
    alt_proportional_sum+=alt_prop
assert all(short_compat)
common=(max(x[0] for x in implied_unit_windows),min(x[1] for x in implied_unit_windows))
assert common[0]<=15179<=common[1] and common[0]>S["direct_cost_input_cny"]
base=D(S["direct_cost_input_cny"])
rebased=base*(1+S["cpi_medical_category_input"])**3
assert round(rebased)==15179
zh=V["zhao_2024_table1"]
assert sum(zh["thyroid_n_pre_post"])==zh["thyroid_sample_count"]
for u,v in zip([zh["thyroid_charge_components_cny_pre"],zh["thyroid_charge_components_cny_post"]],
               zh["thyroid_charge_per_surgical_admission_cny_pre_post"]):
    assert sum(u)==v
assert zh["thyroid_charge_per_surgical_admission_cny_pre_post"][1]==S["direct_cost_input_cny"]
assert zh["thyroid_length_of_stay_days_pre_post"][1]==S["work_absence_days"]
assert sum(G["2020_china_male_female"])==G["2020_china_C73"]
assert G["2020_china_C73"]<G["discussed_sun_threshold_C73_china_2020"]<G["2022_china_C73"]
o={"li_original_four_rounded_rates_pct":[r(100*v) for v in rates],
   "li_35_all_catchments_case_mix_pct_m_f":[r(100*v) for v in mixed],
   "li_relative_rural_case_share_pct_m_f":[r(pct(RN[j],UN[j]+RN[j])) for j in range(2)],
   "model_by_year":result,
   "checks":{"exact_city_multiplier_nearest_integer_matches":sum(abs(x["printed_minus_city_count"])<=.5 for x in result),
             "city_multiplier_within_one_case_matches":sum(abs(x["printed_minus_city_count"])<1 for x in result),
             "per_case_common_cny_from_20_printed_cost_cells":[r(v) for v in common],
             "example_3_applications_of_category_cpi_before_rounding":r(rebased),
             "same_cpi_after_integer_rounding":round(rebased),
             "10_year_total_100m_cny":r(t3total),"10_year_printed_attributed_100m_cny":r(t2total),
             "10_year_printed_attributed_pct":r(pct(t2total,t3total)),
             "10_year_source_mix_at_same_year_unit_cost_100m_cny":r(alt_published_ratio_sum),
             "10_year_source_mix_at_same_year_unit_cost_pct":r(pct(alt_published_ratio_sum,t3total)),
             "10_year_source_mix_at_15179_and_proportional_absence_pct":r(pct(alt_proportional_sum,t3total)),
             "10_year_published_overdiagnosed_cases":int(total_over)},
   "zhao_surgical_group_price_control":{"period_post":zh["post_window"],"n_pre_post":zh["thyroid_n_pre_post"],
      "pre_post_components_sum_cny":[sum(zh["thyroid_charge_components_cny_pre"]),sum(zh["thyroid_charge_components_cny_post"])],
      "weighted_full_comparison_sample_unit_cost_at_displayed_group_means_cny":r(D(sum(n*v for n,v in zip(zh["thyroid_n_pre_post"],zh["thyroid_charge_per_surgical_admission_cny_pre_post"])))/zh["thyroid_sample_count"]),
      "zhao_post_and_sun_2020_to_2025_example_100m_cny":r(D("10.30")*(1+S["cpi_medical_category_input"])**5)},
   "globocan":{"china_share_world_2020_pct":r(pct(G["2020_china_C73"],G["2020_world_C73"])),
               "china_share_world_2022_pct":r(pct(G["2022_china_C73"],G["2022_world_C73"])),
               "difference_2022_minus_2020_input_counts":G["2022_china_C73"]-G["2020_china_C73"],
               "2022_china_female_pct":r(pct(G["2022_china_female"],G["2022_china_C73"]))},
   "independent_later_case_curve_pct_m_f":[r(pct(u,v)) for u,v in zip(I["thyr_zhu_2013_2017_estimated_overdiagnosed_male_female"],I["thyr_zhu_2013_2017_estimation_denominator_male_female"])]}
def source_text(p):
    if p.suffix==".pdf":
        raw=subprocess.check_output(["pdftotext","-layout",str(p),"-"],text=True)
    elif p.suffix==".xml":
        raw=" ".join(ET.parse(p).getroot().itertext())
    else:
        raw=p.read_text()
        # Decode common literal escapes in the publisher's serialized JATS.
        raw=re.sub(r"\\u([0-9a-fA-F]{4})",lambda m:chr(int(m.group(1),16)),raw)
        raw=raw.replace(r"\n"," ").replace(r'\"','"')
        raw=html.unescape(re.sub(r"<[^>]+>"," ",raw))
    return raw
def norm(s):
    return " ".join(s.casefold().split())
def scan_pdf_rows(pdf):
    body=subprocess.check_output(["pdftotext","-f","4","-l","5","-layout",str(pdf),"-"],text=True)
    pg4,pg5=body.split("\f")[:2]
    p2,p3=re.split(r"表3\s+2025-2034",pg5,maxsplit=1)
    tables=[
      (pg4,("table1_male_cases","table1_female_cases","table1_female_pct","table1_total_cases",
            "table1_male_deaths","table1_female_deaths",None,"table1_total_deaths")),
      (p2,("table2_cases","table2_direct_100m","table2_absence_100m","table2_total_100m","table2_pct_of_all")),
      (p3,("table3_direct_100m","table3_mortality_100m","table3_absence_100m","table3_total_100m"))]
    accepts=[]
    for snippet,fields in tables:
        n_cells=0
        yrs=[]
        for line in snippet.splitlines():
            match=re.match(r"^\s*(20(?:2[5-9]|3[0-4]))\s{2,}(.*)$",line)
            if not match:
                continue
            yr=int(match[1])
            yrs.append(yr)
            i=S["Years"].index(yr)
            cells=re.split(r"\s{2,}",match[2].strip())[:len(fields)]
            assert len(cells)==len(fields),(yr,fields,cells)
            for cell,f in zip(cells,fields):
                if f:
                    n_cells+=1
                    assert D(cell.replace(" ",""))==D(S[f][i]),(yr,f,cell,S[f][i])
        assert yrs==S["Years"],(yrs,fields)
        accepts.append(n_cells)
    return accepts
def verify_sources(raw):
    m=json.loads((HERE/"sources.json").read_text())
    out={}
    for g in m["verify_files"]:
        p=raw/g["file"]
        text="" if p.suffix==".png" else norm(source_text(p))
        for needle in g.get("tokens",[]):
            opts=[needle] if isinstance(needle,str) else needle
            assert any(norm(z) in text for z in opts),(p,opts)
        for regex in g.get("regex",[]):
            assert re.search(regex,text,re.I),(p,regex)
        sha=g.get("byte_sha256_if_pinned")
        if sha:
            assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,p
        out[g["file"]]={"anchors":len(g.get("tokens",[]))+len(g.get("regex",[])),"byte_sha256_if_pinned":sha}
    out["pdf_numeric_cells_verified_by_table"]=scan_pdf_rows(raw/"sun-pdf.pdf")
    return out
if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--raw-dir",type=Path)
    arg=ap.parse_args()
    if arg.raw_dir:
        o["raw_checks"]=verify_sources(arg.raw_dir)
    print(json.dumps(o,ensure_ascii=False,indent=2))
