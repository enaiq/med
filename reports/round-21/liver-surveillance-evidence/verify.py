#!/usr/bin/env python3
"""Recompute all checks in the R21 population liver surveillance audit."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from pathlib import Path
from statistics import NormalDist
from xml.etree import ElementTree as ET

D=Path(__file__).resolve().parent
I=json.loads((D/"source-values.json").read_text(encoding="utf-8"))
A=argparse.ArgumentParser()
A.add_argument("--raw-dir",type=Path)
args=A.parse_args()
z975=NormalDist().inv_cdf(.975)
def pair_sum(x): return [sum(t) for t in zip(*x)]
def div_pct(a,b): return 100*a/b
def fixed(x,n=9): return round(x,n)
def half(x,d=2):
    u=.5*10**(-d)
    return [x-u,x+u]
def max_se(ci,places=2):
    l,h=ci
    return math.log(half(h,places)[1]/half(l,places)[0])/(2*z975)
def min_se(events):
    return math.sqrt(sum(1/x for x in events))
def crude_rates(ev,py):
    r=[a*1e5/b for a,b in zip(ev,py)]
    ratio=r[0]/r[1]
    se=min_se(ev)
    return dict(rates=list(map(fixed,r)),ratio=fixed(ratio),wald_ci=[
        fixed(ratio*math.exp(-z975*se)),fixed(ratio*math.exp(z975*se))],
        log_wald_p=fixed(math.erfc(abs(math.log(ratio))/(math.sqrt(2)*se))))
def round_bound(events, interval):
    mi,ma=min_se(events),max_se(interval)
    return dict(events=events,ci=interval,se_floor=fixed(mi),largest_print_compatible_se=fixed(ma),
                compatible_width=mi <= ma)
def norm(x): return " ".join(unicodedata.normalize("NFKC",x).split())
def xml_text(e): return norm("".join(e.itertext()))
def table_rows(xml,tid):
    tab=xml.find(f".//table-wrap[@id='{tid}']/table")
    assert tab is not None,tid
    return [[xml_text(c) for c in tr] for tr in tab.findall(".//tbody/tr")]

def raw_validate(location):
    sources=json.loads((D/"sources.json").read_text(encoding="utf-8"))
    for name,doc in sources["artifacts"].items():
        b=(location/name).read_bytes()
        assert len(b)==doc["bytes"],name
        assert hashlib.sha256(b).hexdigest()==doc["sha256"],name
    src=ET.parse(location/"zhongshan.xml").getroot()
    t=table_rows(src,"Tab3")
    r=next(x for x in t if x[:1]==["50–64"])
    assert r[:4]==["50–64","30","86.5","74"] and r[-2:]==["1.13 (0.77, 1.66)","0.530"],r
    assert [x[1] for x in table_rows(src,"Tab4") if x[0] in ("50–59","60–64")]==["14","3"]
    t5=table_rows(src,"Tab5")
    assert t5[3][-1]=="11 (84.6)" and t5[6][-1]=="22 (51.2)",t5[:7]
    lt=subprocess.check_output(["pdftotext","-layout","-f","5","-l","5",str(location/"zhongshan.pdf"),"-"],text=True)
    assert re.search(r"50–64\s+30\s+86\.5\s+74\s+92\.0\s+1\.13",norm(lt)),norm(lt)[:200]
    pdf=subprocess.check_output(["pdftotext","-layout","-f","18","-l","18",str(location/"cnmirror.pdf"),"-"],text=True)
    assert "8962 2152 3" in norm(pdf) and "3712 1869 7" in norm(pdf)
    assert "17 966" in norm(pdf) and "50 544" in norm(pdf)
    html=(location/"cn.html").read_text(encoding="utf-8")
    html=re.sub(r"<[^>]+>"," ",html)
    assert "8962 2152 3" in norm(html) and "3712 1869 7" in norm(html)
    assert "210.1258/096914103771773320" in html
    pub=ET.parse(location/"pubmed.xml").getroot()
    src2={x.findtext(".//PMID"):norm(" ".join(xml_text(y) for y in x.findall(".//AbstractText"))) for x in pub.findall("PubmedArticle")}
    assert "men aged 30-69" in src2["14738659"]
    assert "4,385 attenders with 458 non-attenders" in src2["11857416"]
    assert "17,966 participants" in src2["30143694"]
    assert "11,114 (27.0%) of 41,219" in src2["24002724"]
    if (location/"yeh.xml").exists() and "yeh.xml" in sources["artifacts"]:
        yp=ET.parse(location/"yeh.xml").getroot()
        txt=norm(" ".join(yp.itertext()))
        for v in ["329,301","42.87","26.45","15-month"]:
            assert v in txt,v
    if "cn-coedition.pdf" in sources["artifacts"]:
        cop=subprocess.check_output(["pdftotext","-layout",str(location/"cn-coedition.pdf"),"-"],text=True)
        assert re.search(r"8\s*962\s+2\s*152",norm(cop)) and re.search(r"3\s*712\s+1\s*869",norm(cop))
    reg=json.loads((location/"zhongshan-reg.json").read_text())
    assert reg["protocolSection"]["designModule"]["studyType"]=="OBSERVATIONAL"
    assert reg["protocolSection"]["statusModule"]["studyFirstPostDateStruct"]["date"]=="2015-07-17"

Q=I["qidong"]; Z=I["zhongshan"]; Y=I["yeh_changhua"]; C=I["chen_taiwan"]; S=I["shanghai"]
g=I["guideline_table10"]
totals=[[x["screen"],x["control"]] for x in Q["waves"]]
screen_control=pair_sum(totals)
assert screen_control==g["qidong"][:2] and Q["waves"][1]["age"]==[30,69]
assert g["qidong"][3:]==Q["adjusted_plc_death_rr"]
qdeath=crude_rates(Q["hcc_deaths"],Q["person_years"])
qinc=crude_rates(Q["hcc_events"],Q["person_years"])
assert [round(x,1) for x in qdeath["rates"]]==[1138.1,1113.9]
assert round(div_pct(sum(Q["baseline_only_cells"]),screen_control[0]),1)==10.8
assert all(not round_bound(Q["hcc_deaths"],Q[k][1:])["compatible_width"] for k in
           ("adjusted_plc_death_rr","adjusted_excluding_month_1","adjusted_excluding_month_2"))

analysed=[a-b for a,b in zip(Z["volunteers_before_liver_exclusions"],Z["excluded_prior_hcc"])]
assert analysed==g["zhongshan"][:2]
assert sum(Z["volunteers_before_liver_exclusions"])==Z["eligible_total"]
assert sum(analysed)==Z["analysed_total"]
assert sum(Z["volunteer_serology"])==analysed[0]
assert g["zhongshan"][3:]==Z["mortality_adjusted_rr"][:3]
age_tab4=[pair_sum(Z["incidence_tab4_age"][:2]),pair_sum(Z["incidence_tab4_age"][2:])]
assert age_tab4==[[17,30],[40,74]]
assert pair_sum(Z["incidence_tab3_age"])==[47,104]
assert pair_sum(age_tab4)==pair_sum(Z["incidence_tab3_sex"])==pair_sum(Z["incidence_tab3_calendar"])==Z["incidence_total"]
assert pair_sum(Z["mortality_tab3_age"])==pair_sum(Z["mortality_tab3_sex"])==Z["mortality_total"]
za=round_bound(Z["incidence_tab3_age"][1], Z["age50_64_incidence_rr"][1:3])
zb=round_bound(age_tab4[1], Z["age50_64_incidence_rr"][1:3])
assert (za["compatible_width"],zb["compatible_width"])==(False,True)
assert sum(Y["invitation_by_risk"])==Y["invited"] and sum(Y["attendance_by_risk"])==Y["attended"]
assert Y["invited"]-Y["attended"]==Y["invited_nonattended"]
assert Y["early_chcis"]-Y["exclusions"]==Y["eligible"]
assert g["yeh_changhua"][:2]==[Y["attended"],Y["invited_nonattended"]]
assert g["yeh_changhua"][3:]==Y["fig4a_adjusted_concurrent"]
ar,na=Y["fig4b_rates_per_100k_attenders_nonattenders"]
assert round(ar/na,2)==Y["fig4b_rate_ratio_as_reported"]
control_effect=[1-C["adjusted_reduction"]]+[1-x for x in reversed(C["reduction_ci"])]
assert [round(x,2) for x in control_effect]==g["chen_taiwan"][3:]
sd=crude_rates(S["hcc_deaths"],S["person_years"])
assert round(sd["ratio"],2)==g["shanghai"][3]
assert [round(x,2) for x in sd["wald_ci"]]==g["shanghai"][4:]

if args.raw_dir: raw_validate(args.raw_dir)
r={"guideline_five_row_check":{
 "qin_age_first_wave_applied_to_both":Q["waves"][0]["age"],"qin_original_combined":[30,69],
 "shanghai_original_groups":[*S["arms"]],"shanghai_2004_crude_rate_capture":sd,
 "zhongshan_mortality_effect_and_group_concordance":g["zhongshan"],
 "chen_2002_control_adjusted_rr":list(map(fixed,control_effect)),
 "changhua_guideline_row":g["yeh_changhua"],
 "changhua_original_design_group_sizes_for_fig4a":["invited","outside_CHCIS_concurrent",Y["invited"],Y["uninvited_concurrent_who_did_not_attend_chcis"]]},
 "changhua":{"invited_by_risk":Y["invitation_by_risk"],"attendance_by_risk":Y["attendance_by_risk"],
     "low_or_intermediate_invited":sum(Y["invitation_by_risk"][2:]),
     "low_or_intermediate_invited_pct":fixed(div_pct(sum(Y["invitation_by_risk"][2:]),Y["invited"])),
     "within_invited_attendance_pct":fixed(div_pct(Y["attended"],Y["invited"])),
     "arithmetic_remainder_member_pool_only":Y["eligible"]-Y["invited"],
     "fig4a_adjusted_versus_concurrent":Y["fig4a_adjusted_concurrent"],
     "fig4a_adjusted_versus_historical":Y["fig4a_adjusted_historical"],
     "fig4b_unadjusted_rate_ratio_from_published_rates":fixed(ar/na),
     "fig4_outcome_window_months":Y["fig4_plotted_months"]},
 "qidong":{"wave_sample":totals,"second_wave_percent":fixed(div_pct(sum(totals[1]),sum(screen_control))),
     "groups":screen_control,"mortality_crude":qdeath,"incidence_crude":qinc,
     "fully_attended_by_wave_pct":[fixed(div_pct(a,b[0])) for a,b in zip(Q["fully_attended_by_wave"],totals)],
     "baseline_only":sum(Q["baseline_only_cells"]),
     "screen_table3_four_accuracy_pct":[fixed(div_pct(a,b)) for a,b in Q["afp_accuracy_table3"]],
     "stage1_case_pct":[fixed(div_pct(a,b)) for a,b in zip(Q["stage1_cases"],Q["hcc_events"])],
     "poisson_wald_ci_lower_width_conditional":[round_bound(Q["hcc_deaths"],Q[k][1:]) for k in
       ("adjusted_plc_death_rr","adjusted_excluding_month_1","adjusted_excluding_month_2")]},
 "zhongshan":{"eligibility_and_analysis":{"target":Z["eligible_total"],"excluded":Z["excluded_prior_hcc"],
     "included":analysed,"participating_serology_strata":Z["volunteer_serology"],
     "baseline_us":Z["baseline_us"],"ever_us":Z["ever_us"],"all_expected_us":Z["all_expected_us"],
     "all_expected_pct_seropositive":fixed(div_pct(Z["all_expected_us"],Z["volunteer_serology"][0])),
     "all_expected_pct_participating":fixed(div_pct(Z["all_expected_us"],analysed[0]))},
   "incidence_ages_tab3":Z["incidence_tab3_age"],"incidence_ages_tab3_total":pair_sum(Z["incidence_tab3_age"]),
   "incidence_ages_tab4":age_tab4,"incidence_ages_check":[za,zb],
   "total_cases":Z["incidence_total"],"total_deaths":Z["mortality_total"],
   "non_attender_early_local_pct":fixed(div_pct(Z["early_stage_controls_surgery_local"][1],Z["early_stage"][1])),
   "hbsag_neg_printed_case_death_pct":Z["hb_negative_printed_total_pct"],
   "hbsag_neg_total_pct":fixed(div_pct(sum(Z["hb_negative_stage_deaths"]),sum(Z["hb_negative_stage_cases"]))),
   "hbsag_neg_staged_only_pct":fixed(div_pct(sum(Z["hb_negative_stage_deaths"]),sum(Z["hb_negative_stage_cases"][:-1]))),
   "hbsag_pos_total_pct":fixed(div_pct(sum(Z["hb_positive_stage_deaths"]),sum(Z["hb_positive_stage_cases"]))),
   "hbsag_pos_staged_only_pct":fixed(div_pct(sum(Z["hb_positive_stage_deaths"]),sum(Z["hb_positive_stage_cases"][:-1]))),
   "us_young_two_three_pct":[fixed(div_pct(x[0],Z["us_tab2_age35_39_n"])) for x in Z["us_tab2_age35_39_two_three"]]}}
print(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False))
