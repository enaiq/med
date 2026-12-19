#!/usr/bin/env python3
"""Recalculate public Chinese LDCT publication lines; optionally read originals with --raw-dir."""
import argparse
import hashlib
import html
import json
import math
from pathlib import Path
import re
import subprocess
import unicodedata
from fractions import Fraction

here=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument("--raw-dir",type=Path)
args=a.parse_args()
s=json.loads((here/"source-values.json").read_text())

def f(x):
    return round(float(x),8)

def flatten(t):
    t=re.sub(r"(?is)<script\b.*?</script>|<style\b.*?</style>|<!--.*?-->"," ",t)
    return " ".join(unicodedata.normalize("NFKC",html.unescape(re.sub(r"<[^>]+>"," ",t))).split())

def checks_raw(d):
    for n, sha in s["immutable_sha256"].items():
        b=(d/n).read_bytes()
        assert hashlib.sha256(b).hexdigest()==sha, n
    reg=json.loads((d/"reg.json").read_bytes())["protocolSection"]
    st=reg["statusModule"]
    en=reg["designModule"]["enrollmentInfo"]
    outcomes=reg["outcomesModule"]
    assert reg["identificationModule"]["nctId"]=="NCT02898441"
    assert [st["startDateStruct"]["date"],st["studyFirstSubmitDate"],st["studyFirstPostDateStruct"]["date"],en["count"],en["type"]]==s["clus_registry"]["start_submit_post_enrolment"]
    assert [(l["measure"],l["timeFrame"]) for l in outcomes["primaryOutcomes"]]==[("Lung cancer incidence rate","5 years")]
    assert [(l["measure"],l["timeFrame"]) for l in outcomes["secondaryOutcomes"]]==[("Lung cancer mortality","5 years"),("All-cause mortality","5 years")]
    book=d/"esmo2017-book.pdf"
    t=subprocess.check_output(["pdftotext","-f","514","-l","514","-layout",str(book),"-"],text=True)
    # The ESMO PDF page has two columns, and abstract 1403P crosses from left to right.
    lines=t.splitlines()
    left=" ".join(x[:86].strip() for x in lines)
    right=" ".join(x[86:].strip() for x in lines)
    assert "1403P" in left and "6659 eligible participants" in left, left[-1700:]
    assert re.search(r"3147 participants were r\S*\s*domly assigned to control arm, 3512",left),left[-950:]
    pat=[r"1516 participants underwent the second round",r"849\s*\(24\.2%\)",r"380 \(28\.0%\)",r"31 \(2\.0%\)",r"44 participants \(1\.3%\)",r"12 \(0\.8%\)",r"10 \(0\.3%\)",r"2 lung cancer-\s*specific deaths"]
    for p in pat:
        assert any(re.search(p,x) for x in (right,t)),p
    evidence={
      "ceb2012.html":[r"该组所有受试者的24\.2%",r"经病理确诊的假阳性率为96\.4%",r"平均每320个低剂量CT扫描可减少1个因肺癌导致的死亡",r"每320个低剂量CT筛查出1个肺癌"],
      "peking2018.html":[r"检出率提高74\.1%",r"3550名,对照组3167名",r"3512名\(98\.9%\)",r"3145名\(99\.3%\)",r"804名\(22\.9%\)"],
      "nlst-nci.html":[r"39\.1 percent had at least one positive screen",r"16\.0 percent had at least one positive screen in the chest X-ray arm",r"320 participants who would need to be screened in the NLST to prevent one death from lung cancer"],
      "ioncol-interview.html":[r"27\.81/1000人年,对照组为62\.27/100,000人年",r"累计观察74,878人年",r"6,657名参与者",r"中位随访时间11\.7年",r"sHR 0\.44"],
      "ioncol-report.html":[r"死亡率仅为27\.81/10万人年",r"对照组达到62\.27/10万人年",r"283\.19/10万人年",r"181\.15/10万人年",r"共诊断112例肺癌,对照组为64例",r"86\.6%的肺癌在I期被诊断",r"比例仅为45\.4%",r"MO14\.09"],
      "qian2026-full.html":[r"median follow-up time was 11\.7 years",r"Adjusted sHR = 0\.44",r"p for interaction = 0\.760"],
      "consensus2019.html":[r"降低20%的肺癌病死率"]
    }
    for n, patterns in evidence.items():
        buf=(d/n).read_bytes()
        try:
            h=flatten(buf.decode("utf-8-sig"))
        except UnicodeDecodeError:
            h=flatten(buf.decode("gb18030"))
        for p in patterns:
            assert re.search(p,h), (n,p)

if args.raw_dir:
    checks_raw(args.raw_dir)

def p(N,x):
    return 100*Fraction(x,N)
def fits(x,n,val,precision=1):
    half=Fraction(1,2*10**precision)
    return abs(p(n,x)-Fraction(str(val)))<=half
def fisher(k,n1,n2,total):
    den=math.comb(n1+n2,total)
    pp=[Fraction(math.comb(n1,i)*math.comb(n2,total-i),den) for i in range(total+1)]
    return sum(t for t in pp if t<=pp[k])
def int_feasible(person_years, rates, per, n, max_years=13):
    # Printed PY rounded to a whole year; rates rounded to .01 per stated denominator.
    choices=[]
    cap=[max_years*v for v in n]
    small=Fraction(person_years)-Fraction(1,2)
    large=Fraction(person_years)+Fraction(1,2)
    rs=[(Fraction(str(x))-Fraction(1,200),Fraction(str(x))+Fraction(1,200)) for x in rates]
    inds=[range(math.ceil(max(1,small-cap[1-i])*rlo/per[i]),math.floor(cap[i]*rhi/per[i])+1) for i,(rlo,rhi) in enumerate(rs)]
    for x in inds[0]:
        for y in inds[1]:
            lows=[Fraction(e)*per[i]/rs[i][1] for i,e in enumerate([x,y])]
            highs=[min(cap[i],Fraction(e)*per[i]/rs[i][0]) for i,e in enumerate([x,y])]
            a=max(lows[0],small-highs[1]);b=min(highs[0],large-lows[1])
            if a<=b:
                choices.append([x,y,[f(a),f(b)]])
    return choices
n1=s["esmo2017"]["screened_first"]
n2=s["esmo2017"]["screened_second"]
co=s["esmo2017"]["control_reported"]
ya=s["yang2018"]
a1,b1=ya["actual_screened_or_contacted"]
pE=[(849,n1,24.2),(380,n2,28.0),(80,n1,2.3),(31,n2,2.0),(44,n1,1.3),(12,n2,.8),(10,co,.3)]
esmo=[{"count":x,"n":n,"printed_percent":pv,"recalculated_percent":f(p(n,x)),"printed_precision_matches":fits(x,n,pv)} for x,n,pv in pE]
assert [i for i,v in enumerate(esmo) if not v["printed_precision_matches"]]==[1]
possible_n=[n for n in range(380,n2+1) if fits(380,n,28.0)]
ccp=s["late2026"]
rates=ccp["lung_death_rates"]
nad=[a1,b1]
late_death=int_feasible(ccp["person_years"],rates,[100000,100000],nad)
assert [[r[0],r[1]] for r in late_death]==[[11,22]]
late_incidence=int_feasible(ccp["person_years"],ccp["lung_incidence_rates"],[100000,100000],nad)
# This may have multiple feasible event pairs; see independent ambiguity in output.
literal_death=int_feasible(ccp["person_years"],rates,[1000,100000],nad)
assert literal_death
nonmiss=[dict(test="fixed no events in excluded",event=[11,22],p=f(fisher(11,*ya["randomized"],33)))]
for extra_s in range(5):
    nonmiss.append(dict(test="assign extra events only to previously excluded LDCT arm; conditional witness",event=[11+extra_s,22],p=f(fisher(11+extra_s,*ya["randomized"],33+extra_s))))
early_num=ya["early_cancers"]
cases=ya["diagnosed_cancers"]
dcase=p(cases[0],early_num[0])-p(cases[1],early_num[1])
dpers=p(a1,early_num[0])-p(b1,early_num[1])
latecrude=Fraction(str(rates[0]))/Fraction(str(rates[1]))
late_n=ccp["diagnosed_cancers_reported"]
late_p=ccp["stage_I_pct_reported"]
stage_from_reported_n=[[x for x in range(n+1) if fits(x,n,v)] for n,v in zip(late_n,late_p)]
minimum_control_witness=next((n,x) for n in range(1,201) for x in range(n+1) if fits(x,n,late_p[1]))
assert stage_from_reported_n==[[97],[]]
assert minimum_control_witness==(97,44)
assert not any(fits(x,n,late_p[1]) for n in range(1,late_n[1]+1) for x in range(n+1))

r={
 "esmo_fields":esmo,
 "esmo_380_could_display_28pct_at_n":possible_n,
 "esmo_earliest_positive_count_difference_vs_2018_publisher":849-ya["positive_at_baseline"],
 "esmo_early_definition_0_to_I_fields":[f(p(44,43)),f(p(12,11)),f(p(10,2))],
 "esmo_yang_screening_as_treated_comparison":{"esmo_reported_total_and_controls":[n1+co,co],"publisher_randomized_total_and_arms":[sum(ya["randomized"]),*ya["randomized"]],
   "publisher_participating_total_and_arms":[a1+b1,a1,b1],
   "gap_randomized_minus_participating_by_arm":[x-y for x,y in zip(ya["randomized"],[a1,b1])]},
 "esmo_early_raw_lung_death_0_vs_2_fisher_two_sided":f(fisher(0,n1,co,2)),
 "yang_stage_proportion_among_diagnosed_pct":[f(p(cases[i],early_num[i])) for i in range(2)],
 "yang_stage_proportion_point_difference_pp":f(dcase),
 "yang_stage_proportion_relative_increase_pct":f(100*(p(cases[0],early_num[0])/p(cases[1],early_num[1])-1)),
 "yang_early_diagnosis_among_actual_participants_pct":[f(p(a1,early_num[0])),f(p(b1,early_num[1]))],
 "yang_early_diagnosis_among_actual_participants_point_difference_pp":f(dpers),
 "yang_early_diagnosis_among_actual_participants_rate_ratio":f(p(a1,early_num[0])/p(b1,early_num[1])),
 "nlst_tests_then_at_least_one_positive_people":[s["nlst"]["positive_tests_percent"],s["nlst"]["persons_at_least_one_percent"]],
 "nlst_chest_xray_arm_count_according_CEB_sections_5_8":s["nlst"]["CEB_xray_n_sections_5_8"],
 "nlst_counted_test_positivity_percent":[f(p(75126,18146)),f(p(73470,5043))],
 "nlst_NNS_recovered_via_at_least_one_test_population":f(1/(Fraction(425,26232)-Fraction(346,26455))),
 "nlst_number_of_CT_tests_per_screen_detected_case":f(Fraction(75126,649)),
 "nlst_scaling_NNS_from_individuals_to_scans_via_observed_tests_per_person":f(Fraction(320*75126,26455)),
 "late_2026_stage_I_given_all_cancers": {
   "reported_rates":late_p,"reported_cancer_n":late_n,"matching_integer_numerators":stage_from_reported_n,
   "minimum_alternative_control_n_and_numerator_for_rounding":minimum_control_witness,
   "arithmetic_display_difference_pp":f(late_p[0]-late_p[1])},
 "late_2026_lung_death_rates_both_per_100000":[*rates],
 "late_2026_difference_if_literal_interview_first_per1000":[100*rates[0],rates[1]],
 "late_2026_rate_ratio_correct_then_with_misaligned_denominator":[f(latecrude),f(100*latecrude)],
 "conditional_person_time_witness_lung_deaths_same_time_13y_per_person_bound":late_death,
 "conditional_person_time_witness_incidence_same_time_13y_per_person_bound":late_incidence,
 "conditional_common_case_death_partition_if_rounded_PY_shared":[
  {"death_pair":da[:2],"incidence_pair":inr[:2],"screened_PY_common_range":[max(da[2][0],inr[2][0]),min(da[2][1],inr[2][1])]}
  for da in late_death for inr in late_incidence if max(da[2][0],inr[2][0])<=min(da[2][1],inr[2][1])],
 "crude_binary_demo_for_unknown_60_nonparticipants":nonmiss,
 "conditions_for_witnesses":"Same outcome-specified total 74,878 person-years rounded to integer, published group rates to 0.01, <=13y per enrolled participant from Nov2013–Dec2025, integer events. These are compatibility witnesses, not individually verified event records or estimate of the adjusted Fine–Gray model."
}
print(json.dumps(r,ensure_ascii=False,indent=2))

