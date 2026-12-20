#!/usr/bin/env python3
"""Replay published gallbladder-cancer aggregate statistics without network."""
import argparse
from fractions import Fraction
from itertools import product
import json
from hashlib import sha256
import re
import subprocess
from math import exp, log, erfc, sqrt, ceil
from pathlib import Path
from statistics import median

def r(x):
    return round(float(x),9)

def z(s):
    return log(-log(s))

def direction(x):
    return (x>0)-(x<0)

def score_fit(table):
    # Five time-specific intercepts, one common slope. Robust median of all within-time pairs.
    cols=[[ (row[0], z(row[0]), row[j]) for row in table if row[j] is not None ]
          for j in range(1,6)]
    slopes=[(q[2]-p[2])/(q[1]-p[1]) for c in cols for i,p in enumerate(c) for q in c[i+1:]]
    B=median(slopes)
    assert B>0
    A=[median(y-B*t for _,t,y in c) for c in cols]
    error=sorted(((abs(y-(A[j]+B*t)),j,s,y,A[j]+B*t) for j,c in enumerate(cols)
                  for s,t,y in c),reverse=True)
    return B,A,error

def score_summary(table):
    B,A,error=score_fit(table)
    def record(q):
        d,j,s,y,p=q
        return {"months":[6,12,24,36,60][j],"survival":s,
           "published_points":y,"geometry_points":r(p),"absolute_error_points":r(d)}
    return {"measured_cells":len(error),"points_per_log_cumulative_hazard":r(B),
            "month_intercepts_6_12_24_36_60":list(map(r,A)),
            "five_largest_residuals":[record(v) for v in error[:5]],
            "count_within_five_thousandths_of_a_point":sum(x[0]<=.005 for x in error)}

def order_screen(items,B):
    out=[]
    for var,lemma,HR,points,reference in items:
        gap=points-reference
        order=direction(HR-1)==direction(gap)
        out.append({
            "variable":var,"contrast":lemma,"coefficient_table_hr":HR,
            "index_and_reference_points":[points,reference],"delta_points":r(gap),
            "same_ph_score_implied_hr":r(exp(gap/B)),"same_direction":order,
            "difference_points_vs_fixed_ph_hr":r(gap-B*log(HR))
        })
    return {"n":len(items),"opposite_direction_count":sum(not x["same_direction"] for x in out),
            "opposite_direction":[[x["variable"],x["contrast"]] for x in out if not x["same_direction"]],
            "contrasts":out}


def graph_points(s):
    a=s["publications"]["Sun"]["full_nomogram_figure3"]["axes_zero_based"]
    lo,hi=a["point_0_to_100"]["x"]
    def convert(pair):
        return [r(100*Fraction(x-lo,hi-lo)) for x in pair]
    return {"female_then_male_points_figure3":convert(a["sex_female_to_male"]["x"]),
            "local_then_no_liver_excision_points_figure3":convert(a["liver_local_excision_to_no_excision"]["x"])}

def check_frozen_nomogram(path,meta):
    from PIL import Image
    from io import BytesIO
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()==meta["public_aggregate_chart_sha256"]
    im=Image.open(BytesIO(raw)).convert("L")
    assert list(im.size)==meta["native_wh"]
    for axis in meta["axes_zero_based"].values():
        y=axis["y"]
        x1,x2=axis["x"]
        ink=[x for x in range(1350,im.width) if im.getpixel((x,y))<245]
        runs=[]
        for x in ink:
            if not runs or x!=runs[-1][-1]+1:
                runs.append([x])
            else:
                runs[-1].append(x)
        assert [[x[0],x[-1]] for x in runs if len(x)>60]==[[x1,x2]]

def sun(s):
    t=s["sun_model"]["follow_up_models"]
    F=t["survival_lookup_grid"]["full_table8"]
    S=t["survival_lookup_grid"]["simple_table9"]
    bf,af,e=score_fit(F); bs,_,e2=score_fit(S)
    f=score_summary(F); ss=score_summary(S)
    assert len(e)==50 and e[0][1:4]==(0,.8,232.37) and e[0][0]>4 and e[1][0]<.005
    assert len(e2)==44 and e2[0][0]<.001
    assert round(af[0]+bf*z(.82),3)==232.370
    assert cast_count(F,.82)==0
    # Visible common-probability clock difference, independent of the global robust fit.
    six_twelve=dict((row[0],row[1]-row[2]) for row in F if row[1] is not None and row[2] is not None)
    assert set(six_twelve)=={.90,.80}
    alt=dict((row[0],row[2]) for row in F if row[2] is not None)[.8]+six_twelve[.9]
    of=order_screen(t["contrasts"]["full_table4_and6"],bf)
    os=order_screen(t["contrasts"]["simple_table5_and7"],bs)
    assert of["opposite_direction_count"]==6 and os["opposite_direction_count"]==0
    return {
        "lookup_table8_complete":f,"lookup_table9_simplified":ss,
        "complete_nomogram_6_month_232_370_implied_survival": r(exp(-exp((232.370-af[0])/bf))),
        "complete_nomogram_6_month_predicted_points_at_0_82":r(af[0]+bf*z(.82)),
        "complete_nomogram_6_month_predicted_points_at_0_80":r(af[0]+bf*z(.80)),
        "independent_6_minus_12_month_score_shift_from_90_pct":r(six_twelve[.9]),
        "independent_80_pct_6_month_score_by_12_month_column_shift":r(alt),
        "complete_hr_index_contrasts":of,"simplified_hr_index_contrasts":os,
        "linked_full_nomogram_figure3":graph_points(s)
    }

def cast_count(t,s):
    return sum(row[0]==s for row in t)

def wp(hr,lo,hi):
    se=(log(hi)-log(lo))/(2*1.959963984540054)
    return r(erfc(abs(log(hr)/se)/sqrt(2)))

def wu(s):
    q=s["wu_nec"]
    c=q["cohort"]
    assert c["identified_gb_nec_cases"]-c["lost"]==c["followed_for_main"]
    assert sum(c["followed_ajcc_stages_1_2_3_4"])==c["followed_for_main"]
    effects=[]
    for terminal,mult,uni,text,p1,p2 in q["hr_rows"]:
        effects.append({"term":terminal,"section_2_3":text,
            "table1_univariate":uni,"table1_multivariate":mult,
            "same_as_univariate_numbers":sum(x==y for x,y in zip(uni,text)),
            "same_as_multivariate_numbers":sum(x==y for x,y in zip(mult,text)),
            "printed_p_univariate_adjusted":[p1,p2],
            "wald_p_from_hr_and_95CI_width_univariate_adjusted":[wp(*uni),wp(*mult)]})
    assert sum(x["same_as_univariate_numbers"] for x in effects)==9
    assert sum(x["same_as_multivariate_numbers"] for x in effects)==0
    assert all([round(v,3) for v in x["wald_p_from_hr_and_95CI_width_univariate_adjusted"]]
               ==x["printed_p_univariate_adjusted"] for x in effects)
    g=q["advanced_treatment"]
    assert sum(g["advanced_followed_two_arms"])==sum(c["followed_ajcc_stages_1_2_3_4"][-2:])
    other=g["non_epip_other_chemo"]; no=g["non_epip_no_chemo"]
    assert other+no==g["advanced_followed_two_arms"][1]
    return {"body_vs_table_effects":effects,"total_univariate_matches":9,"total_adjusted_matches":0,
            "case_flow_checks":[c["registry_pool"],c["identified_gb_nec_cases"],c["followed_for_main"]],
            "non_ep_ip_fraction_never_treated":r(Fraction(no,no+other))}

def review(s):
    q=s["review_chain"]
    pos=q["diagnostic_marginal_groups"]["GB_cancer"]
    neg=sum(q["diagnostic_marginal_groups"].values())-pos
    k=q["k_folds"]
    sen,spe,acc=(Fraction(str(v)) for v in q["numbers_sens_spec_accuracy"])
    p=Fraction(pos,pos+neg)
    ref_acc=p*sen+(1-p)*spe
    lo=Fraction(pos//k,pos//k+ceil(neg/k))
    hi=Fraction(ceil(pos/k),ceil(pos/k)+neg//k)
    upper_strat=1-lo*(1-sen)-(1-hi)*(1-spe)
    theta=(acc-ref_acc)/((1-sen)+(1-spe))
    assert acc>max(sen,spe)>upper_strat
    return {"numbers_by_chang_abstract_and_ma_table":list(map(r,(sen,spe,acc))),
            "single_binary_pool_accuracy_span":list(map(r,(min(sen,spe),max(sen,spe)))),
            "published_accuracy_above_span_pp":r(100*(acc-max(sen,spe))),
            "if_cancer_vs_all_others_all_913": {
              "case_control_counts":[pos,neg],"pooled_accuracy_from_published_sens_spec":r(ref_acc),
              "balanced_stratified_5_fold_macro_accuracy_upper_bound":r(upper_strat),
              "stratified_case_fraction_min_max":list(map(r,(lo,hi))),
              "min_fold_case_fraction_deviation_from_average_under_macro_assumptions_pp":r(100*theta)
            }}

def run(s):
    return {"sun_5664":sun(s),"wu_81":wu(s),"ma_chang_review_transmission":review(s),
            "cohort_catalog_agreement_shared_crggc_already_declared":{
                "sun_and_wu_printed_cohort_dates":[s["sun_model"]["cohort"]["enrollment_dates"],s["wu_nec"]["cohort"]["enrollment_dates"]],
                "neuroendocrine_label_count_sun_and_wu":[s["sun_model"]["cohort"]["neuroendocrine_histology"],s["wu_nec"]["cohort"]["identified_gb_nec_cases"]],
                "death_definitions":[s["sun_model"]["cohort"]["death_event_in_method"],s["wu_nec"]["cohort"]["death_event_in_method"]]
            }}


def check_frozen_print_source(pdf_path,item,tag):
    raw=pdf_path.read_bytes()
    assert raw.startswith(b"%PDF")
    assert sha256(raw).hexdigest()==item["printed_pdf_sha256"]
    pdf_text=subprocess.run(["pdftotext","-layout","-","-"],input=raw,check=True,
                            stdout=subprocess.PIPE).stdout.decode("utf-8")
    if tag=="Sun":
        anchors=[r"\b0\.80\s+232\.370\s+209\.577\s+188\.224",
                 r"\b0\.90\s+209\.887\s+182\.930\s+161\.577",
                 r"女\s+0\.918\s+0\.836",
                 r"女\s+3\.411",
                 r"神经内分泌癌\s+86\s+1\.52"]
    else:
        anchors=[r"HR=3\.757",r"HR=2\.155",r"HR=1\.935",r"3\.576（1\.668-7\.668）",
                 r"2\.710（1\.488-4\.936）",r"2\.054（1\.222-3\.451）"]
    assert all(re.search(pattern,pdf_text) for pattern in anchors), "A frozen anchor is not visible in extracted print text."

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--sources",type=Path,default=Path(__file__).with_name("sources.json"))
    p.add_argument("--sun-pdf",type=Path,help="Optional local original journal PDF")
    p.add_argument("--wu-pdf",type=Path,help="Optional local original journal PDF")
    p.add_argument("--full-nomogram",type=Path,help="Optional local official Figure 3 PNG")
    args=p.parse_args()
    source=json.loads(args.sources.read_text(encoding="utf-8"))
    if args.full_nomogram is not None:
        check_frozen_nomogram(args.full_nomogram,source["publications"]["Sun"]["full_nomogram_figure3"])
    for path,tag in [(args.sun_pdf,"Sun"),(args.wu_pdf,"Wu")]:
        if path is not None:
            check_frozen_print_source(path,source["publications"][tag],tag)
    print(json.dumps(run(source),ensure_ascii=False,indent=2,sort_keys=True))
