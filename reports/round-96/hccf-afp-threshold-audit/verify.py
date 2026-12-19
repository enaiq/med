#!/usr/bin/env python3
"""Reproduce the HCCF threshold and score audit using aggregate publication data."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import comb, sqrt
from pathlib import Path
import json
import re
from statistics import variance
import subprocess
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

N, P = 7080, 147
Q = N-P
TAB3 = [["0","100.00","100.00","0.00","2.08","100.00","0.00","48"],["1","98.39","100.00","1.64","2.11","100.00","1.64","47"],["2","96.05","100.00","4.04","2.16","100.00","4.04","46"],["3","89.56","98.64","10.63","2.29","99.73","9.27","44"],["4","79.01","95.92","21.35","2.52","99.60","17.27","40"],["5","66.74","91.16","33.78","2.84","99.45","24.94","35"],["6","49.79","83.67","50.93","3.49","99.32","34.60","29"],["7","32.80","79.59","68.20","5.04","99.37","47.79","20"],["8","21.24","66.67","79.72","6.52","99.12","46.39","15"],["9","9.35","52.38","91.56","11.63","98.91","43.94","9"],["10","5.08","42.18","95.70","17.22","98.74","37.88","6"],["11","1.74","25.17","98.76","30.08","98.42","23.93","3"],["12","0.68","10.88","99.54","33.33","98.14","10.42","3"],["13","0.38","6.12","99.74","33.33","98.04","5.86","3"],["14","0.11","2.04","99.93","37.50","97.96","1.97","3"]]
SUP2 = [["0","100.00","100.00","0.00","2.08","100.00","0.00","48"],["1","98.40","100.00","1.63","2.11","100.00","1.63","47"],["2","96.12","100.00","3.97","2.16","100.00","3.97","46"],["3","89.68","98.64","10.51","2.28","99.73","9.15","44"],["4","79.42","96.60","20.94","2.53","99.66","17.54","40"],["5","67.60","93.20","32.94","2.86","99.56","26.14","35"],["6","51.29","89.80","49.53","3.64","99.57","39.33","28"],["7","35.13","86.39","65.96","5.11","99.56","52.35","20"],["8","24.35","77.55","76.78","6.61","99.38","54.33","15"],["9","13.05","65.99","88.07","10.50","99.19","54.06","10"],["10","8.74","56.46","92.27","13.41","99.01","48.73","7"],["11","5.28","48.30","95.63","18.98","98.87","43.93","5"],["12","3.60","36.73","97.10","21.18","98.64","33.84","5"],["13","2.43","32.65","98.21","27.91","98.57","30.86","4"],["14","1.61","26.53","98.92","34.21","98.45","25.45","3"],["15","0.78","15.65","99.54","41.82","98.23","15.18","2"],["16","0.32","8.16","99.84","52.17","98.09","8.00","2"],["17","0.14","3.40","99.93","50.00","97.99","3.33","2"],["18","0.04","0.68","99.97","33.33","97.94","0.65","3"]]
TAB4 = [["AFP",30,"99.31","18.29","98.31"],["AFP+US",88,"95.73","23.16","99.11"],["HCCF",98,"84.12","7.70","99.16"],["HCCF+US",125,"84.12","9.62","99.62"]]
MALE = [["0.5","100","94.46","6.18","5.54","100","100","96.87","3.68","3.13","100"],["1.0","100","94.41","6.19","5.59","100","100","96.87","3.68","3.13","100"],["1.5","100","73.90","7.90","26.10","100","100","85.06","4.19","14.94","100"],["2.0","99.53","71.07","8.18","28.93","99.90","98.89","83.40","4.23","16.60","99.76"],["2.5","99.06","53.49","10.82","46.51","99.88","97.78","66.32","5.26","33.68","99.76"],["3.0","97.17","44.53","12.75","55.47","99.70","95.56","55.74","6.11","44.26","99.64"],["3.5","94.81","35.93","15.41","64.07","99.53","92.22","43.94","7.48","56.06","99.51"],["4.0","88.21","29.15","17.67","70.85","99.03","87.78","32.37","9.67","67.63","99.36"],["4.5","81.60","20.86","22.85","79.14","98.64","82.22","23.73","12.35","76.27","99.17"],["5.0","74.06","15.40","28.09","84.60","98.21","73.33","16.32","16.02","83.68","98.86"],["5.5","68.40","11.35","35.19","88.65","97.92","66.67","12.00","19.80","88.00","98.65"],["6.0","58.96","7.85","43.86","92.15","97.40","58.89","7.49","28.04","92.51","98.42"],["6.5","53.30","5.81","53.55","94.19","97.10","53.33","5.78","32.88","94.22","98.23"],["7.0","48.58","4.02","70.55","95.98","96.87","48.89","4.00","43.56","96.00","98.10"],["8.0","47.17","3.17","86.96","96.83","96.81","40.00","2.58","55.38","97.42","97.80"],["9.0","42.45","2.70","91.84","97.30","96.54","35.56","1.94","65.31","98.06","97.66"],["10.0","35.38","2.20","93.75","97.80","96.14","28.89","1.43","72.22","98.57","97.43"],["11.0","27.83","1.71","95.16","98.29","95.71","25.56","1.11","82.14","98.89","97.32"],["12.0","20.28","1.21","97.73","98.79","95.29","23.33","0.99","84.00","99.01","97.24"],["13.0","15.57","0.94","97.06","99.06","95.02","17.78","0.71","88.89","99.29","97.05"],["14.0","12.74","0.74","100","99.26","94.86","13.33","0.52","92.31","99.48","96.89"],["15.0","7.55","0.44","100","99.56","94.58","10.00","0.36","100","99.64","96.78"],["16.0","4.72","0.28","100","99.72","94.42","5.56","0.20","100","99.80","96.63"],["17.0","1.42","0.08","100","99.92","94.24","1.11","0.04","100","99.96","96.47"],["17.5","0","0","Undefined","100","94.16","0","0","Undefined","100","96.43"]]
XML_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12529590.1/PMC12529590.1.xml"
XML_SHA = "b940bd4da3a8975e0cfb9c097691eb4b157a8cc95e9ed4ee72fab3f233d0c89c"
SUP_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12529590.1/mmc1.pdf"
SUP_SHA = "c13ce81d455be6dc3fc3d0d226b662b00beb3e7c6e89f37a5b3d6e617973964a"


def value(x):
    return round(float(x),10)


def matches(a, b, published, multiplier=100):
    if b == 0:
        return published == "Undefined"
    center = F(published)
    half = F(1,2*10**len(published.partition(".")[-1])) if "." in published else F(1,2)
    return center-half <= F(a*multiplier,b) < center+half


def recover(m, displayed):
    v = [i for i in range(m+1) if matches(i,m,displayed)]
    assert len(v)==1, (m,displayed,v)
    return v[0]


def measures(n,p,tp,tn):
    fn=p-tp
    fp=n-p-tn
    return {
        "TP_FP_FN_TN": [tp,fp,fn,tn],
        "sensitivity_percent": value(100*F(tp,p)),
        "specificity_percent": value(100*F(tn,n-p)),
        "PPV_percent": value(100*F(tp,tp+fp)),
        "NPV_percent": value(100*F(tn,tn+fn)),
        "accuracy_percent": value(100*F(tp+tn,n)),
        "binary_operating_point_AUC": value((F(tp,p)+F(tn,n-p))/2),
    }


def compare():
    by={}
    sen=["20.41","59.86","66.67","85.03"]
    for i,(key,tp,sp,ppv,npv) in enumerate(TAB4):
        assert matches(tp,P,sen[i])
        fn=P-tp
        tnS, tnP, tnN = [], [], []
        for tn in range(Q+1):
            if matches(tn,Q,sp):
                tnS.append(tn)
            if matches(tp,Q-tn+tp,ppv):
                tnP.append(tn)
            if matches(tn,tn+fn,npv):
                tnN.append(tn)
        ps=set(tnP);ns=set(tnN);ss=set(tnS)
        by[key]={
            "printed_Se_Sp_PPV_NPV": [sen[i],sp,ppv,npv],
            "Specificity_anchor":[measures(N,P,tp,tn) for tn in tnS],
            "PPV_anchor":[measures(N,P,tp,tn) for tn in tnP],
            "NPV_anchor_TN_range_and_count":[min(tnN),max(tnN),len(tnN)],
            "both_predictive_values_TN":sorted(ps&ns),
            "all_metrics_TN":sorted(ps&ns&ss),
        }
    assert all(not x["all_metrics_TN"] for x in by.values())
    assert by["AFP"]["both_predictive_values_TN"] == [6799]
    assert sum(by["AFP"]["PPV_anchor"][0]["TP_FP_FN_TN"][:2]) == 164
    assert by["AFP+US"]["both_predictive_values_TN"] == []
    assert by["HCCF"]["both_predictive_values_TN"] == by["HCCF+US"]["both_predictive_values_TN"] == [5758,5759]
    return by


def score_distributions(display_rows):
    hi=[]
    for score,h,s,sp,pp,np,J,nns in display_rows:
        high, tp = recover(N,h), recover(P,s)
        fp,fn = high-tp,P-tp
        tn=Q-fp
        assert matches(tn,Q,sp) and matches(tp,high,pp)
        assert high == N or matches(tn,N-high,np)
        j = F(tp,P)+F(tn,Q)-1
        assert matches(j.numerator,j.denominator,J)
        assert matches(high,tp,nns,1)
        hi.append((int(score),tp,fp))
    assert hi[0] == (0,P,Q)
    assert [r[0] for r in hi] == list(range(len(hi)))
    bins=[(s,p-t,n-f) for (s,p,n),(_,t,f) in zip(hi,hi[1:]+[(len(hi),0,0)])]
    assert all(p>=0 and n>=0 for _,p,n in bins)
    return hi,bins


def roc_result(bins):
    win2=npast=ppast=0
    vpos=[];vneg=[]
    per_priors=[]
    for s,p,n in bins:
        a=2*npast+n
        b=2*(P-ppast)-p
        win2+=p*a
        vpos.extend([a/(2*Q)]*p)
        vneg.extend([b/(2*P)]*n)
        per_priors.append((s,p,n))
        npast+=n;ppast+=p
    A=F(win2,2*P*Q)
    se=sqrt(variance(vpos)/P+variance(vneg)/Q)
    return {
        "twice_wins":win2,
        "twice_denominator":2*P*Q,
        "AUC":value(A),
        "ordinary_grouped_DeLong_SE":value(se),
        "ordinary_grouped_DeLong_normal_CI":[value(A-1.959963984540054*se),value(A+1.959963984540054*se)],
        "bins_score_cases_controls":per_priors,
    }


def shifted_score_control(base, extended):
    """Compare cumulative margins if liver cirrhosis adds exactly four points."""
    cir=[]
    for t in range(1,len(extended)):
        def diff(i, j):
            return extended[i][j] - (base[i][j] if i<len(base) else 0)
        item=[]
        for j in (1,2):
            item.append(diff(t,j)-diff(t-1,j)+(cir[t-5][j-1] if t>=5 else 0))
        b=base[t-1] if t-1<len(base) else (t-1,0,0)
        nxt=base[t] if t<len(base) else (t,0,0)
        assert 0 <= item[0] <= b[1]-nxt[1]
        assert 0 <= item[1] <= b[2]-nxt[2]
        cir.append(item)
    sums=[sum(r[j] for r in cir) for j in (0,1)]
    assert sum(sums)==479
    # Independent first-moment identity from both entire distributions.
    points=lambda rows:sum(p+q for _,p,q in rows[1:])
    moment=points(extended)-points(base)
    assert moment==4*479
    return {"total_cirrhosis":sum(sums), "cirrhosis_cases":sums[0],
            "cirrhosis_controls":sums[1],"total_score_difference":moment}


def male_control():
    totals=[(3629,212),(2524,90)]
    rows=0;checks=0;unique_nonempty=0
    for a in MALE:
        for i,(n,p) in enumerate(totals):
            s,h,ppv,low,npv=[x+".00" if x in {"0","100"} else x for x in a[1+5*i:6+5*i]]
            tp=recover(p,s)
            nh=recover(n,h)
            fn=p-tp
            tn=n-nh-fn
            assert matches(tp,p,s) and matches(nh,n,h) and matches(tp,nh,ppv)
            assert matches(n-nh,n,low) and matches(tn,n-nh,npv)
            rows+=1
            checks+=5
            unique_nonempty+=int(nh>0)
    return {"threshold_cohort_rows":rows,"printed_fields_matched_including_undefined":checks,
            "nonempty_prediction_positive_rows":unique_nonempty}


def quantiles():
    n=2069;q3_print="3.85";published_high=891
    low_count=(3*n)//4  # conservative adjacent order-statistic rank for a usual empirical Q3
    high_cap=n-low_count
    assert F(q3_print)+F(1,200)<20 and published_high>high_cap
    return {
        "validation_n":n,
        "published_Q3_ng_per_mL":q3_print,
        "published_AFP_at_least_20":published_high,
        "minimum_below_20_under_adjacent_order_quantile":low_count,
        "conservative_upper_AFP_at_least_20":high_cap,
        "minimum_count_gap":published_high-high_cap,
        "nearest_rank_upper_AFP_at_least_20":n-((3*n+3)//4),
        "fraction_published_and_conservative_upper_percent":[value(F(published_high*100,n)),value(F(high_cap*100,n))],
    }


def paired_case_limits():
    # All joint outcomes for same 147 cases given marginal detected counts 88 and 125.
    vals=[]
    for intersection in range(66,89):
        gains, losses=125-intersection,88-intersection
        nd=gains+losses
        exact=min(F(1),2*sum(F(comb(nd,i),2**nd) for i in range(min(gains,losses)+1)))
        vals.append([intersection,gains,losses,exact])
    return {
        "known_common_case_n":147,"marginal_detected_pair":[88,125],
        "net_higher":37,
        "both_positive_min_max":[66,88],
        "new_only_min_max":[37,59],
        "old_only_min_max":[0,22],
        "two_sided_exact_McNemar_P_min_max_if_joint_binary_cohort":[
            float(min(x[-1] for x in vals)),float(max(x[-1] for x in vals))],
    }


def cost_control():
    # Published S3 evaluates all 7,080 under each named examination schedule.
    basic=F("1.05")+F("2.00")+F("6.20")
    us, lab=F("12.40"),F("3.10")
    totals=[N*x for x in (basic,basic+us,basic+lab,basic+us+lab)]
    assert totals == [65490,153282,87438,175230]
    per=[v/c for v,c in zip(totals,(30,88,98,125))]
    return {"total_USD":list(map(int,totals)),"per_detected_USD":[value(x) for x in per],
            "extra_total_USD_HCCF_plus_US_vs_AFP_plus_US":int(totals[3]-totals[1])}


def audit():
    a,b=score_distributions(TAB3)
    x,y=score_distributions(SUP2)
    r1,r2=roc_result(b),roc_result(y)
    assert r1["twice_wins"] == 1637889
    assert r1["AUC"] < .805 and .835 <= r2["AUC"] < .845
    assert b[7]==(7,19,799)
    c=compare()
    both = {}
    for name in ("AFP+US","HCCF+US"):
        q=c[name]
        both[name]={
            "accuracy_by_specificity":q["Specificity_anchor"][0]["accuracy_percent"],
            "accuracy_by_PPV":[k["accuracy_percent"] for k in q["PPV_anchor"]],
        }
    return {
        "validation_AFP":quantiles(),
        "derivation_table4":c,
        "paired_detection":paired_case_limits(),
        "published_cost_scenario":cost_control(),
        "overall_binary_accuracy":both,
        "published_score_threshold_case_positive_and_false_positive":{
            "at_least_7":a[7][1:],"strictly_more_than_7":a[8][1:],"score_exact_7_N_and_cases":[818,19],
            "score_exact_8_N_and_cases":[842,21],
        },
        "complete_integer_score_AUC":{"HCCF":r1,"Enhanced":r2},
        "cirrhosis_four_point_shift_control":shifted_score_control(a,x),
        "male_distinct_cohort_comparator_control":male_control(),
    }


def rows(root, ident):
    w=root.find(f".//table-wrap[@id='{ident}']")
    return [[" ".join("".join(c.itertext()).split()) for c in z]
            for z in w.findall("./table/tbody/tr")]


def verify_xml(raw):
    assert sha256(raw).hexdigest()==XML_SHA
    x=ET.fromstring(raw)
    b=rows(x,"tbl0001")
    i=next(i for i,z in enumerate(b) if z[0].startswith("AFP, median"))
    assert b[i][1:] == ["2.74 (1.35–6.34)","2.67 (1.97–3.85)"]
    assert b[i+2][1:] == ["6916 (97.68)","1178 (56.94)"]
    assert b[i+3][1:] == ["164 (2.32)","891 (43.06)"]
    assert rows(x,"tbl0003")==TAB3
    tab=rows(x,"tbl0004")
    assert tab[0][1:]==["30","88","98","125"] and tab[1][1:]==["147"]*4
    assert tab[3][1:]==[z[2] for z in TAB4]
    assert tab[5][1:]==[z[3] for z in TAB4]
    assert tab[6][1:]==[z[4] for z in TAB4]


def verify_supp(raw):
    assert sha256(raw).hexdigest()==SUP_SHA
    pages=subprocess.run(["pdftotext","-layout","-","-"],input=raw,check=True,
                         stdout=subprocess.PIPE).stdout.decode().split("\f")
    a=[line.split() for line in pages[2].splitlines() if line.strip()]
    a=[x for x in a if len(x)==8 and x[0].isdigit()]
    assert a==SUP2
    s3=pages[3]
    assert all(x in s3 for x in ("65,490.00","153,282.00","87,438.00","175,230.00"))


def read_url(q):
    with urlopen(Request(q,headers={"User-Agent":"Mozilla/5.0"}),timeout=30) as f:
        return f.read()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--online",action="store_true",help="check the frozen article and supplement")
    p.add_argument("--xml",type=Path,help="verify a local frozen article")
    p.add_argument("--supplement",type=Path,help="verify a local frozen supplement (pdftotext required)")
    a=p.parse_args()
    if a.online:
        verify_xml(read_url(XML_URL))
        verify_supp(read_url(SUP_URL))
    if a.xml:
        verify_xml(a.xml.read_bytes())
    if a.supplement:
        verify_supp(a.supplement.read_bytes())
    print(json.dumps(audit(),ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
