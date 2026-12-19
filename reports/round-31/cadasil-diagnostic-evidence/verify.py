#!/usr/bin/env python3
"""CADASIL aggregate-only arithmetic. Python 3.9+, no external packages."""
import argparse
import json
import math
from fractions import Fraction as F
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "inputs.json").read_text(encoding="utf-8"))

def rounded(x, places):
    if isinstance(x, F):
        x = Decimal(x.numerator) / Decimal(x.denominator)
    return str(Decimal(str(x)).quantize(Decimal(10) ** -places, rounding=ROUND_HALF_UP))

def percent(k, n, d=2):
    return rounded(F(100*k, n), d)

def ratio_candidates(label, n, allow_smaller=False):
    digits = len(label.partition(".")[2])
    return [(k, m) for m in (range(1, n+1) if allow_smaller else [n])
            for k in range(m+1) if percent(k, m, digits) == label]

def ordinary_group_p(k1, n1, k0, n0):
    a, b, c, d = k1, n1-k1, k0, n0-k0
    n = n1+n0
    divisor = n1*n0*(a+c)*(b+d)
    if not divisor:
        raise ValueError("Degenerate table")
    delta = abs(a*d-b*c)
    chi = n*delta**2/divisor
    yates = n*max(0, delta-n/2)**2/divisor
    mh = (n-1)*delta**2/divisor
    # Conditional on both margins; all equality comparisons are exact integers.
    def h(i):
        return math.comb(a+c,i)*math.comb(b+d,n1-i)
    fisher = sum(h(i) for i in range(max(0,n1-b-d),min(n1,a+c)+1)
                 if h(i)<=h(a))/math.comb(n,n1)
    return {"Pearson":math.erfc(math.sqrt(chi/2)), "Pearson_chi_square":chi,
            "Yates":math.erfc(math.sqrt(yates/2)), "CMH_unstratified":math.erfc(math.sqrt(mh/2)),
            "Fisher_two_sided":fisher}

def p_rounding_matches(d, printed):
    places = len(printed.partition(".")[2])
    return [key for key, value in d.items() if key != "Pearson_chi_square"
            and rounded(value, places) == printed]

def wilson_cc(k,n):
    p=k/n; z=1.959963984540054
    b=2*(n+z*z)
    l=0 if k==0 else (2*k+z*z-1-z*math.sqrt(z*z-2-1/n+4*p*(n*(1-p)+1)))/b
    u=1 if k==n else (2*k+z*z+1+z*math.sqrt(z*z+2-1/n+4*p*(n*(1-p)-1)))/b
    return [rounded(100*l,9),rounded(100*u,9)]

def score_moments(hist):
    n=sum(hist.values()); s=sum(i*k for i,k in hist.items()); ss=sum(i*i*k for i,k in hist.items())
    return n,s/n,math.sqrt((ss-s*s/n)/(n-1)),min(hist),max(hist)

def welch(a,b):
    n,m,s,*_=a; N,M,S,*_=b
    v=s*s/n; w=S*S/N
    df=(v+w)**2/(v*v/(n-1)+w*w/(N-1))
    t=(m-M)/math.sqrt(v+w)
    # Symmetric t density; Simpson integrate 0 to |t|.
    h=abs(t)/4096
    norm=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2)-math.log(df*math.pi)/2)
    def dens(x): return norm*(1+x*x/df)**(-(df+1)/2)
    integral=h/3*(dens(0)+dens(abs(t))+sum((4 if i%2 else 2)*dens(i*h) for i in range(1,4096)))
    return {"t":t,"df":df,"two_sided_p":1-2*integral}

def run():
    h=DATA["he_2016"]
    tp,fp=h["included_gene_positive"],h["included_gene_negative"]
    n0=h["initial_scored_and_gene_tested"]-h["included"]
    assert tp+fp==h["included"]
    # Reference results in the unreported, score-below-8 group are an unknown input.
    cells=[{"TP":tp,"FP":fp,"FN":n0-tn,"TN":tn,
            "sensitivity_percent":percent(tp,tp+n0-tn),
            "specificity_percent":percent(tn,fp+tn)} for tn in range(n0+1)]
    equality=[x for x in cells if x["specificity_percent"]==h["abstract_specificity_percent"]]
    assert [(x["FN"],x["TN"]) for x in equality]==[(4,24)]
    results={"threshold_ge_8": {
        "PPV_fraction":[tp,tp+fp], "PPV_percent":percent(tp,tp+fp),
        "published_screen_positive_to_excluded":[tp+fp,n0],
        "negative_group_completions":cells,
        "specificity_percent_bounds":[cells[0]["specificity_percent"],cells[-1]["specificity_percent"]],
        "sensitivity_percent_bounds":[cells[0]["sensitivity_percent"],cells[-1]["sensitivity_percent"]],
        "completions_printing_abstract_specificity":equality,
    }}
    score_tests={}
    for label,ppos,pneg,p in h["comparison_rows"]:
        apos=ratio_candidates(ppos,tp); aneg=ratio_candidates(pneg,fp)
        interpretation="nearest_at_printed_precision"
        if label=="family_migraine_2_generations" and not apos:
            # Printed 16.66 is the truncation of 4/24, not normal rounding to 2 decimals.
            assert F(100*4,tp)==F(50,3)
            apos=[(4,tp)]
            interpretation="CADASIL group percentage uses truncation"
        assert len(apos)==len(aneg)==1,(label,apos,aneg)
        (k,n),(l,m)=apos+aneg
        ps=ordinary_group_p(k,n,l,m)
        score_tests[label]={"case":[k,n],"other":[l,m],"published_p":p,"printed_percent_rule":interpretation,
                            **ps,"matching_methods_at_printed_precision":p_rounding_matches(ps,p)}
        if label=="recurrent_stroke":
            all_subsets=[]
            for k,n in ratio_candidates(ppos,tp,True):
                for l,m in ratio_candidates(pneg,fp,True):
                    alt=ordinary_group_p(k,n,l,m)
                    all_subsets.append({"case":[k,n],"other":[l,m],**alt,
                                         "matching_methods":p_rounding_matches(alt,p)})
            assert len(all_subsets)==4 and not any(x["matching_methods"] for x in all_subsets)
            score_tests[label]["same_printed_percentages_with_smaller_denominators"]=all_subsets
    results["he_comparisons"]=score_tests
    # Popoviciu bound for the empirical n-denominator variance of scores, converted to sample SEM.
    # Histograms are explicitly synthetic, used only as a sample-SD sensitivity/possibility control.
    hg=[{10:1,14:13,19:6,20:3,22:1},{8:1,12:36,13:1,16:20,17:33,22:1}]
    score_rows=[]
    for row,hist in zip(h["score_summary"],hg):
        n,mu,sd,a,b=score_moments(hist)
        assert n==row["n"] and a==row["minimum"] and b==row["maximum"]
        assert rounded(mu,1)==row["mean"] and rounded(sd,1)==row["spread"]
        bound=(b-a)/(2*math.sqrt(n-1))
        print_low=float(row["spread"])-.05
        assert print_low>bound
        score_rows.append({"n":n,"maximum_possible_sample_SEM":bound,"printed_rounding_lower_bound":print_low,
                           "synthetic_sample_SD_histogram":hist,"synthetic_mean":mu,"synthetic_sample_SD":sd})
    t_control=welch(*(score_moments(t) for t in hg))
    assert rounded(t_control["two_sided_p"],3)=="0.047"
    results["score_SEM_audit"]={"groups":score_rows,"synthetic_welch":t_control}

    p=DATA["pescini_2012"]; P=p["positive_early_sample"]; N=p["negative_early_sample"]; M=N+p["negative_added_sample"]
    k1=ratio_candidates(p["final_sensitivity_specificity_percent"][0],P)
    k0=ratio_candidates(p["final_sensitivity_specificity_percent"][1],M)
    assert k1==[(59,61)] and k0==[(69,93)]
    cis=[wilson_cc(*x) for x in k1+k0]
    assert [[rounded(x,1) for x in l] for l in cis]==p["final_intervals_percent"]
    results["pescini_controls"]={
        "preliminary_case":ratio_candidates(p["preliminary_sensitivity_specificity_percent"][0],P),
        "preliminary_other":ratio_candidates(p["preliminary_sensitivity_specificity_percent"][1],N),
        "final_case":k1,"final_other":k0,"final_continuity_corrected_Wilson_intervals_percent":cis,
        "final_specificity_candidates_if_54_only":ratio_candidates(p["final_sensitivity_specificity_percent"][1],N)}
    c=DATA["cai_2019"]; cn,cm=c["group_n"]
    cs={}
    for l,a,b,p in c["published_abstract_rows"]:
        ps=ordinary_group_p(a,cn,b,cm)
        cs[l]={"case":[a,cn],"other":[b,cm],"published_p":p,
               **ps,"matching_methods_at_printed_precision":p_rounding_matches(ps,p)}
    cna,cma=DATA["national_consensus"]["reported_chinese_sensitivity_range_percent"][0],DATA["national_consensus"]["reported_chinese_specificity_range_percent"][1]
    results["fujian_abstract_controls"]={"comparisons":cs,
        "conditional_only_if_same_roc_groups":{
            "case":ratio_candidates(cna,cn),"other":ratio_candidates(cma,cm)}}
    w=DATA["wang_2020"]; li=DATA["liu_2015"]
    results["other_china_sensitivity"]={
        "Wang_percent":percent(w["detected"],w["diagnosed"],1),
        "Liu_fraction":[li["gene_positive"]-li["below_threshold"],li["gene_positive"]]}
    m=DATA["pathology_external"]["markus_2002_verified_from_tikka_full_text"]
    results["GOM"]={
        "He_fraction":[h["gom_detected"],h["biopsied_gene_positive"]],
        "He_percent":percent(h["gom_detected"],h["biopsied_gene_positive"]),
        "He_GOM_not_seen_count_in_biopsied_gene_positive":h["biopsied_gene_positive"]-h["gom_detected"],
        "Markus_fraction":m,"Markus_percent":percent(*m)}
    return results

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--check",action="store_true")
    args=ap.parse_args()
    out=json.dumps(run(),indent=2,sort_keys=True,ensure_ascii=False)+"\n"
    if args.check:
        assert (ROOT/"results.json").read_text(encoding="utf-8")==out,"results.json differs"
        print("CADASIL aggregate checks reproduced")
    else:
        print(out,end="")

if __name__=="__main__":
    main()
