#!/usr/bin/env python3
"""Published aggregate tables 1–5 only, no imaging data; standard-library replay."""
from collections import Counter, defaultdict
from math import erfc, exp, sqrt
import json

N=(40,41,43) # CI, NCI, HC
PAIRS=((0,2),(1,2),(0,1))
PAIR_NAMES=("CI_vs_HC","NCI_vs_HC","CI_vs_NCI")
ROI=("right_cso","left_cso","right_cr","left_cr","corpus_callosum",
     "right_cingulate","left_cingulate","right_frontal","left_frontal",
     "right_temporal","left_temporal","right_anterior_horn","left_anterior_horn",
     "right_trigone","left_trigone","right_hippocampus","left_hippocampus")
# All entries in Tables 2, 3, and 4 are headed H and P.
GLOBAL={
 "ADC":"""7.939 .019
4.129 .127
9.784 .008
6.306 .043
32.707 <.001
.219 .896
7.626 .022
7.101 .029
9.267 .010
1.765 .414
1.736 .420
6.448 .040
7.180 .028
10.175 .006
6.413 .041
1.788 .409
1.926 .382""",
 "FA":"""3.503 .174
.136 .934
15.305 <.001
9.284 .010
49.761 <.001
1.112 .573
1.168 .558
6.950 .031
12.651 .002
2.085 .353
1.277 .528
12.867 .002
3.558 .169
.964 .618
5.091 .078
4.178 .124
.146 .930""",
 "CBF":"""8.816 .012
10.476 .005
7.591 .022
6.687 .035
5.937 .051
6.927 .031
4.323 .115
14.510 <.001
4.830 .089
5.286 .071
1.949 .377
2.247 .325
1.788 .409
3.721 .156
1.032 .597
4.892 .087
2.215 .330""",
}
# Table 5: pairs CI–HC, NCI–HC, CI–NCI, each printed absolute Z and P.
PAIRED={
 "ADC":"""right_cso 2.456 .014 2.374 .053 .147 >.999
right_cr 3.112 .002 1.256 .628 1.819 .207
left_cr 2.112 .035 1.442 .450 .950 >.999
corpus_callosum 4.789 <.001 .985 .974 2.444 .015
left_cingulate .621 >.999 2.012 .044 1.874 .183
right_frontal 2.345 .019 1.528 .380 1.039 .896
left_frontal 2.789 .005 1.355 .526 1.606 .325
right_anterior_horn 2.112 .035 1.243 .641 1.270 .612
left_anterior_horn 2.345 .019 1.538 .372 1.187 .705
right_trigone 3.112 .002 1.692 .272 1.469 .426
left_trigone 2.112 .015 .954 >.999 1.587 .338""",
 "FA":"""right_cr 3.891 <.001 1.045 .888 3.768 <.001
left_cr 2.987 .003 .982 .978 2.531 .011
corpus_callosum 6.123 <.001 1.658 .292 3.778 <.001
right_frontal 2.112 .025 .042 >.999 2.350 .056
left_frontal 3.456 <.001 .687 >.999 2.222 .026
right_anterior_horn 3.012 .003 .294 >.999 2.334 .020""",
 "CBF":"""right_cso 2.786 .004 2.545 .053 .042 >.999
left_cso 3.112 .002 2.582 .513 .127 >.999
right_cr 2.345 .019 1.656 .293 1.071 .852
left_cr 2.112 .025 2.005 .129 .373 >.999
right_cingulate 2.012 .044 1.630 .309 .973 .991
right_frontal 3.789 <.001 2.345 .009 1.932 .160""",
}
H=0.0005

def p_range(s):
    if s.startswith("<"):return (0,float(s[1:]))
    if s.startswith(">"):return (float(s[1:]),1)
    c=float(s)
    return (max(0,c-H),min(1,c+H))

def same_interval(a,b):return max(a[0],b[0])<=min(a[1],b[1])

def global_rows():
    out={}
    for m,r in GLOBAL.items():
        out[m]={}
        for roi,hl in zip(ROI,r.splitlines()):
            h,p=hl.split()
            hi=float(h)
            poss=[exp(-(hi+H)/2),exp(-(hi-H)/2)] # chi-square 2 df.
            out[m][roi]={"print_H":hi,"print_p":p,"chi2_2df_p":exp(-hi/2),
                         "normal_asymptotic_P_compatible":same_interval(poss,p_range(p))}
        assert len(out[m])==17
    return out

def table1():
    C={
      "male":((18,22,20),.701,.705),
      "hypertension":((8,8,7),.228,.892),
      "hyperlipidemia":((6,6,4),.762,.683),
      "diabetes":((4,4,2),1.036,.596),
    }
    o={}
    for label,(counts,printed_chi,printed_p) in C.items():
        prop=sum(counts)/sum(N)
        ch=sum((e-x*prop)**2/(x*prop*(1-prop)) for e,x in zip(counts,N))
        o[label]={"counts":counts,"print_chi2":printed_chi,"print_p":printed_p,
                  "Pearson_chi2":ch,"Pearson_p":exp(-ch/2)}
        assert round(ch,3)==printed_chi and round(exp(-ch/2),3)==printed_p
    means=(52.22,50.61,51.65)
    sd=(7.57,8.80,7.24)
    grand=sum(n*m for n,m in zip(N,means))/sum(N)
    f=sum(n*(m-grand)**2 for n,m in zip(N,means))/2 / (sum((n-1)*s*s for n,s in zip(N,sd))/(sum(N)-3))
    fp=((sum(N)-3)/(sum(N)-3+2*f))**((sum(N)-3)/2)
    # Each mean stays entirely on the same side of the grand mean during
    # displayed two-decimal rounding. The between-group sum of squares
    # is then monotone in each group mean on the entire rounding box.
    mlo=[m-.005 for m in means]; mhi=[m+.005 for m in means]
    avg=lambda ar:sum(n*m for n,m in zip(N,ar))/sum(N)
    directions=[1 if a>avg(mhi) else -1 if b<avg(mlo) else 0 for a,b in zip(mlo,mhi)]
    assert all(directions)
    low_ssm=[a if dr>0 else b for a,b,dr in zip(mlo,mhi,directions)]
    high_ssm=[b if dr>0 else a for a,b,dr in zip(mlo,mhi,directions)]
    ssmeans=lambda ar:sum(n*(m-avg(ar))**2 for n,m in zip(N,ar))
    sswithin=lambda sh:sum((n-1)*(s+sh)**2 for n,s in zip(N,sd))
    lF=ssmeans(low_ssm)/2 / (sswithin(.005)/(sum(N)-3))
    hF=ssmeans(high_ssm)/2 / (sswithin(-.005)/(sum(N)-3))
    pF=lambda q:((sum(N)-3)/(sum(N)-3+2*q))**((sum(N)-3)/2)
    o["age"]={"means":means,"sd":sd,"F_from_published_means_sd":f,"p_from_published_means_sd":fp,
              "F_possible_after_rounding":[lF,hF],"p_possible_after_rounding":[pF(hF),pF(lF)],
              "print_F":.427,"print_P":.653}
    assert lF>.4275
    return o

def table5(global_out):
    out={}
    patterns=defaultdict(set)
    ws=[(N[i]+N[j])/sum(N) for i,j in PAIRS]
    fs=[sqrt(1/N[i]+1/N[j]) for i,j in PAIRS]
    categories=[]
    summaries={}
    for m,lines in PAIRED.items():
        out[m]={}
        for line in lines.splitlines():
            roi,*v=line.split()
            base,zlo,zhi=[],[],[]
            parts={}
            for k in range(3):
                z,p=v[2*k:2*k+2]
                x=float(z)
                tlo,thi=erfc((x+H)/sqrt(2)),erfc((x-H)/sqrt(2))
                raw=erfc(x/sqrt(2))
                pb=p_range(p)
                tr=[min(1,3*tlo),min(1,3*thi)]
                d={"print_abs_Z":z,"print_p":p,"unadjusted_two_sided_normal_p":raw,
                   "unadjusted_two_sided_p_range":[tlo,thi],
                   "Bonferroni_3pair_p":min(1,3*raw),
                   "Bonferroni_3pair_p_range":tr,
                   "matches_unadjusted":same_interval([tlo,thi],pb),
                   "matches_Bonferroni_3":same_interval(tr,pb),
                   "below_unadjusted_even_after_rounding":pb[1]<tlo,
                   "below_one_sided_unadjusted_even_after_rounding":pb[1]<tlo/2,
                   "print_significant":pb[1]<.05 or p=="<.001",
                   "Bonferroni_3_significant":tr[1]<.05,
                }
                pn=PAIR_NAMES[k];parts[pn]=d
                categories.append((m,roi,pn,d))
                patterns[z].add(p)
                base.append(x);zlo.append(x-H);zhi.append(x+H)
            hs=float(global_out[m][roi]["print_H"])
            h0=sum(w*x*x for w,x in zip(ws,base))
            hb=[sum(w*x*x for w,x in zip(ws,zlo)),sum(w*x*x for w,x in zip(ws,zhi))]
            # Three distances of one-dimensional rank means must close.
            lob=[u*f for u,f in zip(zlo,fs)]
            hib=[u*f for u,f in zip(zhi,fs)]
            closes=any(same_interval((lob[i],hib[i]),(sum(lob[j] for j in range(3) if j!=i),sum(hib[j] for j in range(3) if j!=i))) for i in range(3))
            hmaxany=sum(x*x for x in zhi)-min(x*x for x in zhi)
            out[m][roi]={"pairs":parts,"printed_global_H":hs,
                         "H_required_under_one_rank_pool":h0,
                         "H_required_under_one_rank_pool_rounding_envelope":hb,
                         "common_H_compatible":same_interval(hb,(hs-H,hs+H)),
                         "common_Dunn_distances_close":closes,
                         "max_possible_H_with_any_positive_sizes_same_rank_pool":hmaxany,
                         "global_H_above_common_pool_bound_any_group_sizes":hs-H>hmaxany}
        pair_summ={}
        for k in PAIR_NAMES:
            pair_summ[k]={a:[roi for roi,i in out[m].items() if i["pairs"][k][a]] for a in ["print_significant","Bonferroni_3_significant","below_unadjusted_even_after_rounding"]}
        summaries[m]=pair_summ
    raw_bonf_by_column={}
    for pname in PAIR_NAMES:
        c=Counter()
        for m,roi,cp,a in categories:
            if cp!=pname:continue
            k=("both" if a["matches_Bonferroni_3"] else "raw_only") if a["matches_unadjusted"] else ("bonf_only" if a["matches_Bonferroni_3"] else "neither")
            c[k]+=1
        raw_bonf_by_column[pname]={q:c[q] for q in ("raw_only","bonf_only","both","neither")}
    return out, {
       "raw_vs_Bonferroni_3_compatibility_by_column":raw_bonf_by_column,
       "outcome_counts_all_pairs": {k:sum(i[3][k] for i in categories) for k in
            ["matches_unadjusted","matches_Bonferroni_3","below_unadjusted_even_after_rounding",
             "below_one_sided_unadjusted_even_after_rounding"]},
       "test_pairs_total":len(categories),
       "strictly_below_unadjusted":[[m,roi,k,d["print_abs_Z"],d["print_p"]] for m,roi,k,d in categories if d["below_unadjusted_even_after_rounding"]],
       "pair_counts_by_marker":{m:{k:{a:len(ls) for a,ls in d.items()} for k,d in q.items()} for m,q in summaries.items()},
       "pair_ROI_lists_by_marker":summaries,
       "repeated_abs_Z_with_multiple_P":{z:sorted(s) for z,s in patterns.items() if len(s)>1},
       "common_rank_pool_compatible_H_count":sum(i["common_H_compatible"] for q in out.values() for i in q.values()),
       "common_rank_pool_closed_triangles_count":sum(i["common_Dunn_distances_close"] for q in out.values() for i in q.values()),
       "common_rank_rows_over_any_sizes_bound":[[m,k] for m,q in out.items() for k,i in q.items() if i["global_H_above_common_pool_bound_any_group_sizes"]]
    }

def main():
    g=global_rows()
    paired,summary=table5(g)
    a=table1()
    assert summary["test_pairs_total"]==69
    assert summary["pair_counts_by_marker"]["ADC"]["CI_vs_NCI"]["print_significant"]==1
    assert summary["pair_counts_by_marker"]["FA"]["CI_vs_NCI"]["print_significant"]==5
    assert summary["pair_counts_by_marker"]["FA"]["CI_vs_NCI"]["Bonferroni_3_significant"]==3
    assert summary["pair_counts_by_marker"]["CBF"]["CI_vs_NCI"]["print_significant"]==0
    assert paired["ADC"]["left_trigone"]["pairs"]["CI_vs_HC"]["below_one_sided_unadjusted_even_after_rounding"]
    assert paired["ADC"]["corpus_callosum"]["global_H_above_common_pool_bound_any_group_sizes"]
    return {"table1_controls":a,"group_sizes":N,"global_H":g,"pair_table_5":paired,"summary":summary,
            "example_medians":{
              "left_cingulate_ADC_CI_NCI_HC":[.79,.82,.79],
              "left_cso_CBF_CI_NCI_HC":[22.54,21.53,26.10],
              "corpus_callosum_ADC_CI_NCI_HC":[.80,.75,.74],
            }}

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,sort_keys=True,indent=2))
