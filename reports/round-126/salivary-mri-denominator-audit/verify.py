#!/usr/bin/env python3
"""Offline audit. The constants transcribe published aggregates; no external files."""
import itertools
import json
import math
import statistics
from fractions import Fraction as F

# Publishing anchors: Zhang (2026) Tables 3–5 and §§1.1–1.5, 2.1–2.4, 3.2–3.5.
# Zhou (2024) Tables 3–4 and §§1.1, 1.4, 2.2–2.4, 3.3, Fig. 4 caption.
JIN = [
    ["PA-WT",27,35,"WT","PA"],
    ["PA-MT",16,35,"MT","PA"],
    ["WT-MT",16,27,"MT","WT"],
]
# Per row: model, threshold, sensitivity %, specificity %, accuracy %, AUC, Youden J.
JIN_ROWS = [
    [
        ["T1","1229.53","96.3","57.1","64.5",".732",".534"],
        ["T2","78.45","88.9","97.1","88.7",".958",".860"],
        ["MD","1.26","63.0","100.0","79.0",".848",".630"],
        ["MK",".82","74.1","100.0","85.5",".909",".741"],
        ["T2_MK",None,"92.6","91.4","91.9",".970",".840"],
        ["T2_MD_MK",None,"92.6","100.0","95.2",".979",".926"],
        ["ALL",None,"96.3","97.1","96.8",".993",".934"],
    ],
    [
        ["T2","99.11","87.5","88.6","84.3",".879",".761"],
        ["MD","1.68","68.8","71.4","74.5",".779",".402"],
        ["MK",".71","68.8","88.6","82.4",".872",".574"],
        ["T2_MK",None,"87.5","88.6","88.2",".923",".761"],
        ["T2_MD_MK",None,"93.8","82.9","88.2",".936",".767"],
    ],
    [
        ["T1","1082.89","93.8","77.8","83.7",".884",".716"],
        ["T2","76.35","87.5","85.2","72.1",".803",".727"],
        ["T1_T2",None,"81.3","92.6","88.4",".900",".739"],
    ],
]
# Per row: first model, second model, printed Z, printed P.
DELONG = [
    [
        ["T1","T2_MK",-10.752,"<.001"],
        ["T1","T2_MD_MK",-10.985,"<.001"],
        ["T1","ALL",-10.895,"<.001"],
        ["T2","T2_MK",-20.589,"<.001"],
        ["T2","T2_MD_MK",-20.91,"<.001"],
        ["T2","ALL",-30.184,"<.001"],
        ["MD","T2_MK",-13.369,"<.001"],
        ["MD","T2_MD_MK",-14.316,"<.001"],
        ["MD","ALL",-15.57,"<.001"],
        ["MK","T2_MK",-1.529,".126"],
        ["MK","T2_MD_MK",-1.611,".107"],
        ["MK","ALL",-2.001,".045"],
        ["T2_MK","T2_MD_MK",-1.163,".245"],
        ["T2_MK","ALL",-1.406,".160"],
        ["T2_MD_MK","ALL",-0.863,".388"],
    ],
    [
        ["T2","T2_MK",-7.891,"<.001"],
        ["T2","T2_MD_MK",-8.127,"<.001"],
        ["MD","T2_MK",-6.824,"<.001"],
        ["MD","T2_MD_MK",-7.203,"<.001"],
        ["MK","T2_MK",-1.419,".156"],
        ["MK","T2_MD_MK",-1.639,".101"],
        ["T2_MK","T2_MD_MK",-1.018,".309"],
    ],
    [
        ["T1","T2",0.792,".428"],
        ["T1","T1_T2",-0.596,".551"],
        ["T2","T1_T2",-1.182,".237"],
    ],
]
# Per row: comparison, model, positive class, negative class, Se %, Sp %, AUC.
BIN = [
    ["BT-MT","TBFmax","MT","BT","100.00","24.56",".56"],
    ["BT-MT","ADCmin","MT","BT","100.00","35.09",".60"],
    ["BT-MT","FA","MT","BT","81.82","70.18",".78"],
    ["WT-MT","TBFmax","MT","WT","81.82","76.47",".75"],
    ["WT-MT","ADCmin","MT","WT","72.73","82.35",".65"],
    ["WT-MT","FA","MT","WT","72.73","94.12",".85"],
    ["PA-MT","TBFmax","MT","PA","72.73","86.96",".81"],
    ["PA-MT","ADCmin","MT","PA","100.00","60.87",".78"],
    ["PA-MT","FA","MT","PA","100.00","65.22",".87"],
    ["PA-MT","TBFmax_ADCmin_FA","MT","PA","100.00","86.96",".98"],
    ["WT-PA","TBFmax","WT","PA","94.12","91.30",".90"],
    ["WT-PA","ADCmin","PA","WT","95.65","82.35",".85"],
    ["WT-PA","FA","PA","WT","52.17","88.24",".68"],
    ["WT-PA","TBFmax_ADCmin","PA","WT","91.30","94.12",".90"],
]


def grid(value, denominator, kind="percent"):
    # Exact decimal round-to-nearest envelope; both .5 endpoints are allowed.
    digits = len(value.split(".")[1])
    center = F(value) / (100 if kind == "percent" else 1)
    half = F(1, 2 * 10**digits * (100 if kind == "percent" else 1))
    lo, hi = (center - half) * denominator, (center + half) * denominator
    return list(range(max(0, math.ceil(lo)), min(denominator, math.floor(hi)) + 1))


def row_rates(m, n, s, c, a):
    tp, tn = grid(s, m), grid(c, n)
    joined = sorted({x+y for x,y in itertools.product(tp,tn)})
    listed = grid(a,m+n)
    return tp,tn,joined,listed,bool(set(joined)&set(listed))


def jin_rates():
    out = []
    for (pair,m,n,p,nclass), rows in zip(JIN,JIN_ROWS):
        for model,t,s,c,a,auc,J in rows:
            tp,tn,joined,listed,ok = row_rates(m,n,s,c,a)
            flip = row_rates(n,m,s,c,a)
            assert len(tp) == len(tn) == len(joined) == len(listed) == 1
            calc_J = (F(s)+F(c))/100-1
            raw_J = F(tp[0],m)+F(tn[0],n)-1
            out.append(dict(pair=pair,model=model,threshold=t,printed={"Se_pct":s,"Sp_pct":c,"Acc_pct":a,
                            "AUC":auc,"Youden":J},
                            positive_class=p,negative_class=nclass,N_pos=m,N_neg=n,
                            TP=tp[0],TN=tn[0],FN=m-tp[0],FP=n-tn[0],
                            correct_from_Se_Sp=joined[0],correct_implied_by_Acc=listed[0],
                            accuracy_from_Se_Sp_percent=round(100*joined[0]/(m+n),10),
                            discrepancy_in_correct_units=joined[0]-listed[0],closes=ok,
                            swapped_labels_Se_Sp_realisable=bool(flip[0] and flip[1]),
                            swapped_labels_all_three_close=flip[4],
                            printed_Youden_exactly_from_printed_rates=calc_J==F(J),
                            printed_Youden_matches_raw_rates_at_3_decimals=abs(raw_J-F(J))<=F(1,2000)))
    assert sum(r["closes"] for r in out)==6
    assert not any(r["swapped_labels_all_three_close"] for r in out if not r["closes"])
    assert all(r["printed_Youden_exactly_from_printed_rates"] for r in out)
    return out


def delong_variance_floor(d,m,n):
    # Scaling the paired-AUC variance by (2*m*n)**2 gives
    # m*sample_variance(row_sums) + n*sample_variance(column_sums).
    # For q integers with sum d and r=d%q, q*s² is minimized by
    # q-r copies floor(d/q) and r copies ceil(d/q), giving r*(q-r)/(q-1).
    rm,rn=d%m,d%n
    return F(rm*(m-rm),m-1)+F(rn*(n-rn),n-1)


def bound_z2(d,m,n):
    var=delong_variance_floor(d,m,n)
    return None if not var else F(d*d)/var


def jin_delong():
    out=[]
    for (pair,m,n,p,nclass), scored, tested in zip(JIN,JIN_ROWS,DELONG):
        areas={model:auc for model,t,s,c,a,auc,J in scored}
        numerator={k:grid(v,2*m*n,"fraction") for k,v in areas.items()}
        for first,second,z,pval in tested:
            d=sorted({abs(x-y) for x,y in itertools.product(numerator[first],numerator[second])})
            z2=[bound_z2(k,m,n) for k in d]
            maxz2=max(z2) if all(x is not None for x in z2) else None
            z_min=abs(F(str(z)))-F(1,2000) # 3-place report
            bad=maxz2 is not None and maxz2<z_min**2
            out.append(dict(pair=pair,n_positive=m,n_negative=n,models=[first,second],
                            printed_AUCs=[areas[first],areas[second]],printed_Z=z,printed_P=pval,
                            possible_twice_U=[numerator[first],numerator[second]],
                            possible_abs_twice_U_differences=d,
                            lower_bounds_scaled_variance=[str(delong_variance_floor(k,m,n)) for k in d],
                            max_abs_Z=round(math.sqrt(maxz2),9) if maxz2 is not None else None,
                            max_abs_Z_squared_fraction=str(maxz2) if maxz2 is not None else None,
                            outside_standard_paired_DeLong_bound=bad))
    assert len(out)==25
    assert [(r["pair"],r["models"]) for r in out if r["outside_standard_paired_DeLong_bound"]]==[
        ("PA-WT",["T2","T2_MK"]),("PA-WT",["T2","T2_MD_MK"]),("PA-WT",["T2","ALL"])]
    return out


def delong_control():
    # Synthetic paired scores, intentionally including cross-class ties.
    pos=[[2,4,3,6],[0,5,4,6]]
    neg=[[2,1,3,5,4],[2,1,6,4,3]]
    m,n=len(pos[0]),len(neg[0])
    def score(x,y): return (x>=y)+(x>y)
    z=[[score(x,y)-score(a,b) for y,b in zip(*neg)] for x,a in zip(*pos)]
    R=[sum(row) for row in z]
    C=[sum(col) for col in zip(*z)]
    d=sum(R)
    assert d!=0 and sum(C)==d
    var=m*statistics.variance(R)+n*statistics.variance(C)
    vmin=delong_variance_floor(d,m,n)
    assert var>=vmin>0
    w=math.sqrt(2.0)
    for q in range(2,7):
        for s in range(-2*q,2*q+1):
            low,r=divmod(s,q)
            v=[low]*(q-r)+[low+1]*r
            assert F(q)*statistics.variance(list(map(F,v)))==F(r*(q-r),q-1)
    return {"m":m,"n":n,"twice_U_difference":d,"observed_scaled_variance":var,
            "integer_floor":float(vmin),"abs_Z":abs(d)/math.sqrt(var),"upper_Z":abs(d)/math.sqrt(vmin),
            "two_sided_P":math.erfc(abs(d)/math.sqrt(var)/w)}


def jin_separation():
    published={"PA":["115.33","107.38","136.24"],"WT":["67.13","64.84","75.39"],"MT":["86.36","77.78","95.07"]}
    out=[]
    for other,m,auc,thr,z,s,c in [
        ("WT",27,".958","78.45","-6.140","88.9","97.1"),
        ("MT",16,".879","99.11","-4.304","87.5","88.6")]:
        n=35
        low,mid,high=map(F,[published[other][2],thr,published["PA"][1]])
        assert low<mid<high
        tot=m*n
        eq_ties=grid(auc,2*tot,"fraction")
        untied=[u//2 for u in eq_ties if u%2==0]
        sd=math.sqrt(tot*(m+n+1)/12)
        mw_no_ties=[(tot/2-u)/sd for u in untied]
        assert any(abs(u-float(z))<.0005 for u in mw_no_ties)
        out.append(dict(pair="PA-"+other,printed_T2_summary=published,threshold_ms=thr,
                        printed_AUC=auc,printed_Se_Sp_pct=[s,c],n_pair_comparisons=tot,
                        printed_T2_Mann_Whitney_Z=z,possible_U_from_AUC=[u/2 for u in eq_ties],
                        lost_full_win_equivalents=[(2*tot-u)/2 for u in eq_ties],
                        AUC_from_literal_strict_separation=1,
                        sensitivity_specificity_pct_at_printed_threshold_under_literal_extremes=[100,100],
                        min_abs_standard_Mann_Whitney_Z_if_strict_gap_allowing_continuity_correction=(tot/2-.5)/sd,
                        Z_reconstructed_from_rounded_AUC_without_ties_or_continuity=mw_no_ties))
    return out


def bin_rates():
    printed={"BT":55,"WT":15,"PA":23,"MT":11,"other_BT":17}
    fields={k:[] for k in ["BT","WT","PA","MT"]}
    choices=[]
    for pair,model,p,n,s,c,auc in BIN:
        fields[p].append(s)
        fields[n].append(c)
    for label,v in fields.items():
        all_n=[i for i in range(1,67) if all(grid(cell,i) for cell in v)]
        choices.append((label,all_n))
    denom=dict(choices)
    joined=[dict(zip(denom,a)) for a in itertools.product(*denom.values())
            if a[0]==a[1]+a[2]+printed["other_BT"] and a[2]==printed["PA"] and a[3]==printed["MT"]]
    assert denom=={"BT":[57],"WT":[17,34,51],"PA":[23,46],"MT":[11,22,33,44,55,66]}
    assert joined==[{"BT":57,"WT":17,"PA":23,"MT":11}]
    compat=joined[0]
    rows=[]
    for pair,model,p,n,s,c,auc in BIN:
        def g(sz): return [grid(s,sz[p]),grid(c,sz[n])]
        ps,pn=g(printed)
        xs,xn=g(compat)
        assert len(xs)==len(xn)==1
        rows.append(dict(pair=pair,model=model,positive_class=p,negative_class=n,
                         AUC=auc,printed_Se_Sp_pct=[s,c],candidates_at_printed_sizes=[ps,pn],
                         numerators_at_table_implied_size=[xs[0],xn[0]],
                         denominators_at_table_implied_size=[compat[p],compat[n]],
                         compatible_with_printed_labels_sizes=bool(ps and pn),
                         swapped_at_printed_sizes_compatible=bool(grid(s,printed[n]) and grid(c,printed[p]))))
    assert all(r["compatible_with_printed_labels_sizes"]==(r["pair"]=="PA-MT") for r in rows)
    assert not any(r["swapped_at_printed_sizes_compatible"] for r in rows if r["pair"]!="PA-MT")
    return dict(printed_recruitment=printed,printed_total=66,denominator_search_each_1_to=66,
                compatible_denominators_at_2_decimals=denom,pooled_counts_with_PA_MT_other_fixed=compat,
                implied_total_analysis_units_if_subgroups_partition_BT=compat["BT"]+compat["MT"],
                table_4=rows)


def main():
    rates=jin_rates()
    sep=jin_separation()
    delong=jin_delong()
    binz=bin_rates()
    wt_t1=next(r for r in rates if (r["pair"],r["model"])==("PA-WT","T1"))
    control=next(r for r in rates if (r["pair"],r["model"])==("PA-WT","ALL"))
    out={"zhang_2026":{"recruitment":{"PA":35,"WT":27,"MT":16},
         "source_locations":{"demographics":"Table 1 and §2.1","T2_group_summary":"Table 3",
         "operating_points":"Table 4 and Fig. 4","DeLong":"Table 5 and §§2.2.1–2.2.3"},
         "T2_strict_separation_checks":sep,"table_4":rates,
         "table_4_counts":{"rows":len(rates),"closed":sum(r["closes"] for r in rates),
                           "nonclosed":sum(not r["closes"] for r in rates),
                           "Youden_matching_rounded_Se_Sp":sum(r["printed_Youden_exactly_from_printed_rates"] for r in rates),
                           "Youden_matching_raw_Se_Sp_at_3_decimals":sum(r["printed_Youden_matches_raw_rates_at_3_decimals"] for r in rates)},
         "table_5_paired_DeLong_checks":delong,"paired_DeLong_synthetic_control":delong_control(),
         "controls":{"PA_WT_all_four_accuracy":f"{control['correct_from_Se_Sp']}/62",
                     "T1_PA_incorrect_calls_as_WT":f"{wt_t1['FP']}/35",
                     "T1_WT_incorrect_calls_as_PA":f"{wt_t1['FN']}/27"},
         "logistic_sex_direction":{"P_outcome_in_2_4":"MT","male_code":1,
                           "male_coefficient":"3.603","printed_adjusted_OR":36.704,
                           "reciprocal_for_WT":1/36.704,
                           "printed_CI_for_modeled_outcome":[1.589,847.806],
                           "reciprocal_WT_CI":[1/847.806,1/1.589],
                           "discussed_direction":"WT higher in males",
                           "male_WT_n":26,"WT_n":27,"male_MT_n":9,"MT_n":16,
                           "crude_OR_for_MT_male_vs_female":float(F(9,26)/F(7,1))}},
         "zhou_2024":binz}
    out["zhou_2024"]["Figure_4C_endpoint"]={"Chinese_caption_and_2_4_and_table_4":"WT vs PA",
        "English_caption_and_3_3_for_combined_TBFmax_ADCmin":"WT vs MT",
        "numeric_combo_AUC_in_WT_PA_block":"0.90"}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
