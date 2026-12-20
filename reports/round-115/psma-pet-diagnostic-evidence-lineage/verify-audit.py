#!/usr/bin/env python3
"""Offline check from public table margins and study-level aggregates."""
import itertools
import json
import math
from pathlib import Path

DATA=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def rnd(a):
    return round(a,9)
def pct(k,n):
    return rnd(100*k/n)
def classify(r,b):
    return dict(MRI3=r>=3,MRI4=r>=4,MRI5=r>=5,PET=b,
        Model1=r>=4 or (r==3 and b),
        Model2=r==5 or (r in (3,4) and b),
        Model3=r==5 or (r==4 and b),
        Model4=r>=4 and b)
def closed_percent(n,d,v):
    return abs(100*n/d-v) <= .5
def fisher(a,n,b,m):
    k=a+b
    def w(x):
        return math.comb(n,x)*math.comb(m,k-x)
    q=w(a)
    return sum(w(x) for x in range(max(0,k-m),min(n,k)+1) if w(x)<=q)/math.comb(n+m,k)
def mcnemar(pos,neg):
    n=pos+neg
    return min(1,2*sum(math.comb(n,i) for i in range(min(pos,neg)+1))/2**n)
def stats(tp,tn,fn,fp):
    sen=tp/(tp+fn)
    spe=tn/(tn+fp)
    return dict(TP=tp,TN=tn,FN=fn,FP=fp,total=tp+tn+fn+fp,
        accuracy_percent=pct(tp+tn,tp+tn+fn+fp),sensitivity_percent=rnd(100*sen),specificity_percent=rnd(100*spe),
        PPV_percent=pct(tp,tp+fp),NPV_percent=pct(tn,tn+fn),AUC_binary=rnd((sen+spe)/2),youden=rnd(sen+spe-1))
def any_metric_printed(tp,tn,pos,neg,sens,spec):
    return closed_percent(tp,pos,sens) and closed_percent(tn,neg,spec)

def solve_meng(d):
    rads=d["pi_rads_levels"]
    a_pos=d["table1_cs_by_level"]; a_neg=d["table1_non_cs_by_level"]
    target=d["table2"]
    # Rather than guessing landmarks or individuals, solve integer cross-tab cells.
    rules={(r,b):classify(r,b) for r in rads for b in (0,1)}
    solutions={}
    fitted_counts={}
    for y,n in ((1,a_pos),(0,a_neg)):
        side="TP" if y==1 else "TN"
        pet_n=target["PET"]["TP"] if y==1 else sum(n)-target["PET"]["TN"]
        poss=[]
        for t in itertools.product(*(range(k+1) for k in n)):
            if sum(t)!=pet_n:
                continue
            ok=True
            for name,summary in target.items():
                a=sum((t[i] if rules[r,1][name]==bool(y) else 0)+
                    (n[i]-t[i] if rules[r,0][name]==bool(y) else 0) for i,r in enumerate(rads))
                if a!=summary[side]:
                    ok=False
                    break
            if ok:
                poss.append(t)
        assert len(poss)==1
        solutions[y]=len(poss)
        fitted_counts[y]=poss[0]
    # All computations preserve aggregated multiplicities. Only grouped outputs leave the script.
    cells=[(r,y,b,(fitted_counts[y][i] if b else n[i]-fitted_counts[y][i]))
        for y,n in ((1,a_pos),(0,a_neg)) for i,r in enumerate(rads) for b in (0,1)]
    def one(name,sub):
        u={(y,b):0 for y in (0,1) for b in (0,1)}
        for r,y,k,n in cells:
            if r in sub:
                u[y,rules[r,k][name]]+=n
        return stats(u[1,1],u[0,0],u[1,0],u[0,1])
    def paired(a,b,sub):
        def correctness(r,y,k,key):
            return rules[r,k][key] == bool(y)
        m={1:[0,0,0],0:[0,0,0]}
        win={r:[0,0] for r in rads}
        flips=[0,0]
        for r,y,k,n in cells:
            if r not in sub: continue
            change=int(correctness(r,y,k,a))-int(correctness(r,y,k,b))
            m[y][0]+=n
            m[y][1]+=n*change
            m[y][2]+=n*change*change
            if change:
                j=int(change<0)
                flips[j]+=n
                win[r][j]+=n
        # Difference of paired DeLong placements for binary scores equals half the correctness difference
        # in each disease group after subtracting a common opposite-group constant.
        d_auc=.5*sum(s/n for n,s,q in m.values())
        var=.25*sum(max(0,(q-s*s/n)/(n*(n-1))) for n,s,q in m.values())
        z=d_auc/math.sqrt(var) if var>0 else None
        return dict(corrected_then_new_errors=flips,nonzero_contrast_only_rads5=bool(sum(win[5])) and all(sum(v)==0 for r,v in win.items() if r!=5),
            delong_midrank_delta_AUC=rnd(d_auc),delong_z=rnd(z) if z is not None else None,
            delong_normal_p=rnd(math.erfc(abs(z)/math.sqrt(2))) if z is not None else None,
            exact_mcnemar_p=rnd(mcnemar(*flips)))
    full={k:one(k,rads) for k in target}
    for k,z in full.items():
        p=target[k]
        assert z['TP']==p['TP'] and z['TN']==p['TN']
        assert z['TP']+z['TN']==p['correct']
        assert round(z['AUC_binary'],3)==p['AUC']
    sub=d["consensus_rads_band"]
    band={k:one(k,sub) for k in ("MRI4","PET","Model2")}
    assert band["PET"]==band["Model2"]
    keys=("MRI4","PET","Model1","Model3","Model4")
    pairs={k:paired("Model2",k,rads) for k in keys}
    zlo=min(z["delong_z"] for z in pairs.values())
    zhi=max(z["delong_z"] for z in pairs.values())
    assert [round(zlo,2),round(zhi,2)]==d["printed_delong_z_range"]
    return dict(total_n=sum(a_pos)+sum(a_neg), integer_solutions_count={"cs":solutions[1],"non_cs":solutions[0]},
        results_full=full,results_rads_3_4=band,
        whole_cohort_paired_Model2_comparisons=pairs,
        band_paired_Model2_vs_PET=paired("Model2","PET",sub),
        band_paired_Model2_vs_MRI4=paired("Model2","MRI4",sub),
        subgroup_vs_full_accuracies_difference_pp=rnd(band["Model2"]["accuracy_percent"]-full["Model2"]["accuracy_percent"]),
        global_binary_metric_youden_mri3_printed_vs_recomputed=[target["MRI3"]["Youden"],full["MRI3"]["youden"]])

def primary(d):
    n=d["evaluable"]; p=d["cs"]; q=n-p
    neg=d["combined_negative"]; fn=d["combined_missed_cs"]
    row={}
    for nm in ("mri","pet"):
        k=d[nm+"_positive"]
        sols=[(tp,tp-k+q) for tp in range(p+1) if 0<=tp-k+q<=q and
            any_metric_printed(tp,tp-k+q,p,q,d[nm+"_sen_pct"],d[nm+"_spe_pct"])]
        assert len(sols)==1
        tp,tn=sols[0]
        row[nm]=stats(tp,tn,p-tp,q-tn)
    row["combined"]=stats(p-fn,neg-fn,fn,q-(neg-fn))
    assert row["combined"]["TP"]+row["combined"]["FP"]==d["combined_positive"]
    return dict(evaluable_suspected=n,combined_negative_count=neg,combined_true_cs_in_negative=fn,
       combined_negative_pct=pct(neg,n),
       missed_cs_pct={"in_combined_negative":pct(fn,neg),"in_all_reference_positive":pct(fn,p),"in_entire_evaluable_cohort":pct(fn,n)},
       within_negative_divided_by_total_rate=rnd(n/neg),binary_performance=row)

def prive(d):
    n=d["rads3_lesions"]; k=d["correct"]
    candidates=[]
    for tp in range(k+1):
        tn=k-tp
        for fp in range(n-k+1):
            fn=n-k-fp
            if tp+fp and tn+fn and closed_percent(tp,tp+fp,d["ppv_pct"]) and closed_percent(tn,tn+fn,d["npv_pct"]):
                candidates.append([tp,tn,fn,fp])
    assert len(candidates)==1
    return dict(lesion_count=n,printed_accuracy_reproduced_pct=pct(k,n),compatible_matrices_count=len(candidates))

o=DATA["oriole"];l=DATA["locate"];p=DATA["propsma_2020"];s=DATA["sonni"]
m=DATA["meissner_2022"];c=DATA["chow_2023"]
assert l["any_management_change"]==l["omission_of_preplanned_srt"]+l["target_modification"]
assert m["selected_double_positive_surgery"]==m["postoperative_cs"]
p2=DATA["primary2_2026"]
a,b=p2["cs_TEST"]/p2["randomized_TEST"],p2["cs_control"]/p2["randomized_control"]
se=math.sqrt(a*(1-a)/p2["randomized_TEST"]+b*(1-b)/p2["randomized_control"])
out=dict(
    primary2_design_positive_control=dict(TEST_pct=rnd(100*a),control_pct=rnd(100*b),
         risk_difference_pp=rnd(100*(a-b)),wald95_risk_difference_pp=[rnd(100*(a-b+d*1.96*se)) for d in (-1,1)],
         TEST_avoided_biopsy_pct=pct(p2["test_avoided_biopsy"],p2["randomized_TEST"])),
    meng_2024=solve_meng(DATA["meng_2024"]),
    primary_2021=primary(DATA["primary_2021"]),
    prive_control=prive(DATA["prive_2024"]),
    meissner_selected_sample={"postoperative_positive_confirmation_percent":100,
        "clopper_pearson_lower_95_ci_for_25_of_25_percent":rnd(100*.025**(1/m["selected_double_positive_surgery"]))},
    chow_source_consensus_exact_numeric_pairs=sum(x==y for x,y in zip(c["source_abstract_pairs"],c["consensus_pairs"])),
    propsma={"composite_delta_pp":p["combined_delta_pct"],"pelvic_delta_pp":p["pelvic_delta_pct"],
        "distant_delta_pp_as_published":p["distant_delta_pct"],"pelvic_versus_consensus_delta_pp":p["pelvic_delta_pct"]-p["consensus_pelvic_delta_pct"]},
    locate={k+"_percent":pct(l[k],l["salvage_radiotherapy_subgroup"]) for k in ("scan_avid","any_management_change","omission_of_preplanned_srt","target_modification")},
    sonni={"partial_contour_coverage_among_127_percent":pct(s["partial_coverage"],s["selected_prostate_bed_for_contouring_review"]),
           "no_contour_coverage_among_127_percent":pct(s["no_coverage"],s["selected_prostate_bed_for_contouring_review"])},
    oriole={"protocol_min_ng_ml":o["protocol_psa_ng_per_ml"],
             "trial_printed_min_converted_ng_ml":rnd(o["published_psa_ng_per_dl"]/100),
             "protocol_to_printed_unit_threshold_ratio":rnd(o["protocol_psa_ng_per_ml"]/(o["published_psa_ng_per_dl"]/100)),
             "fisher_randomized_six_month_progression":rnd(fisher(o["sabr_primary_events"],o["randomized_SABR_total"],
                                                                   o["observation_primary_events"],o["randomized_observation_total"])),
             "fisher_exploratory_within_sabr_new_lesions":rnd(fisher(o["new_lesions_after_sabr_all_covered"],o["sabr_evaluable_all_detected_lesions_covered"],
                                                                   o["new_lesions_after_sabr_any_uncovered"],o["sabr_evaluable_any_uncovered"]))}
)
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
