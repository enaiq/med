"""Reconstruct CLEAR-AD's observed binary/three-zone cells (Python 3, stdlib)."""
import json
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent

def matches(a, b, reported):
    # The closed interval is deliberately inclusive at either half-step.
    t = F(reported) * 10
    assert t.denominator == 1 and b >= 0
    return b > 0 and 2 * abs(1000 * a - b * t.numerator) <= b

def numerators(b, reported):
    t = int(F(reported) * 10)
    lo = max(0, ((2*t-1)*b + 1999)//2000)
    hi = min(b, ((2*t+1)*b)//2000)
    return range(lo, hi+1) if b > 0 else range(0)

def unique(rows):
    assert len(rows) == 1, rows
    return rows[0]

def binary(n, plow, phigh, metrics, *, parent=None):
    se, sp, acc, ppv, npv = metrics
    solutions = []
    for p in range(plow, phigh+1):
        q = n-p
        if q <= 0: continue
        for tp in numerators(p,se):
            for tn in numerators(q,sp):
                fp, fn = q-tn,p-tp
                if parent and not (tp <= parent["TP"] and fp <= parent["FP"] and tn <= parent["TN"] and fn <= parent["FN"]):
                    continue
                if matches(tp+tn,n,acc) and matches(tp,tp+fp,ppv) and matches(tn,tn+fn,npv):
                    solutions.append(dict(P=p,N=q,TP=tp,FP=fp,TN=tn,FN=fn))
    return solutions

def three_zone(p, q, metrics):
    acc, ppv, npv, gray = metrics
    n=p+q
    solutions=[]
    for u in numerators(n,gray):
        classified=n-u
        for good in numerators(classified,acc):
            err=classified-good
            for fn in range(min(err,p)+1):
                fp=err-fn
                if fp > q: continue
                for tp in range(max(0,good+fp-q),min(good,p-fn)+1):
                    tn=good-tp
                    if matches(tp,tp+fp,ppv) and matches(tn,tn+fn,npv):
                        solutions.append(dict(P=p,N=q,TP=tp,FP=fp,TN=tn,FN=fn,
                                              intermediate_pet_positive=p-tp-fn,
                                              intermediate_pet_negative=q-fp-tn))
    return solutions

def rates(d):
    p,q,tp,fp,tn,fn=[d[key] for key in ("P","N","TP","FP","TN","FN")]
    return [(p-fn,p),(tn,q),(tp,p),(q-fp,q)]

def percent(a,b):
    return f"{100*a/b:.6f}"

def compare_band(three, target):
    p,q,fn,fp=(three[k] for k in ("P","N","FN","FP"))
    max_fn,max_fp=(100-target)*p//100,(100-target)*q//100
    return {"low_sensitivity_pct":percent(p-fn,p),"high_specificity_pct":percent(q-fp,q),
            "low_meets_target":fn<=max_fn,"high_meets_target":fp<=max_fp,
            "max_FN_for_minimum":max_fn,"max_FP_for_minimum":max_fp,
            "minimum_additional_gray_if_thresholds_only_widen":max(0,fn-max_fn)+max(0,fp-max_fp)}

def pct_range(values):
    values=[F(x) for x in values]
    return [float(min(values)),float(max(values))]

def verify(fixtures):
    f=fixtures
    c=f["cohort"]
    p,q,ps,qs=[c[k] for k in ("PET_positive","PET_negative","MCI_dementia_PET_positive","MCI_dementia_PET_negative")]
    n,ns=p+q,ps+qs
    out={"cohort":c,"assays":[]}
    binary_fulls={}
    full_targets={}
    scope={cohort:{str(t):[] for t in (90,95)} for cohort in ("all","MCI_dementia")}
    supported=[]
    for item in f["assay_rows"]:
        assay=item["assay"]
        m=item["S5"]["pair_n"]
        full=unique(binary(m,m-q,p,item["S8"]["metrics"]))
        binary_fulls[assay]=full
        symptom=unique([res for ms in range(ns-(n-m),ns+1) for res in
                        binary(ms,max(ms-qs,ps-(n-m)),min(full["P"],ps),
                               item["S11"]["metrics"],parent=full)
                        if full["P"]-res["P"] <= p-ps and full["N"]-res["N"] <= q-qs])
        cu={k:full[k]-symptom[k] for k in full}
        d={"assay":assay,"S8_youden_full":full,"S11_youden_symptom":symptom,
           "youden_unimpaired_remainder":cu,"S12":{},"S13":{}}
        for population,nv in [("all",m),("MCI_dementia",symptom["P"]+symptom["N"])]:
            rows=item["S13"][population]["ordered_90_to_95"]
            gr=[unique(list(numerators(nv,point))) for lo,hi,point in rows]
            assert gr == sorted(gr)
            d["S13"][population]={"available_n":nv,"gray_counts_90_to_95":gr,
                                 "maximum_nominal_target_with_reported_intermediate_no_more_than_20_percent":
                                     max([t for t,(_,_,g) in enumerate(rows,90) if F(g)<=20],default=None)}
            if item["seven_single_marker_assays"]:
                scope[population]["90"].append(rows[0][2])
                scope[population]["95"].append(rows[5][2])
        for target,row in item["S12"].items():
            td=int(target)
            three=unique(three_zone(full["P"],full["N"],row["metrics"]))
            diag=compare_band(three,td)
            out_row={**three,**diag}
            d["S12"][target]=out_row
            full_targets[(assay,target)]=three
            idx=td-90
            allrow=item["S13"]["all"]["ordered_90_to_95"][idx]
            symrow=item["S13"]["MCI_dementia"]["ordered_90_to_95"][idx]
            assert [F(x) for x in allrow[:2]] == [F(x) for x in row["cutoffs"]]
            assert F(allrow[2])==F(row["metrics"][3])
            if F(allrow[0]) == F(symrow[0]):
                # Identical *reported numeric* cutoff, within each assay.
                # If this low cutoff lies below the full-cohort Youden threshold,
                # any known CU true positive at Youden remains non-negative at low.
                extra_cu_max=(cu["FN"] if F(allrow[0]) <= F(item["S8"]["youden"]) else cu["P"])
                min_fn=max(0,three["FN"]-extra_cu_max)
                max_fn=min(three["FN"],symptom["P"])
                bounds=dict(assay=assay,nominal_target=td,published_low_cutoff=allrow[0],
                            symptom_P=symptom["P"],symptom_FN_range=[min_fn,max_fn],
                            sensitivity_pct_range=[percent(symptom["P"]-max_fn,symptom["P"]),
                                                   percent(symptom["P"]-min_fn,symptom["P"])],
                            highest_possible_meets=(symptom["P"]-min_fn)*100>=td*symptom["P"])
                out_row["symptom_same_cutoff_bound"]=bounds
                if item["seven_single_marker_assays"] and min_fn==max_fn and not bounds["highest_possible_meets"]:
                    supported.append(bounds)
        out["assays"].append(d)
    out["S12_totals"]={}
    for target in ("90","95"):
        r=[a["S12"][target] for a in out["assays"]]
        out["S12_totals"][target]={"rows":len(r),
            "low_below":sum(not a["low_meets_target"] for a in r),
            "high_below":sum(not a["high_meets_target"] for a in r),
            "low_sensitivity_pct_range":pct_range([a["low_sensitivity_pct"] for a in r]),
            "high_specificity_pct_range":pct_range([a["high_specificity_pct"] for a in r])}
    out["same_low_cutoff_guaranteed_shortfalls_for_seven_single_markers"]=supported
    out["S13_nominal_gray_point_range_seven_single_markers"]={
        pop:{k:pct_range(v) for k,v in targets.items()} for pop,targets in scope.items()}
    for pop,fk in [("all","article_sec3_4"),("MCI_dementia","guideline_p1087")]:
        for k in ("90","95"):
            match=next(v for name,v in f[fk].items() if "_"+k+"_" in name)
            assert out["S13_nominal_gray_point_range_seven_single_markers"][pop][k]==[float(e) for e in match]
    fixed=[]
    for assay,cutoffs,stat_str in f["table2_fixed"]["rows"]:
        stats=stat_str.split()
        full=binary_fulls[assay]
        cand=three_zone(full["P"],full["N"],stats[:4])
        p,q=full["P"],full["N"]
        ae,be,ce,de=[unique(list(numerators(n,metric))) for n,metric in zip((p,q,p,q),stats[4:8])]
        binary_numbers=dict(P=p,N=q,TP=ce,FP=q-de,TN=be,FN=p-ae,
                            intermediate_pet_positive=ae-ce,intermediate_pet_negative=de-be)
        fixed.append(dict(assay=assay,thresholds=cutoffs,primary_four_metrics_solution_count=len(cand),
                          solutions_matching_all_four_other_operating_metrics=[
                              x for x in cand if all(matches(a,b,s) for (a,b),s in zip(rates(x),stats[4:]))],
                          if_take_published_binary_cutoff_columns=binary_numbers,
                          primary_four_metrics_solutions_matching_upper_cutoff_only=[
                              dict(matrix=x, additional_classified_negative_by_PET={
                                  "PET_positive":x["FN"]-binary_numbers["FN"],
                                  "PET_negative":x["TN"]-binary_numbers["TN"]})
                              for x in cand if all(matches(a,b,s) for (a,b),s in zip(rates(x)[2:],stats[6:]))
                          ]))
    out["Table2_fixed_controls"]=fixed
    fda=f["table2_fixed_fda_reference_counts"]
    fp,fn=fda["incorrect_positive"],fda["incorrect_negative"]
    op=next(x for x in fixed if x["thresholds"]==["0.00370","0.00738"])
    out["FDA_fixed_reference"]={"FDA_table1_low_sensitivity_pct":percent(fda["PET_or_CSF_positive"]-fn,fda["PET_or_CSF_positive"]),
                                 "FDA_table1_high_specificity_pct":percent(fda["PET_or_CSF_negative"]-fp,fda["PET_or_CSF_negative"]),
                                 "CLEAR_AD_PET_only":unique(op["solutions_matching_all_four_other_operating_metrics"])}
    quoter="Quanterix p-tau217"
    item=next(z for z in f["assay_rows"] if z["assay"]==quoter)
    ax=binary_fulls[quoter]
    bx=full_targets[quoter,"90"]
    classified=ax["P"]+ax["N"]-bx["intermediate_pet_positive"]-bx["intermediate_pet_negative"]
    beckman=next(z for z in f["assay_rows"] if z["assay"]=="Beckman p-tau217")
    out["Quanterix_downstream"]={
       "full_single_youden":item["S8"]["youden"],
       "single_manufacturer":f["quoter_manufacturer_threshold"],
       "relative_cutoff_difference_pct":str(float((F(f["quoter_manufacturer_threshold"])/F(item["S8"]["youden"])-1)*100)),
       "Beckman_full_single_youden":beckman["S8"]["youden"],
       "Beckman_single_manufacturer":f["beckman_manufacturer_threshold"],
       "Beckman_relative_cutoff_difference_pct":str(float((1-F(f["beckman_manufacturer_threshold"])/F(beckman["S8"]["youden"]))*100)),
       "published_90_high_cutoff":item["S12"]["90"]["cutoffs"][1],
       "high_cutoff_TP_FP":[bx["TP"],bx["FP"]],
       "youden_TP_FP":[ax["TP"],ax["FP"]],
       "assigned":[classified,ax["P"]+ax["N"]],
       "correct_within_assigned":[bx["TP"]+bx["TN"],classified],
       "correct_out_of_all":[bx["TP"]+bx["TN"],ax["P"]+ax["N"]],
       "errors_among_assigned":[bx["FP"]+bx["FN"],classified],
    }
    return out

if __name__=="__main__":
    f=json.loads((HERE/"cells.json").read_text(encoding="utf8"))
    print(json.dumps(verify(f),ensure_ascii=False,indent=2))
