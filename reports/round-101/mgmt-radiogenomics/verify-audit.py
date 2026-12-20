#!/usr/bin/env python3
"""Recompute aggregate public-release and published-article checks. No identifier output."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import permutations, product
from math import comb
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact, ttest_ind_from_stats

D, F = Decimal, Fraction
HERE = Path(__file__).resolve().parent
J = json.loads((HERE / "source-values.json").read_text())
ROLES = ("Training", "Validation")
GBM_WHO21 = "Glioblastoma, IDH-wildtype"


def rates(num, den, scale=1):
    return D(num) * scale / den if den else None


def hit(rate, printed):
    return rate is not None and rate.quantize(D(printed), rounding=ROUND_HALF_UP) == D(printed)


def nc(n, txt, scale=100):
    return [i for i in range(n + 1) if hit(rates(i, n, scale), txt)]


def file_rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        assert set(fields).issubset(reader.fieldnames)
        return [{k: r[k] for k in fields} for r in reader]


def archive_audit(path):
    header = ("Data Collection (as on TCIA+additional)", "Site ID", "PatientID on TCIA Radiology Portal",
              "Study date (m/d/yyyy) per PatientID", "BraTS2021 ID", "Segmentation (Task 1) Cohort",
              "MGMT (Task 2) Cohort", "MGMT value")
    book = load_workbook(path / "brats-2021-mapping.xlsx", read_only=True, data_only=True)
    try:
        it = book["TCIA"].values
        assert tuple(next(it)) == header
        data = [(a, c, e, f, g, h) for a, b, c, d, e, f, g, h in it]
    finally:
        book.close()
    uf = ("ID", "Final pathologic diagnosis (WHO 2021)", "WHO CNS Grade", "MGMT status", "MGMT index",
          "BraTS21 ID", "BraTS21 MGMT Cohort", "BraTS21 Segmentation Cohort")
    historic = file_rows(path / "ucsf-v2.csv", uf)
    latest = file_rows(path / "ucsf-v5.csv", uf)
    by_bra = {x["BraTS21 ID"]: x for x in historic if x["BraTS21 ID"]}
    by_id = {int(x["ID"].rsplit("-", 1)[1]): x for x in historic}
    pat_dedup = {x["ID"] for x in latest if "_FU" not in x["ID"]}
    assert len(by_id) == len(historic) == len(latest) == 501 and len(pat_dedup) == 495
    correction = []
    for x, y in zip(historic, latest):
        a, b = x["ID"], y["ID"]
        if a == b:
            continue
        match = re.fullmatch(r"UCSF-PDGM-(\d+)_FU\d+d", b)
        assert match, "replacement ID format changed"
        k1, k2 = int(a.rsplit("-", 1)[1]), int(match.group(1))
        # Independently verify chemistry and role fields against the same historical row.
        assert all((x[k] or "unknown") == (y[k] or "unknown") for k in uf if k != "ID")
        assert k1 != k2 and k2 in by_id
        correction.append((k1, k2))
    assert len(correction) == 6
    duplicate_roles = Counter()
    for k1, k2 in correction:
        roles = sorted(by_id[k]["BraTS21 MGMT Cohort"] or "unassigned" for k in (k1, k2))
        duplicate_roles["|".join(roles)] += 1
    a_derived, cnts, statuses = {}, {}, Counter()
    cv_same_key = 0
    for g in ROLES:
        subset = [r for r in data if r[4] == g]
        assert len({r[2] for r in subset}) == len(subset)
        q = Counter()
        for src, orig_id, brats, seg_role, mg_role, label in subset:
            if src == "UCSF-PDGM":
                primary = by_bra[brats]
                assert by_id[int(orig_id)] == primary
                assert primary["BraTS21 MGMT Cohort"] == g
                cv_same_key += 1
                lab = primary["MGMT status"]
                idx = primary["MGMT index"]
                assert lab in ("positive", "negative")
                a_derived[brats] = int(lab == "positive")
                q[(label, lab, idx)] += 1
            statuses[(g, seg_role or "unassigned")] += 1
        cnts[g] = {
            "n": len(subset), "brats_methylated": sum(r[5] for r in subset),
            "ucsf_n": sum(q.values()), "ucsf_brats_methylated": sum(y*n for (y,lab,idx),n in q.items()),
            "ucsf_clinical_positive": sum(n for (y,lab,idx),n in q.items() if lab == "positive"),
            "ucsf_index1_clinical_positive_brats0": q[(0,"positive","1")],
            "ucsf_index_numeric_n": sum(n for (y,lab,idx),n in q.items() if idx.isdigit()),
            "ucsf_index_rule_mismatches": {str(k):sum(n for (y, lab, idx), n in q.items()
                                               if idx.isdigit() and (int(idx) >= k) != y)
                                         for k in range(1, 18)},
            "ucsf_binary_label_disagreement": sum(n for (y,lab,idx),n in q.items()
                                                   if y != (lab == "positive")),
        }
    assert set(k for k,r in by_id.items() if r["BraTS21 MGMT Cohort"]=="Training").isdisjoint(
           k for k,r in by_id.items() if r["BraTS21 MGMT Cohort"]=="Validation")
    by_group = {}
    train_val = duplicate_roles.get("Training|Validation",0)
    for g in ROLES:
        by_group[g] = cnts[g]["ucsf_n"] - duplicate_roles.get(f"{g}|{g}",0)
    raw_cohorts = {"V2_all_rows": historic, "V5_baseline_keys": [x for x in latest if x["ID"] in pat_dedup]}
    diagnosis = {}
    for stage, xs in raw_cohorts.items():
        diagnosis[stage] = {}
        for rule, keep in [
            ("WHO2021_GBM", lambda x: x["Final pathologic diagnosis (WHO 2021)"] == GBM_WHO21),
            ("all_WHO4", lambda x: x["WHO CNS Grade"] == "4"),
        ]:
            z = Counter(x["MGMT status"] or "unknown" for x in xs if keep(x))
            diagnosis[stage][rule] = {"imaging_rows_or_baseline_people": sum(z.values()),
                 "stated_labels": dict(z), "binary": z["positive"]+z["negative"],
                 "jiao_373_minimum_beyond_binary": max(0,J["jiao_2023"]["ucsf_published_count"]-z["positive"]-z["negative"])}
    up = {r["ID"]:r for r in file_rows(path/"upenn-v21.csv", ("ID","Time_since_baseline_preop","MGMT"))}
    ua = {r["ID"]:r for r in file_rows(path/"upenn-avail.csv", ("ID","Structural imaging","DTI imaging"))}
    up_labels = Counter()
    for key,x in up.items():
        if x["Time_since_baseline_preop"] == "0" and ua[key]["DTI imaging"]=="available" and ua[key]["Structural imaging"]=="available":
            up_labels[x["MGMT"]] += 1
    up_compare = Counter()
    for nm, oid, _brats, _seg, g, y in data:
        if nm=="UPENN-GBM" and g in ROLES:
            up_compare[f"{g}|{y}|{up[oid]['MGMT']}"] += 1
    return {
        "cohort_marginal": cnts,
        "archive_roles": {f"{a}|{b}":n for (a,b),n in statuses.items()},
        "dual_key_same_eligible_ucsf": cv_same_key,
        "corrected_ucsf_pair_roles": dict(duplicate_roles),
        "known_patient_count_by_challenge_role_ucsf": by_group,
        "known_corrected_pairs_crossing_roles": train_val,
        "ucsf_diagnosis_thresholds": diagnosis,
        "upenn_v21_baseline_structure_dti_labels": dict(up_labels),
        "upenn_comparable_labels": dict(up_compare),
        "source_only_baseline": {f"{merge}|{new}": site_model(data,a_derived,merge,new)
                                  for merge,new in product((False,True),(False,True))},
    }


def site_model(data, alt, merge, recode):
    tabs = {g:Counter() for g in ROLES}
    for s, _, key, _, g, y in data:
        if g in ROLES:
            if merge and s=="UPENN-GBM_Additional":
                s="UPENN-GBM"
            value=alt.get(key,y) if recode else y
            tabs[g][s,int(value)] += 1
    test = tabs["Validation"]
    groups = {src for src,_y in test}
    p = {s: F(tabs["Training"][s,1],sum(tabs["Training"][s,k] for k in (0,1))) for s in groups}
    n_pos,n_neg = [sum(test[i,k] for i in groups) for k in (1,0)]
    u2 = sum(test[i,1]*test[j,0]*(2 if p[i]>p[j] else 1 if p[i]==p[j] else 0)
             for i,j in product(groups,repeat=2))
    # Exact one-sided conditional null: exchange labels among fixed test scores, holding count of positives.
    size_by_p = Counter()
    pos_by_p = Counter()
    for s in groups:
        size_by_p[p[s]] += test[s,0]+test[s,1]
        pos_by_p[p[s]] += test[s,1]
    completed, observed = 0, 0
    ways = {(0,0):1}
    for score, size in sorted(size_by_p.items()):
        double_midrank = 2*completed+size+1
        observed += double_midrank*pos_by_p[score]
        completed+=size
        nxt = defaultdict(int)
        for (num,r),nm in ways.items():
            for t in range(min(size,n_pos-num)+1):
                nxt[num+t,r+t*double_midrank] += nm * comb(size,t)
        ways = nxt
    tail = sum(v for (n,score),v in ways.items() if n==n_pos and score>=observed)
    assert sum(v for (n,_),v in ways.items() if n==n_pos)==comb(n_pos+n_neg,n_pos)
    assert observed-n_pos*(n_pos+1)==u2
    return {
        "n_validation_positive_negative":[n_pos,n_neg],
        "auc": round(float(F(u2, 2*n_pos*n_neg)),10), "auc_exact":str(F(u2,2*n_pos*n_neg)),
        "one_sided_conditional_label_exchange_p": round(tail/comb(n_pos+n_neg,n_pos),10),
        "sources": {s: {"training_positive": tabs["Training"][s,1], "training_negative": tabs["Training"][s,0],
                        "validation_positive":test[s,1],"validation_negative":test[s,0]}
                    for s in sorted(groups)},
    }


def jiao_audit():
    j = J["jiao_2023"]
    section = {}
    for role, group in j["table3"].items():
        p,n = j["cohorts"][role]
        results = {}
        for name, strings in zip(j["table3_languages"],group):
            a,s,t = [D(i) for i in strings]
            expect = (p*s+n*t)/(p+n)
            q = [[x,y] for x,y in product(nc(p,strings[1]),nc(n,strings[2])) if hit(rates(x+y,p+n,100),strings[0])]
            results[name] = {"implied_accuracy": f"{expect:.6f}",
                             "reported_minus_implied_accuracy": f"{a-expect:.6f}",
                             "below_both_regardless_of_class_fraction": a+D(".05")<min(s,t)-D(".05"),
                             "table1_class_integer_matrices":q}
        t=j["table1"][role]; table=t["male_female"]
        chi = chi2_contingency(table,correction=False)
        (m1,s1),(m2,s2) = t["age_means_sds"]
        def ages(me1,me2,ss1,ss2):
            return float(ttest_ind_from_stats(me1,ss1,p,me2,ss2,n,equal_var=True).pvalue)
        bounds=[ages(m1+i*.05,m2+j*.05,s1+k*.05,s2+l*.05) for i,j,k,l in product((-1,1),repeat=4)]
        section[role]={"table3":results,"table1_sex_pearson_chi2":round(float(chi.statistic),9),
                        "table1_sex_pearson_p":round(float(chi.pvalue),9),
                        "table1_sex_fisher_p":round(float(fisher_exact(table).pvalue),9),
                        "table1_age_p_pooled_t":round(ages(m1,m2,s1,s2),9),
                        "table1_age_p_with_print_rounding": [round(min(bounds),9),round(max(bounds),9)]}
    for order in permutations(range(3)):
        count=0
        for role,group in j["table3"].items():
            p,n=j["cohorts"][role]
            for r in group:
                a,s,t=[D(r[z]) for z in order]
                count+=abs(a-(p*s+n*t)/(p+n))<=D(".1")
        section.setdefault("column_order_compatible_rows",{})["".join(map(str,order))]=count
    return section


def roc_raster(path):
    a=np.asarray(Image.open(path/"jiao-F003.png").convert("RGB"),dtype="int16")
    assert a.shape==(895,1102,3)
    def pick(z,c):
        r,g,b=z.T
        return (r-b>25)&(r-g>25) if c=="red" else (b-r>20)&(g-r>12)
    x0,x1,y0,y1=167,1049,781,27
    result={}
    for role,clr,fpr in (("train","red",.247),("test","blue",.246)):
        points=[]
        for x in range(x0+1,x1):
            ys=np.flatnonzero(pick(a[y1-4:679,x],clr))+y1-4
            if len(ys):
                points.append(((x-x0)/(x1-x0),min(1,max(0,(y0-float(np.median(ys)))/(y0-y1)))))
        area=np.trapezoid([0]+[v for _,v in points]+[1],x=[0]+[u for u,_ in points]+[1])
        bounds=[]
        for margin in (2,4,6,10):
            span=[]
            for ox,ex,oy,ey in product((x0-margin,x0+margin),(x1-margin,x1+margin),
                                              (y0-margin,y0+margin),(y1-margin,y1+margin)):
                for f in (fpr-.0005,fpr,fpr+.0005):
                    x=int(round(ox+f*(ex-ox)))
                    for q in range(x-2,x+3):
                        # Narrow x strip in the figure panel; exclude legend (y > 670).
                        ys=np.flatnonzero(pick(a[25:679,q],clr))+25
                        span.extend(float((oy-y)/(oy-ey)) for y in ys)
            bounds.append({"axes_plus_minus_px":margin,"min":round(min(span),6),"max":round(max(span),6)})
        result[role]={"fpr_center_from_table3":fpr,
                      "digitized_auc":round(float(area),9),"colored_x_columns":len(points),
                      "raster_tpr_range":bounds}
    return result


def controls():
    l=J["lu_2025"]
    totalp,totaln=l["total_cohort"]
    nt,nv=l["train_test_n"]
    poss=[]
    for vp in range(1,nv):
        vn=nv-vp
        tp,tn=totalp-vp,totaln-vn
        assert tp+tn==nt
        ncs={}
        for name,p,n in (("train",tp,tn),("test",vp,vn)):
            ncs[name]=[[nc(p,s),nc(n,t)] for s,t in l["table3"][name]]
        if all(a and b for g in ncs.values() for a,b in g):
            poss.append({"train_truth":[tp,tn],"test_truth":[vp,vn],"tp_tn_candidates":ncs})
    ss=J["sha_2023"]
    p,n=ss["external_truth"]; s,t,pv,f=ss["external_sens_spec_ppv_f1"]
    out=[]
    for tp,tn in product(nc(p,s,1),nc(n,t,1)):
        fn,fp=p-tp,n-tn
        if hit(rates(tp,tp+fp),pv) and hit(rates(2*tp,2*tp+fp+fn),f):
            out.append({"tp_fn_tn_fp":[tp,fn,tn,fp],"accuracy":round((tp+tn)/(p+n),12)})
    gap = {}
    for g, coeff in ss["figure9_log_odds_coefficients"].items():
        gap[g] = str(sum(D(a)*D(b) for a,b in zip(coeff,ss["synthetic_profile_differences"])))
    return {"lu_2025_divisions":poss,
            "sha_2023_synthetic_logit_difference":gap,
            "sha_2023_external_compatible":out,
            "sha_2023_external_accuracy_wrong_numerator_candidates":nc(p+n,ss["external_accuracy_printed"],1)}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--cache",type=Path,required=True,help="official local inputs, see sources.md")
    arg=ap.parse_args()
    for f,h in J["input_sha256"].items():
        if hashlib.sha256((arg.cache/f).read_bytes()).hexdigest()!=h:
            raise ValueError(f"input mismatch: {f}")
    output={"archive":archive_audit(arg.cache),"jiao_2023":jiao_audit(),
            "jiao_figure3_raster":roc_raster(arg.cache),"controls":controls(),
            "sha_prior_exact_auc_pair_match":J["sha_2022"]["figure4_auc"]==J["jiao_2023"]["enhancing_auc_abstract_english"]}
    print(json.dumps(output,sort_keys=True,indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
