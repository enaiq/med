#!/usr/bin/env python3
"""Exact denominator and public endpoint audit. Never prints individual records."""
import argparse
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path
import warnings


def source_check(dir_):
    fixed = {
        "lin.pdf":"7f7e9692611dc38b9a4bf462a8f88d3d96a024e325c93c07ee0a9949e4449b30",
        "zhou.pdf":"37a5c0f5df263b3ae1684e399bdbac41b3664c14a5f9f852ff5d1df4916ad9f8",
        "simpson2024.pdf":"98e0126e5fd56e9ca0a3e6163b970e8da2f4fe7f6ec3ef0f8b14ccfdda601add"
    }
    for name,expect in fixed.items():
        if hashlib.sha256((dir_/name).read_bytes()).hexdigest()!=expect:
            raise ValueError(name+" digest changed")


def parse_clinical(xlsx, src):
    from openpyxl import load_workbook
    warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")
    if hashlib.sha256(xlsx.read_bytes()).hexdigest() != src["simpson"]["source_workbook_hash"]:
        raise ValueError("TCIA v2 local clinical workbook digest changed")
    book = load_workbook(xlsx, read_only=True, data_only=True)
    it = book["TCIA_n=197"].iter_rows(values_only=True)
    heads = next(it)
    allowed = """vital_status progression_or_recurrence progression_or_recurrence_liveronly
    vital_status_liver_DFS vital_status_DFS overall_survival_months months_to_DFS_progression
    months_to_liver_DFS_progression sex age chemo_before_liver_resection major_comorbidity
    body_mass_index node_positive_primary synchronous_crlm multiple_metastases clinrisk_stratified
    carcinoembryonic_antigen max_tumor_size bilobar_disease preoperative_pve NASH_yesno""".split()
    co = [(k, heads.index(k)) for k in allowed]
    rows = [{k:r[i] for k,i in co} for r in it]
    book.close()
    assert len(rows)==197
    d, any_rec, hep = "vital_status", "progression_or_recurrence", "progression_or_recurrence_liveronly"
    hc, ac = "vital_status_liver_DFS","vital_status_DFS"
    ost, at, ht = "overall_survival_months","months_to_DFS_progression","months_to_liver_DFS_progression"
    for r in rows:
        assert all(r[k] in (0,1) for k in (d,any_rec,hep,hc,ac))
        assert r[hc]==(r[d] or r[hep]) and r[ac]==(r[d] or r[any_rec])
        assert r[hep]<=r[any_rec]

    def view(r):
        b,c,s = r["body_mass_index"],r["carcinoembryonic_antigen"],r["clinrisk_stratified"]
        return [1, r["sex"]==1, r["age"]>=60, b<24, 24<=b<=28, b>28, r["major_comorbidity"]==1,
                r["node_positive_primary"]==1, r["synchronous_crlm"]==1,
                r["multiple_metastases"]==1, s==1, s==0, s==-999, c!=-999 and c<5,
                c!=-999 and c>=5, c==-999, r["max_tumor_size"]>=5, r["bilobar_disease"]==1,
                r["chemo_before_liver_resection"]==1,r["preoperative_pve"]==1,r["NASH_yesno"]==1]

    def marginal(rr):
        return list(map(sum,zip(*(view(r) for r in rr))))

    exp_all, exp_early = src["lin"]["table1_all"],src["lin"]["table1_early"]
    def hits(rr,exp):
        return sum(x==y for x,y in zip(marginal(rr),exp))

    pure = [r for r in rows if r[hep] and r[ht]<=12]
    loose = [r for r in rows if r[hep] and r[ht]<13]
    cm = [r for r in rows if r[hc] and r[ht]<=12]
    matches = [rr for j in range(len(cm))
               if (rr:=cm[:j]+cm[j+1:]) and marginal(rr)==exp_early]
    assert len(matches)==1
    match = matches[0]
    def hep_death(rr):
        return sum(r[d]==1 and r[hep]==0 for r in rr)

    return dict(
         n=len(rows), all_column_matches=hits(rows,exp_all), actual_death=sum(r[d]for r in rows),
         actual_any_recurrence=sum(r[any_rec]for r in rows),actual_liver_recurrence=sum(r[hep]for r in rows),
         actual_any_recurrence_but_liver_flag_0=sum(r[any_rec] and not r[hep] for r in rows),
         dfs_composite_any_or_death=sum(r[ac]for r in rows),hepatic_dfs_composite_liver_or_death=sum(r[hc]for r in rows),
         death_without_liver_flag=hep_death(rows),strict_liver_n_le12_months=len(pure),
         strict_liver_n_lt12_months=sum(r[hep] and r[ht]<12 for r in rows),
         strict_liver_n_le12_low_bmi=marginal(pure)[3],marginal_matches_strict_liver_le12=hits(pure,exp_early),
         widened_liver_n_lt13_months=len(loose),marginal_matches_widened_liver_lt13=hits(loose,exp_early),
         any_recurrence_only_le12_months=sum(r[any_rec] and r[at]<=12 for r in rows),
         dfs_composite_any_or_death_le12_months=sum(r[ac] and r[at]<=12 for r in rows),
         hepatic_composite_le12_months=len(cm),hepatic_composite_le12_actual_liver=sum(r[hep] for r in cm),
         hepatic_composite_le12_death_no_liver=hep_death(cm),single_reclassification_match_count=len(matches),
         marginal_matches_after_unique_reclassification=hits(match,exp_early),
         marginal_matched_positive_count=len(match),matched_actual_liver=sum(r[hep]for r in match),
         matched_death_no_liver=hep_death(match),
         maximum_months_ceil_os_dfs_hdfs=[math.ceil(max(r[k]for r in rows))for k in (ost,at,ht)]
    )


def closed_count(n, printed, h=F(1,200)):
    p=F(printed)
    # Percentages in these columns are generally printed to two places; 0,
    # 50 and 100 without trailing zeroes are preserved at that precision.
    lo=math.ceil((p-h)*n/100)
    hi=math.floor((p+h)*n/100)
    return range(max(0,lo),min(n,hi)+1)


def matrix(n,p,metrics):
    ac,prec,rec,_=metrics
    out=[]
    for k in closed_count(n,ac,F(1,100)):
        for tp in closed_count(p,rec):
            tn=k-tp
            q=n-p
            if not 0<=tn<=q:continue
            fn,fp=p-tp,q-tn
            if (tp+fp and tp in closed_count(tp+fp,prec)) or (tp+fp==0 and F(prec)==0):
                out.append([tp,fn,fp,tn])
    return out


def evaluate_tables(lin):
    a,b="table2_radiomics_acc_ppv_recall_auc","table3_combined_acc_ppv_recall_auc"
    m={(tbl,algo):row for tbl in [a,b] for algo,row in lin[tbl].items()}
    strict=[n for n in range(1,lin["published_total"]+1) if all(closed_count(n,r[0]) for r in m.values())]
    acc=[n for n in range(1,lin["published_total"]+1) if all(closed_count(n,r[0],F(1,100)) for r in m.values())]
    joint={}
    for n in acc:
        for p in range(1,n):
            sols={str(tbl)+"/"+algo:matrix(n,p,vals) for (tbl,algo),vals in m.items()}
            if all(sols.values()):
                joint[n,p]=sols
    best=min(joint)
    small=joint[best]
    n,p=best
    q=n-p
    n58={k:v for k,v in small.items()}
    auc_support={str(tbl)+"/"+algo:list(iter(closed_count(2*p*q,vals[3]))) for (tbl,algo),vals in m.items()}
    assert len(m)==30
    rf={}
    for tbl in (a,b):
        key=tbl+"/Random Forest"
        z,=n58[key]
        tp,fn,fp,tn=z
        rf[tbl]={
            "printed_polarity_tp_fn_fp_tn":z,"if_recurrence_is_minority_tp_fn_fp_tn":[tn,fp,fn,tp],
            "accuracy":round((tp+tn)/n,10),
            "recurrence_sensitivity":round(tn/q,10),
            "recurrence_precision":round(tn/(tn+fn),10),
            "specificity_for_recurrence":round(tp/p,10),
            "balanced_accuracy_for_recurrence":round((tn/q+tp/p)/2,10)
        }
    return dict(
        common_accuracy_denominator_candidates_at_0_01_pp=acc,
        common_accuracy_denominator_candidates_at_exact_rounding= strict,
        smallest_n_accuracy_last_place_mismatches={
          str(tbl)+"/"+algo:{"printed":vals[0],"correct":n58[str(tbl)+"/"+algo][0][0]+n58[str(tbl)+"/"+algo][0][3]}
          for (tbl,algo),vals in m.items() if not closed_count(n,vals[0])
        },
        joint_n_and_positive_count_candidates=[list(k) for k in joint],
        all_30_smallest_n_matrices=n58,
        all_30_auc_2wins_plus_ties_compatible_at_smallest_n=auc_support,
        matches_with_auc_grid=sum(bool(v)for v in auc_support.values()),
        all_majority_accuracy=round(p/n,10), random_forest=rf,
        n_floor_and_ceiling_under_20pct=[lin["published_total"]//5,math.ceil(lin["published_total"]/5)]
    )


def fig5_bounds_from_pixels(path):
    from PIL import Image
    p=Image.open(path).convert("RGB")
    assert p.size==(1510,1234)
    c={
        "CRS_low": ((0,500),(249,118,110)),
        "CRS_high": ((0,500),(163,166,1)),
        "habitat_C2": ((500,900),(0,191,124)),
        "habitat_C1": ((500,900),(0,176,246))
    }
    out={}
    for label,((x0,x1), target) in c.items():
        yv=[]
        for y in range(p.height):
            if sum(max(abs(a-b)for a,b in zip(p.getpixel((x,y)),target))<=8 for x in range(x0,x1))>50:
                yv.append(y)
        out[label]=[yv[0],yv[-1]]
    return out


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--source-dir",type=Path,help="optional PDF source snapshot directory")
    ap.add_argument("--clinical-xlsx",type=Path,help="optional local official public release (only anonymous totals output)")
    ap.add_argument("--fig5",type=Path,help="optional native summary image from PDF page 8")
    opt=ap.parse_args()
    src=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    if opt.source_dir: source_check(opt.source_dir)
    clinical=src["tcia_v2_frozen_public_aggregates"]
    if opt.clinical_xlsx:
        result=parse_clinical(opt.clinical_xlsx,src)
        if result!=clinical:
            raise ValueError("Aggregate values revised: "+json.dumps({k:[clinical.get(k),v]for k,v in result.items() if clinical.get(k)!=v}))
    z=src["zhou"]
    ext=z["figure5_per_color_solid_y_min_max"]
    if opt.fig5 and fig5_bounds_from_pixels(opt.fig5)!=ext:
        raise ValueError("Figure 5 y bounds changed")
    complete=sum(z["table1_crs_low"])+sum(z["table1_crs_high"])
    total=sum(z["cluster1_cluster2"])
    c1,c2=[l+h for l,h in zip(z["table1_crs_low"],z["table1_crs_high"])]
    # Take center of each transition bracket, then common top/bottom from
    # four color tests. Thick interior rows are insensitive to letters.
    top=min(y[0]for y in ext.values())
    bot=max(y[1]for y in ext.values())
    left=(ext["CRS_low"][1]+ext["CRS_high"][0])/2
    mid=(ext["habitat_C2"][1]+ext["habitat_C1"][0])/2
    print(json.dumps({
        "tcia_v2_public_aggregates":clinical,
        "lin_test_metrics":evaluate_tables(src["lin"]),
        "zhou_summary":{
            "figure5_crs_low_height_fraction":round((left-top)/(bot-top),8),
            "figure5_cluster2_height_fraction":round((mid-top)/(bot-top),8),
            "table1_crs_low_fraction_among_crs_complete":round(sum(z["table1_crs_low"])/complete,8),
            "table1_cluster2_fraction_among_crs_complete":round(c2/complete,8),
            "table1_cluster2_fraction_in_full_cohort":round(z["cluster1_cluster2"][1]/total,8),
            "table1_complete_crs_cluster1_cluster2":[c1,c2],
            "table1_crs_complete_and_missing":[complete,total-complete],
            "table1_actual_liver_flag_total":sum(z["table1_liver_recurrences"]),
            "figure3_printed_axis_labels":z["figure3_axis_label"]
        }},ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
