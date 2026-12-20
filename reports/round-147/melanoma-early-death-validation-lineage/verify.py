#!/usr/bin/env python3
"""Cold replay from published aggregate text and table values only."""
import json
from fractions import Fraction as F

# Ordered by anatomy, not by reported significance.
# Columns: site, overall with site, no early death with site, all early death
# with site, cancer-specific early death with site, Sichuan printed percentage
# (in 0.1 percentage points).
SITES = [
    ("bone", 536, 295, 241, 225, 297),
    ("brain", 878, 465, 413, 394, 509),
    ("liver", 634, 310, 324, 312, 399),
    ("lung", 1085, 609, 476, 453, 587),
]
# Two publications, printed training and internal-validation cells.
# Each triplet: point AUC, 95% CI low, 95% CI high; units thousandths.
AUC_LI = {
    "train_ACED":(751,726,776), "valid_ACED":(759,722,797),
    "train_CSED":(740,714,765), "valid_CSED":(757,718,780),
}
MEDICINE_ABSTRACT_POINT = {"train_ACED":751,"valid_ACED":759,"train_CSED":740,"valid_CSED":757}
MEDICINE_RESULTS = {
    "train_ACED":(751,726,776), "valid_ACED":(759,722,797),
    "train_CSED":(794,714,765), "valid_CSED":(757,718,780),
}
SEER_GROUP_MEDICINE = {"n":2138,"train":1498,"internal":640,"ACED":811,"CSED":767,"noncancer_early":44,
                       "ACED_no_surgery":691,"ACED_no_chemotherapy":668}
SEER_GROUP_SICHUAN = {"n":2138,"train":1498,"internal":640,"ACED":811,"CSED":767,"noncancer_early":44,
                      "ACED_no_surgery":691,"ACED_no_chemotherapy":668}
SICHUAN_NEW_EXT={"ACED":(750,649,850),"CSED":(741,644,838)}
XINJIANG = json.loads(r"""{"internal":{"ACED":[[715,667,623,691],[776,713,682,730],[753,701,659,724],[711,639,760,571],[775,697,788,646],[690,633,672,612],[750,702,674,717]],"CSED":[[694,614,737,555],[662,654,524,718],[690,598,729,534],[670,655,529,716],[691,645,687,624],[634,514,837,357],[681,674,574,723]]},"external":{"ACED":[[793,705,765,667],[717,659,765,593],[666,636,647,630],[761,659,765,593],[793,705,706,704],[696,591,824,444],[810,727,824,667]],"CSED":[[730,659,750,607],[724,682,750,643],[711,682,750,643],[776,659,813,571],[739,659,688,643],[698,568,813,429],[728,682,813,607]]}}""")
MODELS=("Logistic","Xgboost","KNN","Lightgbm","RF","DT","SVM")


def within_scaled_interval(k,n,printed,precision=1000):
    return (2*printed-1)*n <= 2*precision*k < (2*printed+1)*n


def possible_integer(n,r,precision=1000):
    """Numerators producing r/precision at usual round-half-up."""
    return range(((2*r-1)*n+2*precision-1)//(2*precision),
                 ((2*r+1)*n-1)//(2*precision)+1)


def fmt(q):
    return round(float(q),10)


def twice_wins(pos,neg,r):
    return list(possible_integer(2*pos*neg,r))


def site_metrics():
    out={}
    for site,n,survive,early,ced,print_rate in SITES:
        assert survive+early==n
        p1=F(100*early,811)
        p2=F(100*early,n)
        matches_round=within_scaled_interval(early,811,print_rate)
        matches_truncate=int(p1*10)==print_rate
        out[site]={"all_with_site":n,"no_early_death_with_site":survive,"ACED_with_site":early,
                   "CSED_with_site":ced,"Sichuan_printed_percent":print_rate/10,
                   "100_times_ACED_with_site_over_all_ACED":fmt(p1),
                   "100_times_ACED_with_site_over_all_with_site":fmt(p2),
                   "matches_ACED_composition_ordinary_rounding":matches_round,
                   "matches_ACED_composition_direct_truncation":matches_truncate}
        assert matches_round or matches_truncate
    assert sum(v["matches_ACED_composition_ordinary_rounding"] for v in out.values())==3
    a=sorted(out,key=lambda k:out[k]["Sichuan_printed_percent"],reverse=True)
    b=sorted(out,key=lambda k:out[k]["100_times_ACED_with_site_over_all_with_site"],reverse=True)
    return {"by_site":out,"Sichuan_printed_rank":a,"published_margins_conditional_risk_rank":b}


def li_lineage():
    inside=[row for row,(x,lo,hi) in MEDICINE_RESULTS.items() if not lo<=x<=hi]
    assert inside==["train_CSED"]
    old=sorted(AUC_LI)
    same=sum(MEDICINE_RESULTS[x][0]==AUC_LI[x][0] for x in old)
    endpoints=sum(a==b for x in old for a,b in zip(MEDICINE_RESULTS[x][1:],AUC_LI[x][1:]))
    abs_points=sum(MEDICINE_ABSTRACT_POINT[x]==AUC_LI[x][0] for x in old)
    same_cells=sum(v==SEER_GROUP_SICHUAN[k] for k,v in SEER_GROUP_MEDICINE.items())
    assert (same,endpoints,abs_points,same_cells)==(3,8,4,8)
    ext={k:{"point_low_high":v,"candidate_half_win_numerators":twice_wins(27,78,v[0])}
         for k,v in SICHUAN_NEW_EXT.items()}
    diff=min(ext["ACED"]["candidate_half_win_numerators"])-max(ext["CSED"]["candidate_half_win_numerators"])
    assert diff==34
    return {"SEER_years":[2010,2015],"cohort_total":2138,"train_and_internal_sizes":[1498,640],
            "all_early":[811,767,44],"ACED_no_surgery":691,"ACED_no_chemotherapy":668,
            "medicine_published_SEER_group":SEER_GROUP_MEDICINE,
            "sichuan_published_SEER_group":SEER_GROUP_SICHUAN,
            "matching_sample_outcome_cell_count":same_cells,
            "medicine_abstract_points":MEDICINE_ABSTRACT_POINT,
            "sichuan_abstract_and_results_points_and_intervals":AUC_LI,
            "medicine_results_points_and_intervals":MEDICINE_RESULTS,
            "Medicine_results_equal_points_of_four":same,"same_CI_endpoints_of_eight":endpoints,
            "Medicine_abstract_equal_points_of_four":abs_points,
            "medicine_results_points_outside_own_CI":inside,
            "Sichuan_added_validation":{"n":105,"ACED_pos":27,"CSED_pos":27,
                                        "negative_for_both":78,"AUC":ext,
                                        "minimum_rank_half_win_difference":diff}}


def confusion_matrices(n,row):
    auc,acc,se,sp=row
    hits=[]
    accuracy=set(possible_integer(n,acc))
    if not accuracy:
        return hits
    for p in range(1,n):
        neg=n-p
        for tp in possible_integer(p,se):
            for tn in possible_integer(neg,sp):
                if tp+tn in accuracy:
                    hits.append({"P":p,"N":neg,"TP":tp,"FN":p-tp,"FP":neg-tn,"TN":tn,
                                 "twice_wins_at_printed_AUC":twice_wins(p,neg,auc)})
    return hits


def compare(n,collection):
    return {key:confusion_matrices(n,v) for key,v in zip(MODELS,collection)}


def external_grid(label):
    rows=XINJIANG["external"][label]
    rep42=compare(42,rows)
    rep44=compare(44,rows)
    assert all(not v for v in rep42.values())
    assert all(len(v)==1 and len(v[0]["twice_wins_at_printed_AUC"])==1 for v in rep44.values())
    assert len({v[0]["P"] for v in rep44.values()})==1
    dims=[]
    for n in range(2,106):
        group=compare(n,rows)
        head=next(iter(group.values()))
        ps={x["P"] for x in head}
        for v in group.values():
            ps.intersection_update(x["P"] for x in v)
        if ps:
            dims.append((n,sorted(ps)))
    assert [n for n,_ in dims]==[44,88]
    main=rep44[MODELS[0]][0]
    return {"printed":dict(zip(MODELS,rows)),"matching_matrices_if_n42":rep42,
            "matching_matrices_if_n44":rep44,
            "base_half_win_grid_denominator":2*main["P"]*main["N"],
            "matched_common_n_and_positive_counts_n_le_105":dims}


def maihemuti():
    ext={k:external_grid(k) for k in ("ACED","CSED")}
    result_case=XINJIANG["external"]["CSED"][0].copy()
    result_case[-1]=609
    assert not any(confusion_matrices(n,result_case) for n in range(2,101))
    test={k:compare(467,rows) for k,rows in XINJIANG["internal"].items()}
    assert sum(bool(v) for row in test.values() for v in row.values())==1
    return {"claimed_external":42, "Table2_external_controls":{"age_classes":[2,26,14],
        "sex":[33,9],"marital":[15,27],"surgery":[36,6]},
        "test_n":467,"test_fixed_pool_matches":test,"external":ext,
        "CSED_external_LR_results_text":result_case,
        "CSED_external_LR_table4":XINJIANG["external"]["CSED"][0],
        "CSED_LR_text_three_rates_exact_matches_n_le_100":0,
        "discussion_selected_AUC":[776,717,694,730],
        "discussion_items_at_or_below_0_7":[694]}


out={"Li_bilingual_provenance":li_lineage(),"Li_metastasis_denominators":site_metrics(),
     "Maihemuti_external_lineage_and_metrics":maihemuti()}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
