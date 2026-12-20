#!/usr/bin/env python3
"""Offline comparisons of published aggregate data and abstract arithmetic."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
import math
from pathlib import Path

D = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))

def round1(x):
    return Decimal(str(x)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

def pct1(k, n):
    return (Decimal(100*k) / Decimal(n)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

def exact_percent(k, n):
    return 100 * Fraction(k, n)

def candidates(n, printed):
    # Compare the half-step interval using integer inequalities.
    t = int(round1(printed) * 10)
    return [k for k in range(n+1) if (2*t-1)*n <= 2000*k < (2*t+1)*n]

def rnd(x):
    return round(float(x), 9)

def group(x, lo, hi):
    return "low" if x < lo else "high" if x > hi else "middle"

def main():
    guide = D["china_guideline_2020"]
    ir0, ir5, ir10 = (D["iris_original"][k] for k in ("first_publication_2003","followup_2006","followup_2017"))
    ir = guide["iris"]
    assert D["iris_original"]["randomized"] == [ir["n"]]*2
    assert ir["years"] == ir10["years"]
    assert ir["printed_efs"] == ir10["freedom_from_ap_bc_first_arm"] == ir0["composite_pfs"][0]
    assert ir["printed_pfs"] == ir10["efs"][0]
    assert ir["os"] == ir10["os_first_arm"]
    lo, hi = guide["intro_os10_percent"]
    assert ir["os"] < lo <= hi
    assert ir10["efs_first_arm_ci"][1] < ir["printed_efs"]
    checks = []
    for name,k,n,p,q in ir["point_response_rows"]:
        assert pct1(k,n)==round1(p) and pct1(k,ir["n"])==round1(q)
        checks.append({"stat":name,"count":k,"evaluable_n":n,"evaluable_rate":rnd(exact_percent(k,n)),
                       "itt_n_for_crude_division":ir["n"],"itt_rate":rnd(exact_percent(k,ir["n"]))})
    out = {"iris":{
        "same_printed_92_1":["18-month composite PFS, 2003","10-year freedom from AP/BC, 2017","10-year EFS column, China 2020"],
        "actual_2017_EFS_CI":ir10["efs_first_arm_ci"],
        "percentage_point_label_gap":rnd(ir["printed_efs"]-ir10["efs"][0]),
        "gap_above_EFS_CI_upper_pp":rnd(ir["printed_efs"]-ir10["efs_first_arm_ci"][1]),
        "os_below_prose_lower_bound_pp":rnd(lo-ir["os"]),
        "overlap_prose_range_actual_10y_os_ci":[max(lo,ir10["os_first_arm_ci"][0]),min(hi,ir10["os_first_arm_ci"][1])],
        "progression_count_crude_pct":[rnd(exact_percent(k,ir["n"])) for k in ir10["progression_during_study_treatment"]],
        "timepoint_crude_division_controls":checks}}
    china, glob, e = guide["enestchina"],guide["enestnd"],D["enestasia"]
    printed_pop=china["printed_n"]
    official_pop=e["randomized"]
    assert printed_pop == [glob["n"][i] for i in glob["matched_pair_indices"]]
    assert sum(printed_pop)==565 and sum(official_pop)==267 and sum(e["safety_eha"])==265
    ec=[]
    for stat, prints in china["responses"].items():
        counts=e["eha_counts"][stat]
        for j,(s,k,n,p) in enumerate(zip(prints,counts,official_pop,printed_pop)):
            cd=candidates(n,s)
            cp=candidates(p,s)
            assert cd==[k] and cp==[]
            floor=(int(round1(s)*10)*p)//1000
            ec.append({"endpoint":stat,"arm":j,"printed_pct":s,"randomized_n":n,"original_k":k,
                       "actual_crude_pct":rnd(exact_percent(k,n)),"guide_n":p,"matching_counts_under_guide_n":cp,
                       "bracket_pct_at_guide_n":[rnd(exact_percent(floor,p)),rnd(exact_percent(floor+1,p))],
                       "same_numerator_over_guide_n_pct":rnd(exact_percent(k,p))})
    assert [float(pct1(k,n)) for k,n in zip(e["eha_mmr_at24_counts"],official_pop)]==e["eha_mmr_at24_printed"]
    out["enestchina"]={"guide_total":sum(printed_pop),"randomized_total":sum(official_pop),
                      "guide_excess":sum(printed_pop)-sum(official_pop),"safety_n_eha":e["safety_eha"],
                      "four_cells":ec,"MMR_by24_pp_delta":rnd(exact_percent(91,134)-exact_percent(70,133)),
                      "MMR_at24_pp_delta":rnd(exact_percent(82,134)-exact_percent(65,133))}
    s=D["sokal"]
    lo,hi=s["risk_boundaries"]
    comps=[]
    for x,y in s["abstract_examples"]:
        literal=math.exp(x)+y
        full=math.exp(x+y)
        comps.append({"x":x,"y":y,"literal":rnd(literal),"full_exp":rnd(full),
                     "literal_category":group(literal,lo,hi),"full_exp_category":group(full,lo,hi)})
    assert [c["literal_category"] for c in comps]==["low","middle","middle"]
    assert [c["full_exp_category"] for c in comps]==["middle","high","middle"]
    assert math.log(lo)<lo-1 and math.log(hi)<hi-1
    out["sokal_abstract_math"]={"illustrations":comps,
        "lower_disagreement_y_at_x0":{"range":[rnd(math.log(lo)),rnd(lo-1)],"interval":"[,)"},
        "upper_disagreement_y_at_x0":{"range":[rnd(math.log(hi)),rnd(hi-1)],"interval":"(,]"}}
    c=D["cheng2023"]
    n=c["baseline_n"]
    rows=c["table2"]
    rebuilt=[[float(pct1(k,num)) for k in kk] for _,num,kk,_ in rows]
    orthogonal_differences = [{"month":r[0],"column":j,"k":r[2][j],"n":r[1],"printed":p,
        "recomputed":rebuilt[i][j],"same_under_truncation":int(exact_percent(r[2][j],r[1])*10)/10==p}
        for i,r in enumerate(rows) for j,p in enumerate(r[3]) if rebuilt[i][j]!=p]
    assert orthogonal_differences == [{"month":24,"column":0,"k":160,"n":185,"printed":86.4,
        "recomputed":86.5,"same_under_truncation":True}]
    early_all=[float(pct1(r[2][0],n)) for r in rows[:3]]
    early_evaluable=[v[0] for v in rebuilt[:3]]
    assert early_all==c["prose_early_response_percent"] and early_evaluable==[40.5,56.5,71.8]
    n12=rows[2][1]
    k12=rows[2][2][0]
    pos=c["iris_discussion_positive_controls"]
    assert pos["ccyr18_rounded"]==[int(Decimal(str(x)).quantize(Decimal('1'),rounding=ROUND_HALF_UP)) for x in ir0["complete_cytogenetic_response"]]
    assert pos["ccyr60_best"]==ir5["ccyr_best_cumulative"] and pos["os120"]==ir10["os_first_arm"]
    out["cheng2023"]={"table2_rates_rebuilt":rebuilt,"same_table_cells_checked":sum(len(v) for v in rebuilt),"same_table_cells_matching":sum(len(v) for v in rebuilt)-len(orthogonal_differences),
        "same_table_rounding_exceptions":orthogonal_differences,
        "early_using_baseline_n":early_all,"early_using_visit_evaluable":early_evaluable,
        "one_year_pp_delta":rnd(exact_percent(k12,n12)-exact_percent(k12,n)),
        "one_year_denominator_gap":n-n12,
        "hypothetical_baseline_pct_if_missing_outcome_varies":[rnd(exact_percent(k12,n)),rnd(exact_percent(k12+n-n12,n))]}
    v=D["version_controls"]
    for key in ("n","pfs","os"):
        assert guide["dasision"][key]==v["dasision_original"][key]
    for key in ("mmr_at_6","mmr_at_12"):
        assert v["festnd_final"][key]==v["festnd_china_2024"][key]
    assert guide["festnd"]["mmr_month12_printed"]!=v["festnd_final"]["mmr_at_12"]
    assert guide["festnd"]["n_printed"]==[196,197] and v["festnd_final"]["randomized"]==[196,198]
    assert v["eviq_iris"]["ten_year_efs"]==ir10["efs"][0] and v["eviq_iris"]["ten_year_os"]==ir10["os_first_arm"]
    out["controls"]={"dasision_common_n_pfs_os":6,"festnd_mmr_version_difference_pp":
        [rnd(a-b) for a,b in zip(guide["festnd"]["mmr_month12_printed"],v["festnd_final"]["mmr_at_12"])],
        "eviq_five_year_os_label_difference_pp":v["eviq_iris"]["five_year_os_label"]-ir5["os"]}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()
