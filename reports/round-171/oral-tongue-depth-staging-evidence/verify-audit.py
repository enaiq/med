#!/usr/bin/env python3
"""Recompute public aggregate staging and diagnostic table checks, offline."""
import json
from math import sqrt
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def round_hits(n, p10):
    # p10 holds a printed one-decimal percentage in tenths of one percentage point.
    return [x for x in range(n + 1) if (2*p10-1)*n <= 2000*x < (2*p10+1)*n]

def r(x):
    return round(x, 10)

def pct(k, n):
    return r(100*k/n)

def binary(n, se, sp, pos=None, accuracy=None):
    ans = []
    for p in range(1, n):
        if pos is not None and p != pos:
            continue
        neg = n-p
        for tp in round_hits(p, se):
            for tn in round_hits(neg, sp):
                if accuracy is None or tp+tn in round_hits(n, accuracy):
                    ans.append(dict(tp=tp, fp=neg-tn, tn=tn, fn=p-tp, accuracy_pct=pct(tp+tn,n)))
    return ans

li, tang, zhu, si = (data[k] for k in ["li_2021","tang_2022","zhu_2022","si_2023"])
n = li["n"]
old, new = li["old_counts"], li["new_counts"]
flow12, flow23 = li["discussed_adjacent_flows"]
known_only = [old[0]-flow12, old[1]+flow12-flow23, old[2]+flow23, old[3]]
# Net surplus, after the two listed transitions. Additional shifts reduce a surplus
# by at most one each. If both stated flows are exactly five, the old T2 residue
# cannot move directly into new T3, forcing distinct T2 outflow and T3 inflow.
gap = [a-b for a,b in zip(known_only,new)]
residual = [old[0]-flow12, old[1]-flow23, old[2], old[3]]
demands = [new[0],new[1]-flow12,new[2]-flow23,new[3]]
forced_extra_out_t2 = max(0,residual[1]-demands[1])
forced_extra_into_t3 = max(0,demands[2]-residual[2])
assert flow12==flow23==5 and gap==[0,5,-5,0]
example_exact = [[5,5,0,0],[0,13,5,5],[0,0,19,0],[0,0,5,16]]
assert list(map(sum,example_exact))==old
assert list(map(sum,zip(*example_exact)))==new
assert example_exact[0][1]==flow12 and example_exact[1][2]==flow23
assert sum(example_exact[i][j] for i in range(4) for j in range(4) if i!=j)==20

def li_stages(cm, mm):
    a = []
    if cm<=2 and mm<=5:
        a.append("T1")
    if (5<mm<=10 and cm<=4) or (mm<=5 and 2<cm<=4):
        a.append("T2")
    if mm>li["printed_pt3_doi_mm_strictly_greater_than"] or cm>4:
        a.append("T3")
    return a

def ajcc_example(cm, mm):
    # Exact two example diameters are > 2cm. Classify in the structurally uncomplicated case.
    assert cm>2
    if cm<=4:
        return "T2" if mm<=10 else "T3"
    return "T3" if mm<=10 else "T4a"

def band_summary(row):
    b, t = row["mean_mri_minus_path_mm"], row["paired_t"]
    se = b/t
    sd = sqrt(n)*se
    q = li["paired_t95_quantile_df72"]
    return {"sequence":row["label"], "implied_sd_of_paired_differences_mm":r(sd),
            "reconstructed_ci_of_mean_mm":[r(b-q*se),r(b+q*se)],
            "ordinary_normal_95_agreement_limits_mm":[r(b-1.96*sd),r(b+1.96*sd)]}

tn = tang["n"]
matrix = tang["rows_mri_cols_path_table3"]
msum = sum(map(sum, matrix))
assert msum==tn
diag = sum(matrix[i][i] for i in range(3))
over = sum(matrix[i][j] for i in range(3) for j in range(i))
under = msum-diag-over

c=d=ties_row=ties_col=0
for i in range(3):
    for j in range(3):
        k=matrix[i][j]
        c += k*sum(matrix[ii][jj] for ii in range(i+1,3) for jj in range(j+1,3))
        d += k*sum(matrix[ii][jj] for ii in range(i+1,3) for jj in range(j))
        ties_row += k*sum(matrix[i][jj] for jj in range(j+1,3))
        ties_col += k*sum(matrix[ii][j] for ii in range(i+1,3))
tau = (c-d)/sqrt((c+d+ties_row)*(c+d+ties_col))

# For 25 numerator and a displayed 19.6%, exact 1-decimal rounding entails
# 195.5/1000 <= 25/n < 196.5/1000; test all admissible denominator integers.
ventral = tang["sites_border_ventral_dorsal_counts_printed"][1]
qlow2, qhigh2 = 2*196-1, 2*196+1
strict_den_lower, incl_den_upper = 2000*ventral/qhigh2, 2000*ventral/qlow2
allowed_ventral = [d for d in range(ventral,int(incl_den_upper)+1) if ventral in round_hits(d,196)]

zq=zhu["one_decimal_percent_encoded"]
sq=si["one_decimal_percent_encoded"]
zsol = binary(zhu["n"],zq["se"],zq["sp"],zhu["positive_t2"],zq["accuracy"])
ssol = binary(si["n"],sq["se"],sq["sp"])
assert [(x["tp"],x["fp"],x["tn"],x["fn"]) for x in zsol]==[(50,10,38,2)]
assert [(x["tp"],x["fp"],x["tn"],x["fn"]) for x in ssol]==[(16,5,43,7)]
assert (diag,over,under)==(106,11,5)

# Largest-remainder whole percentages provide an explicit compatible representation.
floors=[100*k//n for k in new]
rank=sorted(range(len(new)), key=lambda i:(100*new[i])%n, reverse=True)
apportioned=floors[:]
for i in rank[:100-sum(floors)]:
    apportioned[i]+=1
assert apportioned==li["new_printed_percent"]

out = {
 "li_2021": {
   "n":n, "counts_if_only_stated_two_adjacent_flows":known_only,
   "published_new_counts":new, "minimum_total_movements_if_each_reported_flow_is_at_least_five":flow12+flow23+sum(x for x in gap if x>0),
   "minimum_total_movements_under_both_flows_exactly_five":flow12+flow23+forced_extra_out_t2+forced_extra_into_t3,
   "constructive_aggregate_witness_for_exactly_five_each":example_exact,
   "synthetic_rule_examples":[dict(diameter_cm=cm,doi_mm=mm,printed_li=li_stages(cm,mm),amended_ajcc=ajcc_example(cm,mm)) for cm,mm in li["purely_algebraic_example_cm_mm"]],
   "unrounded_new_percent":[pct(k,n) for k in new], "compatible_largest_remainder_percent":apportioned,
   "conditional_paired_agreement_calculation":[band_summary(x) for x in li["sequence"]]
 },
 "tang_2022": {
   "gender_percent_from_printed_counts":[pct(k,tn) for k in tang["gender_counts_printed"]],
   "site_counts_total":sum(tang["sites_border_ventral_dorsal_counts_printed"]),
   "site_percent_from_printed_counts":[pct(k,tn) for k in tang["sites_border_ventral_dorsal_counts_printed"]],
   "ventral_19_6_percent_with_numerator_25":[r(strict_den_lower),r(incl_den_upper),allowed_ventral],
   "lower_than_path_seq_percent":[pct(k,tn) for k in tang["lower_than_path_counts_printed"]],
   "integer_numerator_matches_4_0_percent_with_denominator_122":round_hits(tn,40),
   "table3_match_over_under_counts":[diag,over,under],
   "table3_match_over_under_percent":[pct(k,tn) for k in [diag,over,under]],
   "table3_rows":list(map(sum,matrix)), "table3_columns":list(map(sum,zip(*matrix))),
   "table3_kendall_tau_b":r(tau),
   "table3_pair_counts_concordant_discordant_tied_only_row_tied_only_column":[c,d,ties_row,ties_col]
 },
 "zhu_2022":{"integer_binary_reconstruction":zsol},
 "si_2023":{"integer_binary_reconstruction":ssol,
   "ascending_ci_and_center_check":[dict(sequence=x["label"],ascending_mm=sorted(x["printed_mean_ci_first_last_mm"]),center_mm=r(sum(x["printed_mean_ci_first_last_mm"])/2)) for x in si["sequence"]]}
}
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
