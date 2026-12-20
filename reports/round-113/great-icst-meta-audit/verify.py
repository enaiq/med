#!/usr/bin/env python3
"""Audit published aggregate trial-review numbers; standard library only."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
from math import ceil, erfc, floor, sqrt
from pathlib import Path
import json

data = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
cn = data["cn_meta_2021"]
npi = cn["figure1"]
mm = cn["figure2"]
ac = cn["figure3"]
z95 = 1.959963984540054

def fmt(x, places=9):
    if isinstance(x, F):
        x = D(x.numerator) / D(x.denominator)
    elif not isinstance(x, D):
        x = D(str(x))
    return str(x.quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP))

def ci_fmt(stats, places=2):
    return [fmt(stats[key], places) for key in ("md", "lower", "upper")]

def combine(rows):
    est = {}
    for name, m1, s1, n1, m0, s0, n0, _group in rows:
        assert name not in est
        est[name] = (float(D(m1)-D(m0)), 1/(float(s1)**2/n1 + float(s0)**2/n0))
    w = sum(x[1] for x in est.values())
    r = sum(effect*weight for effect, weight in est.values())/w
    se = 1/sqrt(w)
    z = r/se
    return {
        "n_active":sum(x[3] for x in rows),"n_control":sum(x[6] for x in rows),
        "md":r,"se":se,"lower":r-z95*se,"upper":r+z95*se,"p":erfc(abs(z)/sqrt(2)),
        "z":z,"Q":sum(weight*(effect-r)**2 for effect, weight in est.values()),
        "normalized_weight_percent":{name:weight/w*100 for name,(_effect,weight) in est.items()},
    }

def rounded_band(s):
    d = D(s)
    half = D(".5").scaleb(d.as_tuple().exponent)
    return F(d-half), F(d+half)

def sq_limits(mean, sd, n, ddof=1):
    ml,mh = rounded_band(mean)
    sl,sh = rounded_band(sd)
    return [(S, F(S*S,n)+(n-ddof)*sl**2, F(S*S,n)+(n-ddof)*sh**2)
            for S in range(ceil(n*ml), floor(n*mh)+1)]

def matched_integer_moments(mean, sd, n, ddof=1):
    result=[]
    for S, lo, hi in sq_limits(mean, sd, n, ddof):
        result.append({
            "sum": S,
            "squared_sum_rounding_band": [fmt(lo),fmt(hi)],
            "integer_squared_sums": list(range(ceil(lo), floor(hi)+1)),
            "parity_compatible_squared_sums": [i for i in range(ceil(lo), floor(hi)+1) if (i-S)%2 == 0]
        })
    return result

def fixed_members(row):
    return row[0], *row[1:7], row[7]

np_all = combine(npi["rows"])
np_pro = combine([fixed_members(x) for x in npi["rows"] if x[-1]=="professional"])
np_fam = combine([fixed_members(x) for x in npi["rows"] if x[-1]=="family"])
q_inter = np_all["Q"]-np_pro["Q"]-np_fam["Q"]
p_inter = erfc(sqrt(q_inter/2))
reproduced = npi["printed_summary"]
assert fmt(q_inter,2)==reproduced["subgroup_chi2"] and fmt(p_inter,2)==reproduced["subgroup_p"]
for k, result in (("overall",np_all),("professional",np_pro),("family",np_fam)):
    assert ci_fmt(result)==reproduced[k]
assert fmt(np_all["normalized_weight_percent"]["Niu2010"],1)==reproduced["niu_weight_percent"]
assert D(cn["figure1"]["prose_family_ci_upper"]) == -D(reproduced["family"][2])
assert p_inter > float(npi["abstract_between_subgroups_p_upper_exclusive"])

niu_best = next(x for x in npi["rows"] if x[0]=="Niu2010")
post_control = {key:matched_integer_moments(niu_best[4],niu_best[5],niu_best[6],ddof)
                for key,ddof in (("sample_SD",1),("population_SD",0))}
assert all(len(rows)==1 and rows[0]["sum"]==219 and rows[0]["integer_squared_sums"]==[]
           for rows in post_control.values())
kim = data["niu2010"]["kim_fig5_rows"]
assert [kim[0][1],kim[1][1]] == [niu_best[2],niu_best[5]]
exact_moments = [matched_integer_moments(*r) for r in kim]
assert [[(r["sum"], r["parity_compatible_squared_sums"]) for r in out] for out in exact_moments] == [[(33,[97])],[(0,[16])]]
S1, Q1, S0, Q0, n = 33, 97, 0, 16, 16
a1, a0 = (F(Q1)-F(S1*S1,n))/(n-1), (F(Q0)-F(S0*S0,n))/(n-1)
negative_t = -float(F(S1-S0,n)) / sqrt(float((a1+a0)/n))
assert fmt(negative_t,3) == data["niu2010"]["abstract_npi_change_t"]

mm_all = combine(mm["rows"])
assert ci_fmt(mm_all)==mm["printed_overall"]
assert fmt(mm_all["normalized_weight_percent"]["Qiao2020"],1)==mm["qiao_weight_percent"]
assert ci_fmt(combine(ac["rows"]))==ac["printed_overall"]
q = next(x for x in mm["rows"] if x[0]=="Qiao2020")
qb = data["qiao_preprint"]["baseline"]
qw = data["qiao_preprint"]["week24"]
matches = [a==b for a,b in zip(q[1:7],qb)]
assert matches == [True,False,True,True,True,True]
assert q[1]!=qw[0] and q[4]!=qw[3]
q_swap = [x if x[0]!="Qiao2020" else [q[0], *qw, q[-1]] for x in mm["rows"]]
mm_swap = combine(q_swap)
assert sum(sum(a) for a in cn["table1_arm_sizes_control_then_active"])==cn["published_total_participants_description"]
assert cn["great_hads"]==data["great"]["hta_hads_table13_3mo"]
assert data["great"]["initial_number_of_sessions"] == cn["great_intense_sessions_per_week_printed"]

def normalize(d):
    if isinstance(d,dict):
        return {k:normalize(v) for k,v in d.items()}
    if isinstance(d,list):
        return [normalize(v) for v in d]
    if isinstance(d,(float,F,D)):
        return fmt(d)
    return d

print(json.dumps(normalize({
    "NPI": {
        "overall":np_all, "professional":np_pro, "family":np_fam,
        "between_subgroups_Q":q_inter, "between_subgroups_df":1,"between_subgroups_p":p_inter,
        "exclude_Niu2010_sensitivity_only":combine([r for r in npi["rows"] if r[0]!="Niu2010"]),
        "Niu2010_raw_followup_control_integer_moments":post_control,
        "Niu2010_change_fingerprint_conditional_integer_moments_active_control":exact_moments,
        "Niu2010_t_via_Kim_change_SD_and_integer_moments":negative_t,
    },
    "MMSE":{
        "original":mm_all,
        "Qiao_baseline_exact_matches_from_six_cells":sum(matches),
        "Qiao_study_effect_printed_data":float(D(q[1])-D(q[4])),
        "Qiao_study_effect_author_followup_data":float(D(qw[0])-D(qw[3])),
        "replace_only_Qiao_with_week24_sensitivity":mm_swap,
    },
    "ADAS_Cog_positive_control":combine(ac["rows"]),
    "great_timing_randomized_and_analysis":{
        "randomized_total":sum(data["great"]["randomized_CR_then_TAU"]),
        "baseline_analyzed":sum(data["great"]["analyzed_baseline_CR_then_TAU"]),
        "3_month_analyzed":sum(data["great"]["analyzed_3m_CR_then_TAU"]),
        "9_month_analyzed":sum(data["great"]["analyzed_9m_CR_then_TAU"]),
        "hads_source_match_numeric_cells":len(cn["great_hads"])
    },
    "table1_sample_total":sum(sum(a) for a in cn["table1_arm_sizes_control_then_active"])
}), sort_keys=True, ensure_ascii=False, indent=2))
