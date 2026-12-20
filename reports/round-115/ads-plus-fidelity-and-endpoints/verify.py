#!/usr/bin/env python3
"""Offline checks of printed aggregates; Python standard library only."""
from decimal import Decimal as D, ROUND_HALF_UP, localcontext
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
reference = json.loads((ROOT / "inputs.json").read_text(encoding="utf-8"))
D005 = D("0.005")


def round_to(x, places):
    return D(x).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)


def serial(x, places=9):
    return str(round_to(x, places))


def info(a, b, margin):
    """Closed intervals deliberately retain equality at every endpoint."""
    lo, hi = a - margin, a + margin
    rlo, rhi = b - D005, b + D005
    return {"point": serial(a), "feasible_lower": serial(lo),
            "feasible_upper": serial(hi), "printed_lower": serial(rlo),
            "printed_upper": serial(rhi), "compatible": lo <= rhi and rlo <= hi}


def fidelity():
    table = reference["fidelity"]["table_4"]
    results = []
    for scale, rows in table["rows"].items():
        for j, month in enumerate(table["time_months"]):
            (n, m), *groups = (row[j] for row in rows)
            group_n = sum(ni for ni, _ in groups)
            assert n == group_n
            point = sum(D(mi) * ni for ni, mi in groups) / n
            results.append({"scale":scale,"month":month,"total_n":n,
                            "subgroup_n":[ni for ni, _ in groups],
                            **info(point, D(m), D005)})
    assert len(results) == 8
    assert {(x["scale"],x["month"]) for x in results if not x["compatible"]} == {("CES-D",0),("Kingston",12)}
    return results


def adjusted():
    tbl = reference["mother"]["table_3"]
    results = []
    for row, triples in tbl["adjusted_arm_rows"].items():
        for month, item in zip(tbl["times_months"], triples):
            a, b, d, se, p = (D(x) for x in item)
            results.append({"row":row,"month":month,**info(a-b, d, 2*D005)})
    assert len(results) == 27
    assert [(x["row"],x["month"]) for x in results if not x["compatible"]] == [("CES-D Total",3)]
    return results


def attendance():
    x=reference["mother"]["attendance"]
    f,h,t=tuple([D(v) for v in x["rows"][k]] for k in ["full_days","half_days","total_day_equivalents"])
    raw_delta=t[0]-t[1]
    comparisons=[info(a+b/2,c,D005*D("1.5")) for a,b,c in zip(f,h,t)]
    assert raw_delta==t[2] and all(c["compatible"] for c in comparisons[:3])
    return {"printed_p":{"abstract":x["summary_p"],"body":x["text_p"],
                         "full_days":x["rows"]["full_days"][-1],"total_days":x["rows"]["total_day_equivalents"][-1]},
            "participant_n":x["n_people"],"reporting_sites":x["n_sites"],
            "full_plus_half_raw_checks":comparisons[:3],
            "crude_total_difference":serial(raw_delta,2),
            "relative_descriptive_increase_pct":serial(100*raw_delta/t[1],5)}


def compatible_counts(n, printed_rate):
    """Nearest tenth with exact Decimal arithmetic."""
    return [i for i in range(n+1) if round_to(100*D(i)/n,1) == D(printed_rate)]


def paired():
    q=reference["mother"]["paired_cesd"]
    admissible=[]
    for test in range(1,q["max_arm_n"][0]+1):
        ctrl=q["paired_n"]-test
        if not 1 <= ctrl <= q["max_arm_n"][1]:
            continue
        vals=[compatible_counts(ctrl,r) for r in q["control"]]
        if all(vals):
            admissible.append((test,ctrl,vals))
    assert admissible==[(82,94,[[38],[41]])]
    nt,nc,c=admissible[0]
    t=[compatible_counts(nt,r) for r in q["ads_plus"]]
    alt = [i for i in range(nt+1) if round_to(round_to(100*D(i)/nt,2),1) == D(q["ads_plus"][1])]
    assert t==[[33],[]] and alt==[28]
    return {"paired_n":q["paired_n"],"compatible_control_n":nc,"control_counts":c,
            "implied_ads_plus_n":nt,"one_step_ads_plus_counts":t,
            "two_step_example_numerator":alt[0],
            "two_step_example_raw_percent":serial(100*D(alt[0])/nt),
            "two_step_example_at_two_decimals":str(round_to(100*D(alt[0])/nt,2)),
            "two_step_example_at_one_decimal":str(round_to(round_to(100*D(alt[0])/nt,2),1))}


with localcontext() as ctx:
    ctx.prec=50
    result={"fidelity_raw_means":fidelity(),"mother_adjusted_means":adjusted(),
            "mother_attendance":attendance(),"six_month_paired_threshold":paired()}
print(json.dumps(result, ensure_ascii=False, indent=2))
