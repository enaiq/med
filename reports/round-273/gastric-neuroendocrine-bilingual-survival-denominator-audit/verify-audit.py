"""Repeat the publication-level group and divisor audit from aggregate inputs."""
import json
import math
from decimal import Decimal
from pathlib import Path


INPUT = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def rate_tenths(n, d):
    return (2000 * n + d) // (2 * d)


def print_rate(n, d):
    value = rate_tenths(n, d)
    return f"{value // 10}.{value % 10}"


def compatible_denominators(n, pct, full):
    goal = int(Decimal(pct) * 10)
    return [d for d in range(max(1, n), full+1) if rate_tenths(n,d) == goal]


def main():
    liu, cai = INPUT["liu_2013"], INPUT["cai_2021"]
    mapping = {lang:dict(zip(liu[lang]["ordered_group_labels"], liu[lang]["ordered_medians_months"]))
               for lang in ("cn","en")}
    groups = {}
    for name, row in cai["same_binary_rows_across_table1_and_table3"].items():
        counts = row["table1_baseline_n"]
        deaths = row["table3_printed_deaths"]
        pct = row["table3_printed_death_pct"]
        comp = [compatible_denominators(a,b,cai["study_n"]) for a,b in zip(deaths,pct)]
        sums = sorted({a+b for a in comp[0] for b in comp[1]})
        observed = [print_rate(x,d) for x,d in zip(deaths,counts)]
        groups[name] = {"baseline_count_sum":sum(counts),"calculated_percentage":observed,
                        "printed_percentage":pct,"matches_each_baseline_cell":observed==pct,
                        "death_count_sum":sum(deaths),"possible_denominators_by_cell":comp,
                        "possible_denominator_sums":sums,
                        "follow_up_total_in_possible_sums":cai["follow_up_available"] in sums}
    stage_logrank_p = math.erfc(math.sqrt(float(cai["stage_univariate_printed_logrank_statistic"])/2))
    result={
        "liu_group_to_median":mapping,
        "liu_difference_with_minus_without_months":{
            lang:d["with_nodal_metastasis"]-d["without_nodal_metastasis"] for lang,d in mapping.items()
        },
        "liu_case_series_n":liu["study_n"],
        "liu_followed_n":liu["followed_n"],
        "cai_baseline_n":cai["study_n"],
        "cai_cited_followed_n":cai["follow_up_available"],
        "cai_followed_rate_pct":print_rate(cai["follow_up_available"],cai["study_n"]),
        "cai_stage_logrank_df1_p_from_printed_statistic":round(stage_logrank_p,9),
        "cai_stage_logrank_df1_p_matches_display":format(stage_logrank_p,".3f")==cai["stage_printed_logrank_P"],
        "cai_percentage_denominator_checks":groups
    }
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
