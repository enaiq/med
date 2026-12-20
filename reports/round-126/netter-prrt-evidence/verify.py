#!/usr/bin/env python3
"""Offline arithmetic for published aggregate NETTER-1/2 fields (Python 3 stdlib)."""
import json
from fractions import Fraction
from math import comb, floor, sqrt
from pathlib import Path


def rounded_nearest_int_pct(x, n):
    return floor(Fraction(100 * x, n) + Fraction(1, 2))


def fisher_probability_order(x, n1, y, n2):
    """Fixed margins; sum tables with probability <= observed table probability."""
    total = x + y
    support = range(max(0, total - n2), min(n1, total) + 1)
    table_weight = lambda k: comb(n1, k) * comb(n2, total - k)
    observed = table_weight(x)
    return Fraction(sum(table_weight(k) for k in support if table_weight(k) <= observed),
                    comb(n1 + n2, total))


def main(e):
    a = e["netter1_primary"]
    b = e["netter1_fda"]
    end = e["netter1_final_os"]
    assert a["n_randomised"] == b["n_randomised"] == [116, 113]
    assert [x-y for x, y in zip(end["n_randomised"], a["n_randomised"])] == [1, 1]
    assert sum(end["n_received"]) == 223 and sum(end["n_long_term"]) == 200
    assert [d+x for d, x in zip(b["pfs_events_death"], b["pfs_events_progression"])] == b["pfs_events"]
    print("NETTER-1 PFS events and medians, NEJM/FDA:", a["pfs_events"], b["pfs_events"],
          a["pfs_median_mo"], b["pfs_median_mo"])
    assert a["pfs_median_mo"] == [None, 8.4] and b["pfs_median_mo"] == [None, 8.5]
    update = e["netter1_updates"]
    assert update[0]["cutoff"] == update[1]["cutoff"] and update[0]["review"] != update[1]["review"]
    assert [u["pfs_median_mo"] for u in update] == [[28.4, 8.5], [26, 8.5], [25, 8.5]]
    eu = e["netter1_ema"]
    assert eu["early"]["cutoff"] == a["data_cutoff"] and eu["early"]["n_randomised"] == a["n_randomised"]
    assert eu["early"]["pfs_events"] == [21,70]
    u = eu["update"]
    assert [d+c for d,c in zip(u["pfs_events"],u["pfs_censored"])] == u["n_randomised"] == [117,114]
    assert u["pfs_median_mo"] == update[0]["pfs_median_mo"]
    timeline=e["citation_lineage"]
    assert all(row["printed_pfs"] == u["pfs_median_mo"] and row["printed_orr_pct"] == a["orr_printed_pct"]
               for row in timeline)
    assert all(r["printed_n"] == sum(a["n_randomised"]) for r in timeline if "printed_n" in r)
    assert timeline[0]["printed_pfs_hr_ci"] == u["pfs_hr"]
    print("Citation lineage (year:n):", [(r["year"], r.get("printed_n")) for r in timeline])
    p_values = []
    for src, n in ((a, a["n_response_evaluable"]), (b, b["n_randomised"])):
        x, y = src["responders"]
        assert [rounded_nearest_int_pct(k, d) for k, d in zip([x, y], n)] == src["orr_printed_pct"]
        p = float(fisher_probability_order(x, n[0], y, n[1]))
        p_values.append(p)
        print("ORR", [round(100*k/d, 5) for k,d in zip([x,y], n)], f"Fisher {p:.9f}")
    assert p_values[0] < .001 and round(p_values[1], 4) == b["fisher_p_printed"]
    print("Only change the NEJM response denominators:",
          [round(100*k/d, 5) for k,d in zip(a["responders"], b["n_randomised"])])

    f = e["netter1_figure3"]
    bad_rates = [(i, c) for i, row in enumerate(f["absolute_count_rows"]) for c, (d,n,p) in enumerate(row)
                 if rounded_nearest_int_pct(d, n) != p]
    assert len(f["absolute_count_rows"]) == 37 and bad_rates == [(5, 0), (29, 0)]
    bad_rates_even_with_two_steps = []
    for i,c in bad_rates:
        d,n,p = f["absolute_count_rows"][i][c]
        pct_in_tenths = floor(Fraction(1000*d,n) + Fraction(1,2))
        if floor(Fraction(pct_in_tenths,10) + Fraction(1,2)) != p:
            bad_rates_even_with_two_steps.append((i,c))
    assert bad_rates_even_with_two_steps == [(5, 0)]
    assert f["absolute_count_rows"][5:9] == f["age_printed_deaths_n_pct"]
    assert f["absolute_count_rows"][34:36] == f["ki67_printed_deaths_n_pct"]
    age = f["age_printed_deaths_n_pct"]
    sums = [[sum(age[i][c][1] for i in (j,j+1)) for c in (0,1)] for j in (0,2)]
    assert sums == [[120,114], [117,114]]
    d, used, r = age[0][0]
    assert (d, used, r) == (34,65,55)
    candidates = [n for n in range(d, end["n_randomised"][0]+1)
                  if rounded_nearest_int_pct(d,n) == r]
    assert candidates == [62] and candidates[0] + age[1][0][1] == end["n_randomised"][0]
    assert [sum(row[c][0] for row in age[:2]) for c in (0,1)] == end["os_events"]
    print("Rate mismatches after allowing two-step rounding:", bad_rates_even_with_two_steps,
          "34/65", f"{100*d/used:.5f}%", "candidate denominator", candidates[0])

    failed_ci = []
    for label, h, l, u in f["hr_rows"]:
        xmin = sqrt((l - .005) * (u - .005))
        xmax = sqrt((l + .005) * (u + .005))
        if max(xmin, h - .005) > min(xmax, h + .005):
            failed_ci.append(label)
            print("Wald-format CI rounding mismatch:", label,
                  f"centre {sqrt(l*u):.8f}, [{xmin:.8f}, {xmax:.8f}] vs [{h-.005:.3f}, {h+.005:.3f}]")
    assert len(f["hr_rows"]) == 37 and failed_ci == ["baseline Ki-67 <=2"]

    coords = f["digitised_axis"]
    assert coords["ticks"] == [.5, 2]
    left,right = coords["coordinates_pdf_points"]
    mid = (left+right)/2
    halfspan = (right-left)/2
    observed = [2**((x-mid)/halfspan) for x in coords["centres_ki67_low_high_all"]]
    assert [round(v,2) for v in observed] == [.80, .81, .84]
    print("Vector axis point checks:", ", ".join(f"{v:.6f}" for v in observed))

    risk = end["fig2_risk"]
    censor = end["fig2_cumulative_censor"]
    deaths = [[N-r-c for N,r,c in zip(end["n_randomised"], x,y)] for x,y in zip(risk,censor)]
    assert deaths[-1] == end["os_events"]
    by_month = dict(zip(end["fig2_time_month"], deaths))
    assert [by_month[t] for t in (24,36,48,60)] == end["rmst_deaths_at_24_36_48_60"]
    print("Figure 2 deaths, positive controls:", [by_month[t] for t in (24,36,48,60)])
    n_control = end["n_randomised"][1]
    print("Any PRRT / same PRRT among controls:",
          [round(100*end[k]/n_control,4) for k in ("control_received_any_prrt","control_received_same_prrt")])

    n2 = e["netter2"]
    assert n2["screening_n"] - n2["screen_failures_n"] == sum(n2["n_randomised"]) == 226
    assert sum(n2["n_treated"]) == 220
    x,y = n2["responders"]; A,B = n2["n_randomised"]
    assert [round(x/A*100), round(y/B*100,1)] == n2["orr_cn_pct"]
    print("NETTER-2 ORR", f"{100*x/A:.5f}%", f"{100*y/B:.5f}%")
    print("OK")


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
