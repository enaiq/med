#!/usr/bin/env python3
"""EV-302 / EV-301 aggregate audit. Offline, Python standard library."""
import json
import sys
from math import erfc, exp, log, sqrt
from statistics import NormalDist
from pathlib import Path

Z95 = NormalDist().inv_cdf(.975)


def fpct(k, n):
    return 100 * k / n


def pcts(ks, ns):
    return [fpct(k,n) for k,n in zip(ks,ns)]


def rounded(ks, ns):
    return [round(x,1) for x in pcts(ks,ns)]


def rd(ks, ns):
    a,b = [k/n for k,n in zip(ks,ns)]
    v = a*(1-a)/ns[0] + b*(1-b)/ns[1]
    return a-b, v


def logor(ks, ns):
    a,b = ks
    c,d = ns[0]-a,ns[1]-b
    return log(a*d/(b*c)), 1/a+1/b+1/c+1/d


def subtract(whole, part):
    zs = [a-b for a,b in zip(whole,part)]
    assert min(zs) >= 0
    return zs


def ci(x,v):
    return (x-Z95*sqrt(v),x+Z95*sqrt(v))


def fmt_range(xs,scale=100):
    return "["+", ".join(f"{x*scale:.6f}" for x in xs)+"]"


def main(d):
    cx = d["source_chinese_2026"]
    ev = d["ev302"]
    a, b, c, g = [ev[x] for x in ("initial","updated","panasian_initial","panasian_updated")]
    assert a["cutoff"] == c["cutoff"] == "2023-08-08"
    assert b["cutoff"] == g["cutoff"] == "2024-08-08"
    assert a["safety"] == b["safety"] == [440,433]
    assert g["randomized"] == [94,82] and g["safety"] == [94,76]
    for key, ds in (("global_initial",a),("global_updated",b),("panasian_updated",g)):
        assert rounded(ds["grade3plus_trae"], ds["safety"]) == ds["published_grade3plus_trae_percent"]
        effect,v = rd(ds["grade3plus_trae"],ds["safety"])
        print(f"{key}, grade >=3 TRAE, "
              + ", ".join(f"{k}/{n}={fpct(k,n):.6f}%" for k,n in zip(ds["grade3plus_trae"],ds["safety"]))
              + f"; RD={100*effect:.6f}pp {fmt_range(ci(effect,v))}")
    assert cx["global_reported_grade3plus_trae_percent"][1] == b["published_grade3plus_trae_percent"][0]
    assert cx["asian_reported_grade3plus_trae_percent"] == [
        c["published_grade3plus_trae_percent"][0],g["published_grade3plus_trae_percent"][0]]
    assert b["published_grade3plus_trae_percent"][1] == a["published_grade3plus_trae_percent"][1]
    assert c["published_grade3plus_trae_percent"][1] == g["published_grade3plus_trae_percent"][1]
    assert d["source_chinese_2025"]["correct_initial_global_trae_percent"] == a["published_grade3plus_trae_percent"]
    print("Guideline EV + P minus chemotherapy, printed (global, pan-Asian): "
          + ", ".join(f"{j[0]-j[1]:.1f}pp" for j in (cx["global_reported_grade3plus_trae_percent"],
                                                    cx["asian_reported_grade3plus_trae_percent"])))
    s4 = b["s4_tr_aesi"]
    for key, k in s4.items():
        print(f"Global 2024-08-08 S4 {key}, TRAE all {rounded(k['all'],b['safety'])}%; "
              f"grade >=3 {rounded(k['grade3plus'],b['safety'])}%")
    e1 = d["ev301"]
    assert cx["peripheral_neuropathy"]["printed_grade_threshold"] == 2
    assert cx["peripheral_neuropathy"]["printed_percent"] == [
        e1["grade3plus_related_neuropathy_percent"][0], rounded(s4["neuropathy"]["grade3plus"],b["safety"])[0]]
    for zh, mono, group in [("table_skin_percent","grade3plus_related_skin_percent","skin"),
                            ("table_hyperglycemia_percent","grade3plus_related_hyperglycemia_percent","hyperglycemia")]:
        assert cx[zh] == [e1[mono][0],rounded(s4[group]["grade3plus"],b["safety"])[0]]
    e = d["regulators"]["ema_keytruda"]
    for key,(k,n) in e["onset_cases_and_n"].items():
        print(f"EMA first onset grade >=2 neuropathy ({key}): {k}/{n}={fpct(k,n):.6f}%; "
              f"median of onset times {e['onset_median_months'][key]} months")
    dd = d["regulators"]["dailymed"]
    print("DailyMed rounded grade 2 + 3/4 (distinct cohorts):",dd["monotherapy_neuropathy_grade2_percent"]+
          dd["monotherapy_neuropathy_grade34_percent"],dd["la_muc_combination_neuropathy_grade2_percent"]+
          dd["la_muc_combination_neuropathy_grade3_percent"])
    assert cx["peripheral_neuropathy"]["printed_median_onset_months"][1] ==         dd["la_muc_combination_neuropathy_ge2_median_onset_months"]
    assert round(e["onset_median_months"]["monotherapy_iss"]) ==         cx["peripheral_neuropathy"]["printed_median_onset_months"][0]
    assert cx["table_pneumonitis_median_onset_months"] == [
        d["regulators"]["ema_padcev"]["monotherapy_ild_median_any_grade_months"],
        d["regulators"]["brower"]["pooled_any_grade_pneumonitis_median_onset_months"]]

    assert cx["global_reported_median_followup_months"] == b["median_followup_months"]
    for name, countkey, denkey in (("Confirmed ORR","orr_events","orr_evaluable"),
                                    ("grade >=3 TRAE","grade3plus_trae","safety")):
        assert b["cutoff"] == g["cutoff"]
        asia_count,asia_den = g[countkey],g[denkey]
        other_count,other_den = subtract(b[countkey],asia_count),subtract(b[denkey],asia_den)
        x,v = rd(asia_count,asia_den)
        y,w = rd(other_count,other_den)
        h,hv= logor(asia_count,asia_den)
        o,ov= logor(other_count,other_den)
        delta=x-y
        p=erfc(abs(delta)/sqrt(2*(v+w)))
        print(f"Same-lock exploratory {name}: pan-Asian {list(zip(asia_count,asia_den))}, "
              f"remaining {list(zip(other_count,other_den))}; RD {100*x:.6f} and {100*y:.6f}pp; "
              f"difference {100*delta:.6f}pp {fmt_range(ci(delta,v+w))}, 2-sided Wald P={p:.6f}; "
              f"ratio of OR={exp(h-o):.6f} {fmt_range(tuple(exp(z) for z in ci(h-o,hv+ov)),1)}")
    assert rounded(b["orr_events"],b["orr_evaluable"]) == cx["global_reported_orr_percent"]
    assert rounded(g["orr_events"],g["orr_evaluable"]) == cx["panasian_reported_orr_percent"]
    assert b["median_os_months"] == cx["global_reported_os_median_months"]
    assert b["pfs_median_months"] == cx["global_reported_pfs_median_months"]
    print(f"Global control maintenance {b['supplement_s2_chemotherapy_any_maintenance_n']} total vs "
          f"{b['supplement_s2_chemotherapy_avelumab_maintenance_n']} avelumab of {b['randomized'][1]} randomized")


if __name__ == "__main__":
    d = json.load(sys.stdin) if len(sys.argv)>1 and sys.argv[1]=="-" else json.loads(
        Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(d)
