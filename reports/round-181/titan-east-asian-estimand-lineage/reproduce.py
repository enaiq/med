"""TITAN aggregate source-lineage checks. Standard library; reads adjacent evidence.json."""

from decimal import Decimal, ROUND_HALF_UP
from json import loads
from pathlib import Path


D = Decimal
E = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def percentage(x, n):
    return D(x) * 100 / n


def round_as(x, pattern):
    return D(x).quantize(D(pattern), rounding=ROUND_HALF_UP)


def hr_drop(hr_and_ci):
    """Express a ratio and its endpoints as percent relative hazard reduction."""
    h, l, u = [D(x) for x in hr_and_ci]
    return tuple((1 - x) * 100 for x in (h, u, l))


def contrasts(values):
    return D(values[0]) - D(values[1])


g, a = E["global"], E["asian"]
g1, g2, a1, a2 = g["first"], g["last"], a["first"], a["last"]
j, r = E["guides"]["journal"], E["guides"]["registry_text"]
assert (sum(g["randomized"]), sum(a2["randomized"])) == (1052, 221)
assert (sum(g2["randomized_deaths"]), sum(a2["randomized_deaths"])) == (405, 64)
assert r["global_os_48m_pct"] == g2["ipcw_48month_os_pct"]
gap_j = contrasts(j["global_os_48m_pct"])
gap_itt = contrasts(g2["itt_48month_os_pct"])
gap_w = contrasts(g2["ipcw_48month_os_pct"])
assert (gap_j, gap_itt, gap_w, gap_j - gap_itt) == tuple(map(D, ("20", "13.3", "27.3", "6.7")))
r_itt = [round_as(x, "1") for x in g2["itt_48month_os_pct"]]
r_w = [round_as(x, "1") for x in g2["ipcw_48month_os_pct"]]
assert r_itt == [65, 52] and r_w == [65, 38]
assert [D(x) for x in j["global_os_48m_pct"]] not in (r_itt, r_w)
print(f"48-month OS differences (pp): journal {gap_j:.1f}; original ITT {gap_itt:.1f}; original IPCW {gap_w:.1f}.")

assert j["asian_os"] == r["asian_os"] and j["asian_os"] != a2["standard_os"]
assert a2["followup_months"] == j["asian_followup_months"] == r["asian_followup_months"]
assert j["asian_os"][0] == a2["standard_os"][0]
for desc, v in (("China", j["asian_os"]), ("East Asia, ITT", a2["standard_os"]), ("East Asia, IPCW", a2["ipcw_os"])):
    point, lower, upper = hr_drop(v)
    print(f"{desc} OS: relative hazard reduction {point:.0f}% [{lower:.0f}%, {upper:.0f}%].")
assert hr_drop(j["asian_os"])[1:] == (-7, 57)
assert hr_drop(a2["standard_os"])[1:] == (-13, 58)
assert hr_drop(a2["ipcw_os"])[1:] == (4, 70)
assert j["asian_rpfs"] == r["asian_rpfs"]
assert [round_as(x,"0.01") for x in a1["rpfs"]] == [D("0.51"), D("0.30"), D("0.85")]
assert j["asian_rpfs"][0] == g1["rpfs"][0] and j["asian_rpfs"][1:] != g1["rpfs"][1:]
assert j["asian_rpfs"][0] != str(round_as(a1["rpfs"][0], "0.01"))
assert a1["cutoff"] == g1["cutoff"]
assert a2["pfs2"] != j["asian_rpfs"]
print("Regional radiographic PFS and later PFS2 are separate endpoints/cutoffs.")
print("Control crossover fractions (not survival estimates):",
      f"{percentage(g2['control_crossovers'], g['randomized'][1]):.2f}%",
      f"{percentage(a2['control_crossovers'], a2['randomized'][1]):.2f}%.")

c = g["psa_controls"]
t, p, z, w = (c[x] for x in ("best_confirmed_psa_at_most_0_2_counts",
                              "best_confirmed_decline_at_least_90pct_counts",
                              "union_counts", "intersection_counts"))
assert [x+y-s for x, y, s in zip(t,p,w)] == z
def two_step_whole_percent(k, n):
    return round_as(round_as(percentage(k, n), "0.1"), "1")


# Compatibility with the printed rows after two-step rounding; the author's
# actual display procedure is not inferred from these aggregate values.
assert [two_step_whole_percent(x,n) for x,n in zip(t,g["randomized"])] == c["best_confirmed_psa_at_most_0_2_printed_pct"]
assert [two_step_whole_percent(x,n) for x,n in zip(p,g["randomized"])] == c["best_confirmed_decline_at_least_90pct_printed_pct"]
print(f"Global PSA table: ≤0.2 counts {t}; ≥90% counts {p}; unions {z}; intersections {w}.")
