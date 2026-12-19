#!/usr/bin/env python3
"""Reproduce this audit from evidence.json, with optional public-source checks."""
import argparse
import csv
import hashlib
import io
import json
import re
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from urllib.request import Request, urlopen


HERE = Path(__file__).resolve().parent


def load():
    return json.loads((HERE / "evidence.json").read_text(encoding="utf-8"))


def bounds(risk, censored, events):
    """Interval-event KM bounds: censor-first is lower; event-first is upper."""
    lo = hi = F(1)
    for i, start in enumerate(risk[:-1]):
        d, c = events[i + 1] - events[i], censored[i + 1] - censored[i]
        assert 0 <= d and 0 <= c and start - d - c == risk[i + 1] > 0
        lo *= 1 - F(d, start - c)
        hi *= 1 - F(d, start)
    return lo, hi


def offline(d):
    cn, lat = d["caca"], d["latitude"]
    t, c = (lat["interim_3y_os_pct"][a] for a in ("T", "C"))
    points, rel, mort = t - c, F(t-c, c), F(t-c, 100-c)
    hr = F(str(lat["interim_death_hr"]["value"]))
    # Interval endpoints from whole-percent published values, prior to rounding.
    lo, hi = F(2*t-1, 2*c+1)-1, F(2*t+1, 2*c-1)-1
    assert (points, rel, mort, 1-hr) == (17, F(17,49), F(1,3), F(38,100))
    assert hi < F(75,200) and 100*(1-hr) == cn["lat_displayed_relative_3y_os_gain"]
    assert sum(lat["randomized"].values()) == 1199 and lat["screened"] - 1199 == 10
    print(f"LATITUDE: {points} pp; relative OS {float(100*rel):.4f}%; "
          f"relative 3y death probability {float(100*mort):.4f}%; "
          f"hazard reduction {float(100*(1-hr)):.2f}%; "
          f"OS rounding interval [{float(100*lo):.4f}, {float(100*hi):.4f}]%")

    ch, arm = d["chaarted"], d["stampede_m1_primary_rt"]
    r = arm["low_burden"]
    assert (sum(r["n"].values()), sum(r["deaths"].values())) == (819, 358)
    assert (round(arm["all_arm_median_followup_months"]), r["adjusted_os_hr"]) == (
        cn["chaarted_attribution_months"], cn["chaarted_attribution_hr"])
    assert ch["low_volume"]["os_hr"] != r["adjusted_os_hr"]
    assert all(x != arm["all_arm_median_followup_months"] for x in r["median_os_months"].values())
    print(f"CHAARTED low-volume n={ch['low_volume']['n']}, HR={ch['low_volume']['os_hr']}; "
          f"Arm H low-burden n=819, HR={r['adjusted_os_hr']}, "
          f"follow-up={arm['all_arm_median_followup_months']} months, "
          f"OS medians={r['median_os_months']}")

    early = d["stampede_early_A_G"]
    assert [sum(early[g].values()) for g in ("M0","M1","total")] == [915,1002,1917]
    for a in ("T","C"):
        assert early["M0"][a] + early["M1"][a] == early["total"][a]
    e = early["os_3y_pct_whole"]
    assert e["T"]-e["C"] == cn["early_stampede_displayed_3y_os_gain"]
    assert sum(early["later_different_publications"].values()) == sum(early["total"].values())
    print(f"STAMPEDE A–G (2017): mixed {sum(early['total'].values())}, "
          f"M0 {sum(early['M0'].values())}, M1 {sum(early['M1'].values())}, "
          f"3y OS {e['T']}/{e['C']}%")

    u = d["aua_psa"]
    printed = F(u["statement_44"]["number"], u["ml_per_dl"])
    trial = u["trial_threshold"]["number"]
    assert u["statement_44"]["unit"] == "ng/dL"
    assert u["trial_threshold"] == u["discussion_on_p19"]
    assert u["trial_threshold"]["unit"] == "ng/mL" and trial == cn["m0_threshold_ng_ml"]
    assert printed == F(2,5) and trial/printed == 100
    assert printed <= u["example_psa_ng_ml"] < trial
    s = {r["id"]:r["sha256"] for r in d["sources"]}
    assert s["aua_pages"] == s["aua_mirror"]
    print(f"PSA: printed statement = {float(printed):g} ng/mL; "
          f"trial/CACA = {trial} ng/mL; factor {trial/printed}")

    m = d["stampede_m0"]
    assert sum(m["A_G"].values()) == 914 and sum(m["A_J"].values()) == 1060
    assert sum(m["pooled_n"].values()) == 1974
    assert m["times_months"] == list(range(0, 73, 12))
    for a in ("T","C"):
        assert m["A_G"][a] + m["A_J"][a] == m["pooled_n"][a]
        assert m["mfs_events_A_G"][a] + m["mfs_events_A_J"][a] == m["mfs_events_total"][a]
    checks = ("a_g_close", "a_j_close", "previous_sap", "independent_steering",
              "public_analysis_intent_online", "public_sap_version", "database_lock", "lancet_online")
    assert all(m["dates"][a]<m["dates"][b] for a,b in zip(checks,checks[1:]))
    expected = {
        ("MFS","C"):(67.1146,70.8631), ("MFS","T"):(80.3581,82.9890),
        ("OS","C"):(74.5583,78.2789), ("OS","T"):(84.3828,86.5915),
    }
    for endpoint in ("MFS","OS"):
        for a in ("C","T"):
            risk, cs, ev = m["figures"][endpoint][a]
            assert len(risk)==len(cs)==len(ev)==len(m["times_months"])
            assert list(map(sum,zip(risk,cs,ev))) == [m["pooled_n"][a]]*len(risk)
            lo, hi = bounds(risk,cs,ev)
            val = m["six_year_km_pct"][endpoint][a]
            assert 100*lo <= val <= 100*hi
            assert tuple(round(float(100*b),4) for b in (lo,hi)) == expected[(endpoint,a)]
            if endpoint == "MFS":
                assert ev[-1] <= m["mfs_events_total"][a]
            print(f"{endpoint} {a}: n={risk[0]} every column; 72-month KM "
                  f"[{float(100*lo):.4f}, {float(100*hi):.4f}]%; printed {val}%")
    if not all(not v["hits"] for v in d["novelty"]["exact_doi_catalogues"].values()):
        raise RuntimeError("The audit snapshot contains human-review DOI matches.")


def doi(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (x or "").strip().lower())


def check_live(d, row):
    src, url = row["id"], row["url"]
    try:
        req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urlopen(req, timeout=25) as r:
            b = r.read()
        actual = hashlib.sha256(b).hexdigest()
        frozen = actual == row["sha256"]
        details = f"{'snapshot match' if frozen else 'changed bytes'} {actual}"
        issues = [] if frozen or row["role"] != "pinned-source" else ["pinned source"]
        cat = d["novelty"]["exact_doi_catalogues"].get(src)
        if cat:
            rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
            hits = sorted({doi(r[cat["column"]]) for r in rows}
                          & set(d["novelty"]["targeted_dois"]))
            details += f"; {len(rows)} rows, exact DOI matches {hits}"
            if hits != cat["hits"]:
                issues.append("changed DOI results")
        if src.startswith("reg"):
            p = json.loads(b)["protocolSection"]
            ident = p["identificationModule"]["nctId"]
            counts = p["designModule"]["enrollmentInfo"]["count"]
            expected = {
                "regstampede": ("NCT00268476",11992),
                "reglat": (d["latitude"]["registry_id"],d["latitude"]["screened"]),
                "regchaarted": (d["chaarted"]["registry_id"],d["chaarted"]["randomized_n"]),
            }[src]
            details += f"; {ident} {counts}"
            if (ident,counts) != expected:
                issues.append("changed registry fields")
        if issues:
            details += "; review: " + ", ".join(issues)
        return not issues, f"{src}: {details}"
    except Exception as e:
        return False, f"{src}: {type(e).__name__}: {e}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--live", action="store_true", help="retrieve official public artifacts and catalogues")
    a = parser.parse_args()
    d = load()
    offline(d)
    if a.live:
        with ThreadPoolExecutor(max_workers=8) as pool:
            rows = list(pool.map(lambda r: check_live(d, r), d["sources"]))
        for ok, result in rows:
            print(result)
        if not all(ok for ok, _ in rows):
            raise SystemExit("Check live-source changes or retrieval errors against the audit snapshot.")


if __name__ == "__main__":
    main()
