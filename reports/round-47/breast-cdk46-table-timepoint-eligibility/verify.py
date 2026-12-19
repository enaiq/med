#!/usr/bin/env python3
"""Reproduce R47 descriptive timing, printed risk-set, and source checks."""
import argparse
import csv
from decimal import Decimal
from hashlib import sha256
from io import StringIO
import json
from math import erfc, exp, log, sqrt
from pathlib import Path
import re
from statistics import NormalDist


def diff(x):
    return Decimal(str(x[0])) - Decimal(str(x[1]))


def interaction(n0, np):
    """Wald approximation from rounded disjoint-subgroup HR and CI."""
    a, al, au = n0
    b, bl, bu = np
    z = NormalDist().inv_cdf(.975)
    s_a = (log(au) - log(al)) / (2*z)
    s_b = (log(bu) - log(bl)) / (2*z)
    se = sqrt(s_a*s_a + s_b*s_b)
    est = log(a/b)
    return a/b, exp(est-z*se), exp(est+z*se), erfc(abs(est)/(se*sqrt(2)))


def audit(d):
    m, p, q, f, o = (d["table"][x] for x in
                    ("monarchE", "PALLAS", "PENELOPE_B", "NATALEE", "DAWNA_A"))
    mf, pf, qf = m["final"], p["final"], q["final"]
    for ch, actual, label in [(m["chinese"], mf, "monarchE"),
                               (p["chinese"], pf, "PALLAS"),
                               (q["chinese"], qf, "PENELOPE-B")]:
        assert round(actual["idfs_hr_ci"][0], 2) != ch["idfs_hr"]
        print(f"{label}: domestic table HR {ch['idfs_hr']:.2f}; "
              f"same-time original iDFS HR {actual['idfs_hr_ci'][0]:.3f}")
    assert m["chinese"]["idfs_pct"] == mf["seven_year_idfs_pct"]
    assert p["chinese"]["idfs_pct"] == pf["idfs_pct"]
    assert q["chinese"]["os_hr"] == qf["os_hr_ci"][0]
    assert round(mf["idfs_hr_ci"][1], 2) == round(m["old42"]["hr_ci"][0], 2) == m["chinese"]["idfs_hr"]
    assert p["old"]["idfs_hr_ci"][0] == p["chinese"]["idfs_hr"]
    assert q["old"]["idfs_hr_ci"][0] == qf["ddfs_hr_ci"][0] == q["chinese"]["idfs_hr"]
    assert mf["os_p"] < mf["os_prespecified_boundary"]
    assert diff(mf["seven_year_idfs_pct"]) == Decimal("6.5")
    assert diff(mf["seven_year_os_pct"]) == Decimal("1.8")
    assert diff(mf["five_year_idfs_pct"]) == Decimal("6.6")
    assert diff(m["old54"]["idfs_pct"]) == Decimal("7.6")
    assert o["chinese"]["idfs_pct"] == o["initial"]["three_year_idfs_pct"]
    assert o["chinese"]["idfs_hr"] == o["initial"]["idfs_hr_ci"][0]
    print("monarchE: five-year landmark difference moves 7.6→6.6 pp across updates; "
          "final seven-year IDFS 6.5 pp and OS 1.8 pp.")
    print("DAWNA-A control row: same follow-up, landmark rates and HR.")

    k = f["five_year"]
    a, b, c = (k[x] for x in ("ITT", "N0", "N1_3"))
    digits = [diff(x["km_60mo_pct"]) for x in (a, b, c)]
    assert digits == [Decimal("4.5"), Decimal("5.7"), Decimal("4.4")]
    assert f["chinese"]["idfs_pct"] == a["km_60mo_pct"]
    print("NATALEE 5-year ITT/N0/N1-3 iDFS differences (pp):", *digits)
    for arm in ("risk_active", "risk_control"):
        z = [t - u - v for t, u, v in zip(a[arm], b[arm], c[arm])]
        assert len(z) == len(k["tab_time_months"]) == 14
        assert all(0 <= z[i+1] <= z[i] for i in range(len(z)-1))
        print(f"NATALEE {arm}, whole minus the two displayed nodal categories:", *z)
    assert [x-y-z for x,y,z in zip(a["events"],b["events"],c["events"])] == [0,1]
    crude = 100 * (b["events"][1]/b["risk_control"][0] - b["events"][0]/b["risk_active"][0])
    rr, lo, hi, pv = interaction(b["hr_ci"], c["hr_ci"])
    assert lo < 1 < hi
    print(f"NATALEE N0 crude event proportion difference: {crude:.6f} pp.")
    print(f"NATALEE N0/N1–3 approximate HR interaction: {rr:.8f} "
          f"(95% CI {lo:.8f}–{hi:.8f}), two-sided P={pv:.8f}.")
    assert f["six_year"]["os_alpha_allocated"] is False


def verify_extra(key, raw, data):
    if key == "monarchE_reg":
        p = json.loads(raw)["protocolSection"]
        assert p["designModule"]["designInfo"]["maskingInfo"]["masking"] == "NONE"
        assert p["armsInterventionsModule"]["armGroups"][1]["label"] == "Endocrine Therapy"
    elif key == "nata_reg":
        p = json.loads(raw)["protocolSection"]
        text = p["eligibilityModule"]["eligibilityCriteria"]
        for part in ("Anatomic Stage Group III", "Anatomic Stage Group IIB",
                     "Anatomic Stage Group IIA (subset)", "Only micrometastasis in SLN"):
            assert part in text
        eps = p["outcomesModule"]["primaryOutcomes"][0]["description"]
        for part in ("death (any cause)", "contralateral invasive BC", "using STEEP criteria"):
            assert part in eps
    elif key.startswith("nov_"):
        q = data["novelty"]["datasets"][key]
        norm = lambda v: re.sub(r"^(https?://)?(dx\.)?doi\.org/", "", v.strip().lower())
        rr = list(csv.DictReader(StringIO(raw.decode("utf-8-sig"))))
        common = {norm(x.get(q["column"]) or "") for x in rr}
        matches = sorted(common & {norm(x) for x in data["novelty"]["compared_dois"]})
        assert len(rr) == q["rows"] and matches == q["matches"]
        print(f"{key}: exact DOI matches {len(matches)}/{len(rr)}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", action="append", default=[], metavar="KEY=PATH")
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    audit(data)
    for eq in args.source:
        key, filename = eq.split("=", 1)
        raw = Path(filename).read_bytes()
        h = data["sources"][key]
        assert h["sha256"] == sha256(raw).hexdigest() and h["bytes"] == len(raw), key
        print(f"{key}: source byte count and SHA-256 verified.")
        verify_extra(key, raw, data)


if __name__ == "__main__":
    main()
