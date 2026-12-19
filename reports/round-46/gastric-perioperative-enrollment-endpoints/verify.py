#!/usr/bin/env python3
"""Check the public aggregate inputs and conditional Fisher sensitivity in R46.

Examples:
    python3 verify.py
    python3 verify.py --source astrum_latest=astrum_reg.json
"""
import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
import io
import json
from math import comb
from pathlib import Path
import re


def fisher(active, control):
    x, n = active
    y, m = control
    k = x + y
    weights = {z: comb(n, z) * comb(m, k - z)
               for z in range(max(0, k - m), min(n, k) + 1)}
    d = sum(weights.values())
    right = sum(w for z, w in weights.items() if z >= x)
    both = sum(w for w in weights.values() if w <= weights[x])
    return Fraction(right, d), Fraction(both, d)


def pct_integer(num, den):
    return int((Decimal(num * 100) / den).quantize(Decimal("0"), rounding=ROUND_HALF_UP))


def assert_close_decimal(x, y):
    assert abs(Decimal(str(x)) - Decimal(str(y))) < Decimal("0.00000000001")


def audit(d):
    a, m, z = d["astrum"], d["matterhorn"], d["dante"]
    c = a["contemporaneous"]
    ic = c["investigator_cps5"]
    ci = c["bicr"]
    assert a["source_history"][0]["primary"].startswith("Three-year EFS")
    assert a["source_history"][1]["primary"].startswith("EFS assessed by IRRC")
    assert a["publication"]["primary"].startswith("Investigator-assessed EFS")
    assert a["publication"]["enrolled_itt"] == ic["randomized"]
    assert sum(a["publication"]["enrolled_itt"]) == 588
    ci_med, inv_med = map(lambda x: Decimal(str(x)), (ci["median"][1], ic["median"][1]))
    assert ci_med - inv_med == Decimal("16.1")
    assert 1 - Decimal(str(ci["hr_ci"][0])) == Decimal(".33")
    assert a["publication"]["efs_definition"] == [
        "progression", "local or distant recurrence", "other new malignancies", "death"]
    print("ASTRUM-006: BICR minus investigator control median EFS = 16.1 months.")
    print("ASTRUM-006: 1 - 0.67 = 0.33, composite EFS endpoint.")

    n = sum(m["FAS"])
    assert n == 948 and sum(m["asia_region"]) == 180 and sum(m["asia_race"]) == 193
    assert_close_decimal(sum(m["asia_region"])/n, 180/948)
    assert_close_decimal(sum(m["asia_race"])/n, 193/948)
    assert [sum(z) for z in zip(m["asia_region"], m["other_regions"])] == m["FAS"]
    assert [sum(z) for z in zip(m["asia_EFS"]["events"], m["non_asia_EFS"]["events"])] == m["all_EFS"]["events"]
    assert m["OS"]["interim"]["p"] > m["OS"]["interim"]["prespecified_p"]
    assert m["OS"]["final"]["p"] < m["OS"]["final"]["prespecified_p"]
    print(f"MATTERHORN enrolled in Asia: {sum(m['asia_region'])}/{n} "
          f"({100*sum(m['asia_region'])/n:.4f}%); Asian race: "
          f"{sum(m['asia_race'])}/{n} ({100*sum(m['asia_race'])/n:.4f}%).")
    print("MATTERHORN regional EFS events close to ITT in both arms.")
    print("MATTERHORN OS crosses the stipulated threshold at final, not interim.")

    na, nb = z["randomized_phase_II"]
    pa, pb = z["local_percent"]
    candidates = [(i, h) for i in range(na + 1) for h in range(nb + 1)
                  if pct_integer(i, na) == pa and pct_integer(h, nb) == pb]
    assert candidates == [tuple(x) for x in z["rounding_witnesses"]]
    for i, h in candidates:
        right, both = fisher([i, na], [h, nb])
        print(f"DANTE candidate {i}/{na} vs {h}/{nb}: "
              f"one-sided Fisher {float(right):.9f}; two-sided {float(both):.9f}")
        assert float(both) > .05
    assert sum(round(float(fisher([i, na], [h, nb])[0]), 3)
               == z["jco_exploratory_one_sided_p"] for i, h in candidates) == 1


def audit_optional(key, b, d):
    if key in ("astrum_latest", "mat_reg", "dante_reg"):
        p = json.loads(b)["protocolSection"]
        primary = p["outcomesModule"]["primaryOutcomes"][0]
        if key == "astrum_latest":
            assert p["statusModule"]["lastUpdatePostDateStruct"]["date"] == "2022-06-06"
            assert "independent radiological review committee" in primary["description"]
            assert "assessed by the investigator" in p["outcomesModule"]["secondaryOutcomes"][0]["description"]
        elif key == "mat_reg":
            places = p["contactsLocationsModule"]["locations"]
            for country, count in d["matterhorn"]["asia_registry_location_counts"].items():
                assert sum(x["country"] == country for x in places) == count
        else:
            assert "Event free survival" in primary["measure"]
            assert "central reference pathologist" in p["outcomesModule"]["secondaryOutcomes"][0]["description"]
    elif key.startswith("nov_"):
        q = d["public_novelty"]["datasets"][key]
        rr = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        norm = lambda x: re.sub(r"^(https?://)?(dx\.)?doi\.org/", "", x.strip().lower())
        matches = sorted({norm(row.get(q["column"]) or "") for row in rr}
                         & {norm(x) for x in d["public_novelty"]["DOIs"]})
        assert q["rows"] == len(rr)
        assert q["matches"] == matches
        print(f"Prior-list scan {key}: {len(rr)} CSV rows; {len(matches)} exact DOI matches.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", action="append", default=[], metavar="KEY=FILE")
    args = p.parse_args()
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    audit(data)
    for user_arg in args.source:
        key, f = user_arg.split("=", 1)
        b = Path(f).read_bytes()
        s = data["sources"][key]
        assert (s["sha256"], s["bytes"]) == (sha256(b).hexdigest(), len(b)), key
        print(f"{key}: byte count and SHA-256 verified.")
        audit_optional(key, b, data)


if __name__ == "__main__":
    main()
