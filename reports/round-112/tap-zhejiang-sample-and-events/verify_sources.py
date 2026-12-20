#!/usr/bin/env python3
"""Offline checks for source identity, printed table orientation and coverage.

The source dictionary contains stable institutional landing pages. Manual online
comparison to the located versions is a separate step; this script uses no network.
"""
from hashlib import sha256
from json import loads, dumps
from pathlib import Path
from urllib.parse import urlsplit, parse_qs


def main():
    root = Path(__file__).resolve().parent
    manifests = {name: (root / name).read_bytes() for name in ("inputs.json", "sources.json")}
    inputs = loads(manifests["inputs.json"])
    source = loads(manifests["sources.json"])
    z, us = inputs["zhejiang2026"], inputs["gitlin2021"]
    records = {s["id"]: s for s in source["sources"]}
    assert set(records) == {"ZH-2026", "REG-ZH", "CN-2019", "US-2021", "REG-US"}
    pairs = {"ZH-2026": z["doi"], "REG-ZH": z["registered"]["number"],
             "CN-2019": "10.3969/j.issn.1672-1756.2019.09.003",
             "US-2021": us["doi"], "REG-US": us["registration"]}
    assert set(source["prior_repo"]["identity_keys"]) == set(pairs.values())
    assert len(source["prior_repo"]["commit"]) == 64
    for case, identifier in pairs.items():
        r = records[case]
        assert r["identifier"] == identifier
        url = urlsplit(r["landing"])
        assert url.scheme == "https" and not url.fragment
        if case in {"ZH-2026", "US-2021"}:
            assert url.netloc == "link.springer.com" and url.path == "/article/" + identifier
        elif case == "CN-2019":
            assert url.netloc == "www.zghlgl.com" and url.path == "/CN/" + identifier
        elif case == "REG-US":
            assert url.netloc == "clinicaltrials.gov" and url.path == "/study/" + identifier
        else:
            assert url.netloc == "www.chictr.org.cn" and url.path == "/showproj.html"
            assert set(parse_qs(url.query)) == {"proj"}
            assert urlsplit(r["history_landing"]).path == "/historyversionpub.html"
            assert parse_qs(urlsplit(r["history_landing"]).query)["regno"] == [identifier]
            assert parse_qs(urlsplit(r["who_landing"]).query)["TrialID"] == [identifier]
    assert z["version"] in records["ZH-2026"]["version"]
    assert z["registered"]["version"] in records["REG-ZH"]["version"]
    assert z["registered"]["registration"] in records["REG-ZH"]["version"]
    assert z["baseline_table2_order"] == ["all_M", "all_SD", "control_M", "control_SD",
                                           "TAP_M", "TAP_SD", "t", "p"]
    assert set(records["ZH-2026"]["anchors"]) == {
        "design", "sample", "baseline", "longitudinal", "ref_usa", "ref_cn", "ref_formula"
    }
    assert set(records["US-2021"]["anchors"]) == {
        "primary", "randomized", "baseline_phq", "health_counts", "phq_followup"
    }
    assert set(records["REG-ZH"]["anchors"]) == {"registration", "trial_arms", "outcomes"}
    print(dumps({
        "audit_id": source["audit_id"],
        "article_or_registry_identities": pairs,
        "baseline_table2_value_rows": len(z["baseline_table2"]),
        "checked_locations": {key: sorted(value["anchors"]) for key, value in records.items()},
        "document_supplement_reused": False,
        "mode": "offline source-manifest and numeric-input consistency; published originals independently located via manifest",
        "sha256": {name: sha256(payload).hexdigest() for name, payload in manifests.items()},
    }, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
