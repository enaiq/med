"""Recompute only public adult CONTACT-03 and TiNivo-2 aggregate checks."""
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json
import sys


def percent(numerator, denominator):
    assert 0 <= numerator <= denominator
    return Decimal(numerator) * 100 / Decimal(denominator)


def pair_percent(values, denominators):
    return [percent(n, d) for n, d in zip(values, denominators, strict=True)]


def rounded(values):
    return [int(x.quantize(Decimal("1"), rounding=ROUND_HALF_UP)) for x in values]


def main(data):
    c, t, s = data["contact"], data["tinivo"], data["source"]
    randomized, safety = c["randomized"], c["safety"]
    assert sum(randomized) == 522 <= c["screened"]
    assert sum(safety) == 518
    assert [n - t for n, t in zip(randomized, safety, strict=True)] == [1, 3]
    pfs, os = c["pfs"], c["os"]
    assert sum(pfs["events"]) == 337 and sum(os["events"]) == 176
    assert s["cn_media"]["os_as_months"] == os["events"]
    assert s["cn_media"]["pfs_months"] == pfs["median_months"]
    assert s["cn_media"]["orr_pct"] == c["orr_pct_asco"]
    assert os["median_months"] == [25.7, None]
    assert rounded(pair_percent(pfs["events"], randomized)) == pfs["published_event_pct"]
    assert rounded(pair_percent(os["events"], randomized)) == os["published_event_pct"]
    for key, trial, counts, den, shown in (
        ("CONTACT SAE", c, "sae", safety, s["cross_paper"]["contact_sae_pct"]),
        ("CONTACT AE leading to death", c, "ae_leading_to_death", safety, s["cn_consensus"]["fatal_ae_pct"]),
        ("CONTACT ASCO all-cause grade 3–4 AE", c, "asco_all_cause_grade_3_4_ae", safety, c["asco_all_cause_grade_3_4_pct"]),
        ("TiNivo SAE", t, "sae", t["safety"], s["cross_paper"]["tinivo_sae_pct"]),
    ):
        rates = pair_percent(trial[counts], den)
        assert rounded(rates) == shown
        print(f"{key}: " + " / ".join(f"{r:.6f}%" for r in rates))
    assert s["cn_consensus"]["sae_pct"] == s["cross_paper"]["contact_sae_pct"]
    n = sum(t["randomized"])
    assert n == 343 and sum(t["safety"]) == 339
    elapsed = date.fromisoformat(s["cn_consensus"]["received"]) - date.fromisoformat(s["tinivo_lancet"]["epub"])
    assert elapsed.days == 125
    print(f"CONTACT randomized={sum(randomized)}, safety={sum(safety)}, PFS events={sum(pfs['events'])}, OS events={sum(os['events'])}")
    print(f"TiNivo previous immediate ICI: {t['immediate_prior_ici']}/{n} = {percent(t['immediate_prior_ici'], n):.6f}%")
    print(f"Days from TiNivo online publication to Chinese consensus receipt: {elapsed.days}")


if __name__ == "__main__":
    if "INPUT" in globals():
        main(INPUT)
    else:
        fn = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
        main(json.loads(fn.read_text(encoding="utf-8")))
