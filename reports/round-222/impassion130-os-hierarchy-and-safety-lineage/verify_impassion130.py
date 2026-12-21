"""Recheck printed adult group summaries, without network or individual data."""
from decimal import Decimal
import json
from pathlib import Path
import sys

def d(n):
    return Decimal(str(n))

def main(doc):
    assert doc["registry"] == "NCT02425891"
    vers = doc["os_versions"]
    assert [v["cutoff"] for v in vers] == ["2018-04-17", "2019-01-02", "2020-04-14"]
    for v, delta in zip(vers, ["9.5", "7.0", "7.5"]):
        itt, ic = v["itt"], v["icplus"]
        assert sum(itt["n"]) == 902 and sum(ic["n"]) == 369
        assert d(ic["median"][0]) - d(ic["median"][1]) == d(delta)
        assert itt["ci"][0] < 1 < itt["ci"][1]
        assert ic["ci"][1] < 1 and ic["hierarchy"] == "exploratory"
        print(v["cutoff"], "IC+ displayed median difference", delta, "months")
    assert d(vers[-1]["itt"]["p_printed"]) > d(vers[-1]["itt"]["alpha"])
    assert sum(vers[-1]["itt"]["events"]) == 666
    f = doc["pfs_positive_control"]
    p1,p2 = f["first_icplus"], f["update_icplus"]
    assert p1["cutoff"] < p2["cutoff"]
    assert d(p2["median"][1]) - d(p1["median"][1]) == d("0.3")
    s = doc["safety_early_alignment"]
    assert s["zh_header"] == s["ema_header_reordered"] == [452,438]
    ns = [s["zh_header"], s["updated_abstract_header"], s["final_header"]]
    assert [sum(n) for n in ns] == [890,890,890]
    assert len(set(map(tuple, ns))) == 3
    assert s["ema_cutoff"] < s["zh_caption_cutoff"] == doc["safety_translation"]["cutoff"]
    pairs = s["any_grade"]
    assert len(pairs) == 7 and len({r["key"] for r in pairs}) == 7
    matched = sum(a == b for r in pairs for a,b in zip(r["zh"],r["ema"]))
    assert matched == 14
    print("Safety arm denominators by version:", ns, "all-grade cell matches:", matched)
    neutro, neuro = s["grade34"]
    assert neutro["zh"] == neutro["earlier_ema"] == [37,36]
    assert neutro["later_origin"] == [38,36]
    assert neuro["zh"] == neuro["earlier_ema"] == neuro["later_origin"] == [25,12]
    t = doc["safety_translation"]
    a,b = t["row_1"], t["row_2"]
    assert a["zh"] == b["zh"] and a["original"] != b["original"]
    assert a["counts"] == [38,36] and b["counts"] == [22,16]
    print("Earlier / updated grade 3–4 neutropenia:", neutro["earlier_ema"], neutro["later_origin"])
    print("Updated two terms remain distinct; no count pooling.")

if __name__ == "__main__":
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
    MAIN_INPUT = globals().get("INPUT")
    data = json.loads(p.read_text(encoding="utf-8")) if MAIN_INPUT is None else MAIN_INPUT
    main(data)
