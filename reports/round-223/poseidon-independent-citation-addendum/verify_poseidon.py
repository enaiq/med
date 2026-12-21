"""Offline check of POSEIDON published adult aggregate values."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import sys

def dec(x):
    return Decimal(str(x))

def one_decimal(num, den):
    return (dec(num)*100/dec(den)).quantize(Decimal("0.1"), ROUND_HALF_UP)

def main(e):
    assert e["trial_id"] == "NCT03164616"
    assert [x["n"] for x in e["arms"]] == [338,338,337]
    assert sum(x["n"] for x in e["arms"]) == 1013
    os = e["os"]
    assert [x["cutoff"] for x in os] == ["2021-03-12","2022-03-11","2023-08-24"]
    assert [x["hr"] for x in os] == [0.77,0.75,0.76]
    assert [x["median"][1] for x in os] == [11.7,11.7,11.6]
    assert e["chinese1"]["os_itt_hr"] == os[1]["hr"]
    o = e["orr"]
    n = o["n"]
    assert n == [335,332] and o["arm_itt_n"] == [338,337]
    for k,target_gap in [("predefined_unconfirmed","12.9"),("post_hoc_confirmed","14.4")]:
        counts = o[k]["counts"]
        expected = list(map(dec,o[k]["printed"]))
        r = [one_decimal(x,y) for x,y in zip(counts,n)]
        assert r == expected and r[0]-r[1] == dec(target_gap)
        print(k, f"{counts[0]}/{n[0]}={r[0]}%; {counts[1]}/{n[1]}={r[1]}%; displayed difference {target_gap} pp")
    c = o["post_hoc_confirmed"]["counts"]
    on_itt = [one_decimal(x,y) for x,y in zip(c,o["arm_itt_n"])]
    assert on_itt == [dec("38.5"),dec("24.0")]
    assert e["chinese2"]["printed_pair"] == o["post_hoc_confirmed"]["printed"]
    print("Alternative randomized denominators (arithmetic only):", ", ".join(map(str,on_itt)))
    print("Distinct overall survival release versions:", ", ".join(str(x["hr"]) for x in os))

if __name__ == "__main__":
    p = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    data = globals().get("INPUT")
    main(json.loads(p.read_text(encoding="utf-8")) if data is None else data)
