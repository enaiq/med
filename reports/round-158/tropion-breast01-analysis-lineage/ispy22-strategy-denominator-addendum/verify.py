"""Check published I-SPY2.2 counts without participant data."""
import json
import sys
from fractions import Fraction
from pathlib import Path


def main(d):
    m,c = d["mono"],d["combination"]
    n1,n2 = m["start_and_mitt"],c["start"]
    assert sum(m["pcr"]) == m["all_pcr"] and sum(c["pcr"]) == c["all_pcr"]
    def pc(k,n):
        return Fraction(100*k,n)
    all1,all2 = pc(m["all_pcr"],n1),pc(c["all_pcr"],n2)
    a1,a2 = pc(m["pcr"][0],n1),pc(c["pcr"][0],n2)
    assert [f"{float(x):.1f}" for x in (all1,all2)] == ["35.9","50.0"]
    assert [f"{float(x):.1f}" for x in (a1,a2)] == ["17.5","23.6"]
    assert m["quoted_A_ratio"] == [m["pcr"][0],n1]
    assert f"{float(a1):.1f}" != m["quoted_A_pct"]
    later = pc(sum(c["pcr"][1:]),n2)-pc(sum(m["pcr"][1:]),n1)
    assert all2-all1 == (a2-a1)+later
    print(f"Complete strategies: {float(all1):.7f}% / {float(all2):.7f}%; arm-start crude difference {float(all2-all1):.7f} pp.")
    print(f"After A: {float(a1):.7f}% / {float(a2):.7f}%; arm-start crude difference {float(a2-a1):.7f} pp.")
    print(f"From later stages: contribution {float(later):.7f} pp; exact additive equality holds.")
    print("OK")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        d = json.load(sys.stdin)
    else:
        d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(d)
