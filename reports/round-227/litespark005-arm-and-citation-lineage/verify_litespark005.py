"""Check group-level public bookkeeping for LITESPARK-005."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import sys


def pct(n, d):
    assert 0 <= n <= d
    return Decimal(n) * 100 / Decimal(d)


def rnd(x, places):
    return x.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def main(e):
    d = e["study"]["randomized"]
    a = e["analyses"]
    s = e["references"]
    assert sum(d) == 746
    cn = s["cn"]
    assert cn["name_in_same_sentence"] != e["study"]["arms"][0]
    assert cn["triple"] == [a["ia2"]["pfs"][0], a["ia2"]["os"][0], a["ia2"]["orr"][0]]
    assert a["ia2"]["os"][0] == a["fa"]["os"][0] and a["ia2"]["os"][1] != a["fa"]["os"][1]
    assert a["ia1"]["orr"] == a["nejm_first_orr"]
    assert "Pal" in cn["bib"][str(cn["inline"]["KEYNOTE-146"])]
    assert "Lee" in cn["bib"][str(cn["inline"]["CONTACT-03"])]
    f = a["fda_confirmed"]
    meas = f["denominator_measurable"]
    assert [x+y for x, y in zip(f["complete"], f["partial"], strict=True)] == f["counts"]
    assert all(0 < b <= r for b, r in zip(meas, d, strict=True))
    full = [pct(k, n) for k, n in zip(f["counts"], d, strict=True)]
    measurable = [pct(k, n) for k, n in zip(f["counts"], meas, strict=True)]
    assert [float(rnd(x, 1)) for x in full] == a["ia1"]["orr"]
    assert [float(rnd(x, 1)) for x in measurable] == f["approval_summary_one_decimal"]
    assert [int(rnd(x, 0)) for x in measurable] == f["table_integer_percent"]
    possible = [k for k in range(d[0]+1) if float(rnd(pct(k, d[0]), 1)) == a["ia2"]["orr"][0]]
    assert possible == [85]
    p = a["fda_label_pfs_count"]
    assert [x+y for x, y in zip(p["progressive_disease"], p["death"], strict=True)] == p["total"]
    print(f"Randomized: {d[0]} / {d[1]} = {sum(d)}")
    print(f"Early response with randomized denominators: {full[0]:.6f}% / {full[1]:.6f}%")
    print(f"Early response with measurable baseline: {measurable[0]:.6f}% / {measurable[1]:.6f}%")
    print(f"At 22.7% and n={d[0]}, compatible integer response count: {possible}")
    print(f"FDA PFS events from progression and death: {p['total'][0]} / {p['total'][1]}")
    print("Chinese numeric triple matches LBA88 IA2 belzutifan; neighbor references matched to titles.")


if __name__ == "__main__":
    if "INPUT" in globals():
        main(INPUT)
    else:
        path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("evidence.json")
        main(json.loads(path.read_text(encoding="utf-8")))
