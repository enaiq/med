"""VESPER offline audit of publicly reported aggregate fields."""
import json
import sys
from decimal import Decimal
from pathlib import Path


def main(d):
    p = d["published_population"]
    itt, neo = sum(p["total_itt"]), sum(p["neoadjuvant"])
    assert p["randomized"] - itt == 7
    assert itt == 493 and neo == p["tcr_total_column"] == 437
    assert itt - neo == p["adjuvant_total"] == 56
    assert sum(a-b for a,b in zip(p["total_itt"], p["neoadjuvant"])) == 56
    cancer_death = [d["bladder_cancer_death_cumulative_" + a] for a in ("all", "neoadjuvant")]
    assert displayed_risk_differences_pp(cancer_death) == [13, 14]
    assert all(Decimal(a["ci"][1]) < 1 for a in cancer_death)
    assert Decimal(d["os_all"]["ci"][0]) < 1 < Decimal(d["os_all"]["ci"][1])
    all_pfs, ttp = d["pfs_all"], d["time_to_progression_all"]
    assert all_pfs["analysis"] == ttp["analysis"] == "total ITT"
    assert (all_pfs["percent"], all_pfs["hr"], all_pfs["p"]) == ([64,56],"0.77","0.066")
    assert (ttp["percent"], ttp["hr"], ttp["p"]) == ([69,58],"0.68","0.014")
    assert d["pfs_neoadjuvant"]["analysis"] == "neoadjuvant subgroup"
    print(f"randomized={p['randomized']}; total ITT={itt}; neoadjuvant={neo}; adjuvant={itt-neo}")
    print(f"5-year bladder-cancer death cumulative incidence displayed differences={displayed_risk_differences_pp(cancer_death)} pp")
    print(f"Fine–Gray upper limits={[a['ci'][1] for a in cancer_death]}; overall OS upper limit={d['os_all']['ci'][1]}")
    print("3-year total ITT PFS and TTP separated from neoadjuvant PFS")
    print("OK")


def displayed_risk_differences_pp(rows):
    return [a["percent"][1] - a["percent"][0] for a in rows]


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        d = json.load(sys.stdin)
    else:
        d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(d)
