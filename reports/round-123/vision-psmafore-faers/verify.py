"""Offline reconstruction from the published aggregate 2x2 tables."""
import json
import math
from pathlib import Path


def rounded(values):
    return tuple(f"{v:.2f}" for v in values)


def ci(point, variance):
    distance = 1.96 * math.sqrt(variance)
    return point*math.exp(-distance), point*math.exp(distance)


def main(data):
    for row in data["table6"]:
        a,b,c,d=row["abcd"]
        assert a+b==data["original"]["drug_reports"]==6266
        assert c+d==data["original"]["mcrpc_background_reports"]==73697
        odds_variance=1/a+1/b+1/c+1/d
        proportion_variance=1/a-1/(a+b)+1/c-1/(c+d)
        ror=(a/b)/(c/d)
        prr=(a/(a+b))/(c/(c+d))
        ror_intervals=ci(ror,odds_variance)
        prr_intervals=ci(prr,proportion_variance)
        printed_formula_intervals=ci(prr,odds_variance)
        assert rounded((ror,*ror_intervals))==rounded(row["ror"])
        assert rounded((prr,*prr_intervals))==rounded(row["prr"])
        assert rounded(printed_formula_intervals)!=rounded(prr_intervals)
        assert min(prr_intervals[0],printed_formula_intervals[0],ror_intervals[0],row["ebgm"][1])>1
        assert row["ic025"]>0
        print(row["term"],"ROR",*rounded((ror,*ror_intervals)),
              "PRR",*rounded((prr,*prr_intervals)),
              "PRR using printed variance",*rounded(printed_formula_intervals))


if __name__=="__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
