#!/usr/bin/env python3
"""Check published aggregate counts and rounding without network access."""
import json
from decimal import Decimal
from pathlib import Path


def rounding_bin(s):
    x=Decimal(s)
    h=Decimal("0.5").scaleb(x.as_tuple().exponent)
    return x-h,x+h


def overlap(a,b):
    c,d=rounding_bin(a)
    p,q=rounding_bin(b)
    return max(c,p)<min(d,q)


def main(e):
    x,y=e["earlier"],e["later"]
    n=x["analyzed"]
    assert x["collected"]-x["excluded"]==n==sum(x["univariate_sup2_maintenance_yes_no"])==y["analyzed_mother"]
    assert [x["maintenance_prose"],sum(x["subregimen_prose"]),x["univariate_sup2_maintenance_yes_no"][0]]==[309,308,306]
    assert sum(y["groups"])==y["maintenance"]==309
    print("2023 maintenance counts: 309 stated, 308 sum, 306 in Supplementary Table 2")
    assert not overlap(x["figure4_pfs_p_graph"],x["figure4_pfs_p_text"])
    assert overlap(x["figure4_os_p_graph"],x["figure4_os_p_text"])
    for key in ("pfs","os"):
        g,t=x["figure4_"+key+"_p_graph"],x["figure4_"+key+"_p_text"]
        print(f"Figure 4 {key.upper()}: {rounding_bin(g)} graph versus {rounding_bin(t)} text; intersect={overlap(g,t)}")
    assert sum(x["high_dose_s2_yes_no"])==n
    assert x["high_dose_prose"]==222 and sum(x["high_dose_with_and_without_asct"])==x["high_dose_s2_yes_no"][0]==223
    assert x["five_year_pfs_and_os_pct"]==y["five_year_pfs_and_os_pct"]
    print("High-dose cytarabine: 222 stated; 223 in S2 and 51 + 172 in survival comparison.")


if __name__=="__main__":
    main(json.loads(Path(__file__).with_name("aggregate.json").read_text(encoding="utf-8")))
