#!/usr/bin/env python3
"""Recompute scale, shared crude population, cross-source and model-unit checks."""
import argparse
from decimal import Decimal as D
from hashlib import sha256
from html import unescape
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
S = json.loads((HERE / "source-values.json").read_text(), parse_float=D, parse_int=D)
scale = S["units"]["count_scale"]
factor = scale * S["units"]["crude_rate_per"]
e = S["units"]["table_1_half_print_unit"]
em = D(".00005")

def pop(n, r):
    return [(n-e)*factor/(r+e), (n+e)*factor/(r-e)]

def overlap(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1])

def aslist(a,n=0):
    return [round(float(v), n) for v in a]

def verify_native(raw):
    manifest = json.loads((HERE / "sources.json").read_text())
    for name, info in manifest["raw_snapshots"].items():
        assert sha256((raw / name).read_bytes()).hexdigest() == info["sha256"], name
    s = (raw / "modprev2024.html").read_text()
    def plain(html):
        return re.sub(r"\s+", "", unescape(re.sub(r"<[^>]*>", "", html)))
    tab = [plain(z).replace("～","~").replace("−","-").replace("（","(").replace("）",")")
           for z in re.findall(r"<table\b[^>]*>.*?</table>", s,flags=re.I|re.S)]
    text = plain(s)
    assert any("42.40(35.30~50.74)" in t and "113.90(92.58~138.23)" in t and "4.14~6.21" in t for t in tab), len(tab)
    p = next(t for t in tab if "42.40(35.30~50.74)" in t)
    for a in S["table_1"].values():
        for point, lo, hi in a:
            expect = f"{point:.2f}({lo:.2f}~{hi:.2f})"
            assert expect in p, expect
    for row in S["table_2"]["values"]:
        numbers = "".join(f"{v:.4f}" for v in row)
        assert any(numbers in t for t in tab), numbers

    for marker in ("50.74","10.20043/j.cnki.MPM.202401015","113.90million","0.92个百分点"):
        assert marker in text, marker
    downstream = plain((raw / "li2026.xml").read_text())
    for val in (S["abstracts"]["standardized_mortality_rate"]+
                 S["abstracts"]["standardized_daly_rate"]):
        assert f"{val:.2f}" in downstream, val
    assert (raw / "modprev2024.pdf").read_bytes().startswith(b"%PDF-")
    # CAST's PDF fonts encode the body non-semantically; exact transcription
    # checked separately by rendering its seven original pages (see report).

def audit():
    pops, endpoint, totals, scales, follow = {}, [], {}, {}, {}
    cross = []
    for group, records in S["table_1"].items():
        d,dr,b,br = records
        pp = pop(d[0],dr[0]),pop(b[0],br[0])
        common = [max(x[0] for x in pp),min(x[1] for x in pp)]
        assert common[0] <= common[1]
        pops[group] = aslist(common)
        for metric, ic, ir in (("deaths",d,dr),("DALYs",b,br)):
            lo,hi = common
            for name,i in [("lower",1),("upper",2)]:
                implied = pop(ic[i],ir[i])
                as_count = [lo*(ir[i]-e)/S["units"]["crude_rate_per"],
                            hi*(ir[i]+e)/S["units"]["crude_rate_per"]]
                endpoint.append({"year_sex":group,"metric":metric,"bound":name,
                  "count_printed":int(ic[i]*scale),"crude_rate_printed":float(ir[i]),
                  "implied_population_range":aslist(implied),"point_population_range":aslist(common),
                  "count_needed_if_common_population":aslist(as_count),
                  "fixed_denominator_compatible":overlap(implied,common)})
    abs_ = S["abstracts"]
    for metric,pos,key in [("deaths",0,"deaths"),("DALYs",2,"daly")]:
        v=[int(S["table_1"][f"{y}_t"][pos][0]*scale) for y in (1990,2019)]
        totals[metric]=v
        scales[metric]={x:[float(D(z)/a) for z,a in zip(v,abs_[f"{x}_{key}"])] for x in ("cn","en")}
    for metric,k in [("mortality","standardized_mortality_rate"),("DALY","standardized_daly_rate")]:
        follow[metric]=S["downstream_li_2026"][metric] == abs_[k]
    Wang=S["wang_2023_table_1_tobacco_2019"]
    for label,ma,wang in zip(S["columns"],S["table_1"]["2019_t"],Wang["values"]):
        iscount="count" in label
        u,v=(factor/S["units"]["crude_rate_per"],Wang["count_scale"]) if iscount else (D(1),D(1))
        for bound,m,w in zip(S["each"],ma,wang):
            a,b=(m-e)*u,(m+e)*u
            c,d=(w-D(".05"))*v,(w+D(".05"))*v
            cross.append({"field":label,"bound":bound,"ma":float(m*u),"wang":float(w*v),
                "printing_precision_intervals_overlap":max(a,c)<=min(b,d)})
    model=[]
    for label,y,m in zip(S["table_2"]["rows"],S["table_2"]["fig_5_display_ymax"],S["table_2"]["values"]):
        mse,rmse,mae,p=m
        need=100*(mae-em)/(p+em)
        model.append({"row":label,"assumed_observation_cap_from_figure_5":int(y),
          "literal_pct_required_observed_max_at_least":round(float(need),3),
          "pct_lower_bound_at_observation_cap":round(float(100*(mae-em)/y),6),
          "MAPE_as_a_fraction_implied_harmonic_y":round(float(mae/p),6),
          "MAPE_if_fraction_shown_as_percent":round(float(100*p),3),
          "literal_pct_compatible_with_fig_5_range":need<=y,
          "MSE_RMSE_rounding_agrees":max(mse-em,(rmse-em)**2)<=min(mse+em,(rmse+em)**2)})
    triples={(a["year_sex"],a["metric"],a["bound"]) for a in endpoint if not a["fixed_denominator_compatible"]}
    assert triples=={("1990_m","deaths","upper"),("2019_f","deaths","upper"),("2019_t","deaths","lower")}
    assert [(a["field"],a["bound"]) for a in cross if not a["printing_precision_intervals_overlap"]]==[("deaths_count","lower")]
    assert all(not a["literal_pct_compatible_with_fig_5_range"] and a["MSE_RMSE_rounding_agrees"] for a in model)
    assert all(follow.values())
    return {"as_table_1_header_totals_1990_2019":totals,"table_1_over_abstract_ratios":scales,
            "point_population_ranges_persons":pops,"all_24_UI_endpoints":endpoint,
            "comparison_2019_tobacco_Wang_all_12_values":cross,"table_2_six_model_tests":model,
            "Li_2026_standardized_rates_reproduce":follow}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--raw-dir", type=Path)
    args=p.parse_args()
    if args.raw_dir:
        verify_native(args.raw_dir)
    print(json.dumps(audit(),ensure_ascii=False,indent=2))
