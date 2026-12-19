#!/usr/bin/env python3
"""Reproduce the FOWARC provenance checks from published aggregate results."""
from argparse import ArgumentParser
from csv import DictReader
from hashlib import sha256
from io import StringIO
import json
from math import erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist
from urllib.parse import unquote
from urllib.request import Request, urlopen

Z95 = NormalDist().inv_cdf(.975)

def p2(z):
    return erfc(abs(z) / sqrt(2))

def se(ci, transform):
    lo, hi = ci
    return (transform(hi) - transform(lo)) / (2 * Z95)

def wald_summary(estimate, ci):
    return sqrt(ci[0] * ci[1]), p2(log(estimate) / se(ci, log))

def combine(studies, transform, inverse, null):
    terms = [(transform(r["hr"]), 1 / se(r["ci"], transform)**2) for r in studies]
    total = sum(w for _, w in terms)
    m = sum(x*w for x,w in terms) / total
    s = total**-.5
    return (inverse(m), (inverse(m-Z95*s), inverse(m+Z95*s)), (m-null)/s,
            p2((m-null)/s), [100*w/total for _,w in terms])

def rounding_dfs(studies, h=.005):
    """Bound the z for a log-HR fixed-effect reconstruction using interval arithmetic."""
    terms = []
    for r in studies:
        a,b = r["ci"]
        wm = (2*Z95 / log((b+h)/(a-h)))**2
        wx = (2*Z95 / log((b-h)/(a+h)))**2
        bm,bx = -log(r["hr"]+h), -log(r["hr"]-h)
        products = [w*z for w in (wm,wx) for z in (bm,bx)]
        terms.append((wm, min(products), max(products)))
    lo, hi = sum(t[1] for t in terms), sum(t[2] for t in terms)
    zmax = max(abs(lo),abs(hi)) / sqrt(sum(t[0] for t in terms))
    return zmax, p2(zmax)

def get(url):
    req = Request(url, headers={"User-Agent":"Mozilla/5.0"})
    with urlopen(req, timeout=22) as stream:
        return stream.read(15_000_000)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--catalogs", action="store_true", help="Recheck public DOI catalogs")
    ap.add_argument("--check-files", action="store_true", help="Check original-source SHA-256s")
    args=ap.parse_args()
    d=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    meta=d["meta"]
    assert meta["figure_reference_hr"]==0 and meta["correct_no_effect_hr"]==1
    assert meta["adjacent_rr_figure_reference"]==1
    for k in ("hr","ci","p_string"):
        assert meta["text"][k]==meta["reproduced_in_primary_discussion"][k]
    src=meta["text"]
    s=se(src["ci"],float)
    print("2017 printed summary, raw HR normal-Wald P: null=0 %.9g; null=1 %.9f" %
          (p2(src["hr"]/s),p2((src["hr"]-1)/s)))
    raw=combine(meta["studies"],float,float,1)
    logged=combine(meta["studies"],log,exp,0)
    bound=rounding_dfs(meta["studies"])
    print("2017 reconstructed raw HR: HR, CI, z, P, weights",raw)
    print("2017 reconstructed log HR: HR, CI, z, P, weights",logged)
    print("2017 rounding envelope: |z| <= %.9f; P >= %.9f" % bound)
    assert abs(logged[0]-.8860621354)<1e-8 and logged[1][1]>1 and bound[1]>.05
    assert p2(src["hr"]/s)<.0005 and .03<p2((src["hr"]-1)/s)<.05

    f=d["primary"]; e=d["editorial"]
    assert sum(f["randomized_itt"])==495 and sum(f["modified_itt"])==483
    assert sum(f["evaluable_2016"])==475
    assert sum(f["surgery_figure1"])==f["surgery_appendix_total"]==445
    assert sum(f["surgery_results"])==442
    assert f["fig2b_risk"]["day_0"]==f["randomized_itt"]
    assert f["fig2b_risk"]["day_365"][0]>max(f["surgery_figure1"][0],f["surgery_results"][0])
    print("2019 random / modified / 2016 evaluable / surgery (figure / results):",
          f["randomized_itt"],f["modified_itt"],f["evaluable_2016"],
          f["surgery_figure1"],f["surgery_results"])
    print("2019 Fig 2B risk day 0 / day 365:",f["fig2b_risk"])

    assert sum(f["dfs_events"])==131 and sum(f["os_deaths"])==61
    for k,r in f["outcome_3y"].items():
        assert r["text_logrank_p"]!=r["fig_logrank_p"]
        print("2019",k,"text/Fig. 2 P:",r["text_logrank_p"],r["fig_logrank_p"])
    r=f["os_b_vs_a"]; a=wald_summary(r["fig_hr"],r["ci"]); b=wald_summary(r["results_hr"],r["ci"])
    c=f["os_c_vs_a_control"]
    print("2019 B vs A OS CI geometric centre %.8f; Wald P figure HR %.8f, text HR %.8f" %
          (a[0],a[1],b[1]))
    print("2019 C vs A OS control (printed p / implied geometric centre / approx p):", c["p"], *wald_summary(c["hr"],c["ci"]))
    assert round(a[0],3)==r["fig_hr"] and abs(a[1]-r["p"])<.002
    assert abs(b[1]-r["p"])>.1

    for k in ("DFS","LR","OS"):
        r=f["outcome_3y"][k]
        mapped=[r["percent"][f["arms"].index(arm)] for arm in e["arms"]]
        print("Editorial (B,A,C) %:",k,"2019 mapped",mapped,"printed",e["outcome_3y"][k]["percent"])
        if k != "LR":
            assert mapped==e["outcome_3y"][k]["percent"]
            assert r["text_logrank_p"]==e["outcome_3y"][k]["p"]
        else:
            assert mapped==[7,8,8.3] and e["outcome_3y"][k]["percent"]==[8,7,8.3]
            assert e["outcome_3y"][k]["p"]==e["outcome_3y"]["DFS"]["p"]
            assert e["outcome_3y"][k]["p"] not in (r["fig_logrank_p"],r["text_logrank_p"])

    a=d["age_posthoc"]
    assert [x+y for x,y in zip(a["no_preoperative_rt"],a["preoperative_rt"])]==a["reported_avail"]
    assert sum(a["reported_avail"])==416
    assert a["late"]==a["republished_late_in_ame"]
    assert a["late"]["OS"]["ci"]==a["late"]["DFS"]["ci"]
    assert a["late"]["OS"]["p"]==a["late"]["DFS"]["p"]
    for key in ("OS","DFS"):
        x=a["late"][key]
        print("2024 late-onset %s (HR, bounds, printed P / geometric centre / Wald p):" % key,
              x["hr"],x["ci"],x["p"],*wald_summary(x["hr"],x["ci"]))
    early=a["early"]["DFS"]
    print("2024 early-onset DFS contrast reversal, chemotherapy/RT (HR and CI):",
          1/early["hr"],[1/v for v in early["ci"][::-1]])

    rg=d["registry"]
    assert rg["narrative_arm_count"]!=len(rg["actual_arm_keys"])
    assert rg["primary_measure"].startswith("3-year") and rg["primary_timeframe"]=="2 years"
    assert rg["first_enrollment_in_primary"]<rg["first_posted"]
    print("Registry",rg["first_enrollment_in_primary"],rg["first_posted"],rg["last_posted"],
          rg["primary_measure"],rg["primary_timeframe"])
    print("10-year source (separate data cut):",d["followup_10y"])

    if args.catalogs:
        for name,x in d["novelty"]["catalogs"].items():
            blob=get(x["url"])
            rows=list(DictReader(StringIO(blob.decode("utf-8-sig"))))
            if not rows or x["field"] not in rows[0]:
                raise ValueError("Missing expected column in "+name)
            hits=sorted({doi for row in rows for doi in d["novelty"]["candidates"]
                         if doi.lower() in unquote(row[x["field"]] or "").lower()})
            print("Catalog",name,len(rows),sha256(blob).hexdigest(),"matches",hits)
    if args.check_files:
        for key, row in d["source_locator"].items():
            for obj in (row,row.get("xml",{}),row.get("machine",{})):
                if "sha256" in obj:
                    digest=sha256(get(obj["url"])).hexdigest()
                    print("Source",key,digest,"frozen bytes" if digest==obj["sha256"] else "current bytes differ")
                    if digest!=obj["sha256"]:
                        raise ValueError("Source differs from the frozen copy: "+key)

if __name__=="__main__":
    main()
