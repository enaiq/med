"""Offline verification from published aggregate rows and symbolic thresholds."""
from decimal import Decimal, ROUND_HALF_UP
import json
from math import comb
from pathlib import Path
import sys


def display(k, n, places=0):
    d=Decimal(100*k)/Decimal(n)
    return float(d.quantize(Decimal("1").scaleb(-places), rounding=ROUND_HALF_UP))


def as_printed(x, places=0):
    return float(Decimal(str(x)).quantize(Decimal("1").scaleb(-places), rounding=ROUND_HALF_UP))


def interval(k, n, lvl):
    tail=(1-lvl/100)/2
    def f(lo, hi, increases):
        l,u=0.,1.
        for _ in range(60):
            m=(l+u)/2
            q=sum(comb(n,j)*m**j*(1-m)**(n-j) for j in range(lo,hi+1))
            if (q<tail)==increases:
                l=m
            else:
                u=m
        return 50*(l+u)
    lower=0. if k==0 else f(k,n,True)
    upper=100. if k==n else f(0,k,False)
    return lower,upper


def candidates(n, pct, printed_ci, level=95, places=0):
    return [k for k in range(n+1) if display(k,n,places)==pct and
            [as_printed(x,places) for x in interval(k,n,level)]==printed_ci]


def in_ann(intensity, fraction, copies):
    return (intensity==3 and fraction>=90) or copies>=10


def in_asco_literal(intensity, fraction, copies):
    return intensity==3 or fraction>=90 or copies>10


def main(d):
    s=d["publication_signatures"]
    assert s["ca"]["sequence"]==s["tlcr"]["sequence"]
    print("Shared reported sequence (point, CI confidence level, lower, upper):",s["ca"]["sequence"])
    t=d["aggregate_benchmarks"]
    t1=t["SAVANNAH 2022 WCLC same cutoff"]["groups"]
    chosen={key:candidates(g["n"],g["display_pct"],g["ci"]) for key,g in t1.items()}
    assert chosen=={"all":[62],"high":[53],"lower":[7]}
    t2=t["SAVANNAH 2025 formal primary efficacy"]
    inv=candidates(t2["n"],t2["display_pct"],t2["ci"],places=1)
    assert inv==[45] and inv[0]==t2["count"]
    wrong=s["ca"]["sequence"][2]
    for n in [t1["high"]["n"],t2["n"]]:
        assert candidates(n,wrong[0],wrong[2:],wrong[1])==[]
    print("SAVANNAH matched endpoints (exact binomial CI):")
    for k,n,level in [(62,193,95),(53,108,95),(7,77,95),(45,80,95),(7,17,80)]:
        lo,hi=interval(k,n,level)
        print(f"  {k}/{n}={100*k/n:.6f}%; exact {level}% CI {lo:.6f}–{hi:.6f}%.")

    oc=t["ORCHARD 2021 early control"]
    assert candidates(oc["n"],oc["display_pct"],oc["ci"],oc["ci_level"])==[7]
    assert candidates(oc["n"],oc["display_pct"],oc["ci"],95)==[]
    correct_display=t1["high"]["display_pct"]-t1["lower"]["display_pct"]
    mixed_display=wrong[0]-t1["lower"]["display_pct"]
    assert (correct_display,mixed_display,mixed_display-correct_display)==(40,47,7)
    print(f"Displayed high-minus-lower differences: early same lock {correct_display} pp; cross-version printed {mixed_display} pp.")

    matrix=[]
    for row in d["threshold"]["synthetic"]:
        name,intensity,fraction,copies,a,b=row
        result=(in_ann(intensity,fraction,copies),in_asco_literal(intensity,fraction,copies))
        assert result==(a,b)
        matrix.append(result)
        print(f"Paper logic {name}: original={a}, literal guideline={b}.")
    assert sum(a!=b for a,b in matrix)==3
    print("PASS: published aggregates and synthetic logical counterexamples; no patient-level inputs.")


if __name__=="__main__":
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    with p.open(encoding="utf-8") as f:
        main(json.load(f))
