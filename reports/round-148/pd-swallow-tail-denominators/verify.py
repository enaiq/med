#!/usr/bin/env python3
"""R148: replay the published aggregate text, using only Python's standard library."""
import json
from fractions import Fraction as F
from math import erfc, sqrt


def shown(k, n, q):
    """Whole-count rate k/n displayed as q tenths of a percent (half up)."""
    return (2 * q - 1) * n <= 2000 * k < (2 * q + 1) * n


def cells(n, p, q_se, q_sp, q_acc):
    return [(p, n-p, tp, n-p-tn, p-tp, tn)
            for tp in range(p+1) if shown(tp, p, q_se)
            for tn in range(n-p+1) if shown(tn, n-p, q_sp)
            if shown(tp+tn, n, q_acc)]


def all_cells(n, rates):
    return [c for p in range(1, n) for c in cells(n, p, *rates)]


def frac(k, n):
    return str(F(k, n))


def full_row(c):
    p, n0, tp, fp, fn, tn = c
    return dict(p=p, n=n0, tp=tp, fp=fp, fn=fn, tn=tn,
                predicted_positive=tp+fp,
                accuracy=frac(tp+tn, p+n0),
                binary_auc=str((F(tp,p)+F(tn,n0))/2))


def kappa_check(n):
    """Every 2x2 reader table, fixed n; displayed kappa .80 and ordinary non-null Wald CI."""
    width = None
    witness = None
    feasible = 0
    ci_hits = 0
    for a in range(n+1):
        for b in range(n-a+1):
            for c in range(n-a-b+1):
                d = n-a-b-c
                r, s = a+b, a+c
                pe0 = r*s+(n-r)*(n-s)
                den = n*n-pe0
                if not den:
                    continue
                ko = (a+d)*n-pe0
                if not 159*den <= 200*ko < 161*den:
                    continue
                feasible += 1
                kap, q = ko/den, den/(n*n)
                gain = (((a+d)/n)-1)/(q*q)
                dr, dc = 2*s/n-1, 2*r/n-1
                g = (1/q+gain*(dr+dc), gain*dr, gain*dc, 1/q)
                p = (a/n,b/n,c/n,d/n)
                avg = sum(x*y for x,y in zip(p,g))
                se = sqrt(sum(x*(y-avg)**2 for x,y in zip(p,g))/n)
                span = 2*1.959963984540054*se
                if width is None or span < width-1e-12:
                    width, witness = span, (a,b,c,d)
                left, right = kap-span/2, kap+span/2
                ci_hits += .755 <= left < .765 and .825 <= right < .835
    return dict(n=n, candidate_tables=feasible, endpoint_candidates=ci_hits,
                min_95pct_wald_span=round(width,10), a_synthetic_minimizer=witness)


def main():
    vtrain = all_cells(112, (679,821,750))
    vtest = all_cells(48, (708,833,771))
    paired = [(a,b) for a in vtrain for b in vtest if a[0]+b[0]==80]
    assert len(paired) == 1
    a,b = paired[0]
    tt = all_cells(48, (833,958,896))
    lr_train = all_cells(112, (944,976,956))
    printed_positive = 60
    recovered_positive = a[2]+a[3]+b[2]+b[3]
    assert len(tt)==1 and not lr_train and recovered_positive==69
    raw_lower = 107/112
    raw_upper = 108/112
    primary = {
        "visual": {
            "candidate_cells_in_each_split": [len(vtrain),len(vtest)],
            "joint_confirmed_PD80": len(paired), "train":full_row(a),"test":full_row(b),
            "both": full_row(tuple(x+y for x,y in zip(a,b))),
            "printed_positive": printed_positive,
            "recovered_positive": recovered_positive,
            "difference":recovered_positive-printed_positive,
        },
        "logistic_regression": {
            "train_full_rows":len(lr_train),
            "train_n112_accuracy_integer_numerators_for_95_6": [k for k in range(113) if shown(k,112,956)],
            "train_nearest_accuracies_in_percent":[round(100*raw_lower,8),round(100*raw_upper,8)],
            "test":full_row(tt[0]),
            "test_deLong_p_from_printed_z_normal_only":round(erfc(2.241/sqrt(2)),9),
        },
        "kappa": kappa_check(160),
        "Schwarz_2014": {
            "retrospective_consensus_evaluable_n90":full_row((9,81,9,4,0,77)),
            "prospective_n19":full_row((10,9,8,1,2,8)),
            "retrospective_consensus_printed_pct":[100,95,96],
            "retrospective_include_uninterpretable_printed_pct":[100,90,91],
            "Gu_attributed_pct":[100,97,96],
            "non_PD_81_numerators_for_97_pct": [k for k in range(82) if (2*97-1)*81<=200*k<(2*97+1)*81]
        },
        "Chen_2025_vs_Wei_2024": {
            "chen_combined_auc":[.90,.88],
            "wei_combined_auc":[.865,.836],
            "chen_minus_wei":[round(.90-.865,6),round(.88-.836,6)],
            "minimum_chen_minus_wei_given_printing_precision":[.0295,.0385],
        },
    }
    assert primary["kappa"]["endpoint_candidates"]==0
    print(json.dumps(primary, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
