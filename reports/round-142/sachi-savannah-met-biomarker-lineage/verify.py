"""Offline checks of trial aggregate counts, precision and published subgroup rules."""
from decimal import Decimal, ROUND_HALF_UP
import json
from math import comb
from pathlib import Path
import sys


def pct(k, n):
    return 100*k/n


def exact95(k, n):
    def prob(p, lo, hi):
        return sum(comb(n, i)*p**i*(1-p)**(n-i) for i in range(lo,hi+1))
    def inverse(f, inc):
        lo, hi = 0., 1.
        for _ in range(60):
            mid = (lo+hi)/2
            if (f(mid)<.025) == inc:
                lo=mid
            else:
                hi=mid
        return 50*(lo+hi)
    lo=inverse(lambda p:prob(p,k,n), True) if k else 0.0
    hi=inverse(lambda p:prob(p,0,k), False) if k<n else 100.0
    return lo,hi


def rounded(v, decimals=0):
    return float(Decimal(str(v)).quantize(Decimal("1").scaleb(-decimals), rounding=ROUND_HALF_UP))


def point_candidates(n, display, places=0):
    return [k for k in range(n+1) if rounded(pct(k,n),places)==display]


def exact_display_candidates(n, tab):
    r,l,u=tab
    return [k for k in point_candidates(n,r) if tuple(rounded(p) for p in exact95(k,n))==(l,u)]


def main(d):
    a=d["sachi"]
    n0,n1=a["n_itt"]
    assert [p+q for p,q in zip(a["third_gen_naive_n"],a["third_gen_exposed_n"])]==[n0,n1]
    assert n0+n1==211
    assert a["latest_registry_actual_enrollment"]==216
    dcr=a["disease_control_local"]
    asserted=dcr["domestic_treated_pct_and_interval"]
    assert asserted[0] > asserted[2]+1
    assert point_candidates(n0,dcr["sponsor_treated_pct"]) == [94]
    assert point_candidates(n1,dcr["sponsor_control_pct"]) == [70]
    for k,n in [(94,n0),(70,n1)]:
        ci=exact95(k,n)
        print(f"SACHI DCR count-compatible {k}/{n} = {pct(k,n):.6f}%; CP {ci[0]:.6f}–{ci[1]:.6f}%")
    assert exact_display_candidates(n0,asserted)==[]
    assert [rounded(p) for p in exact95(94,106)]==[81,94]
    chosen=exact_display_candidates(n0,a["objective_response_local"]["domestic_treated_pct_and_interval"])
    assert chosen==[62]
    print(f"SACHI ORR control {chosen[0]}/{n0} = {pct(chosen[0],n0):.6f}%, CP {exact95(chosen[0],n0)}")
    print("SACHI interim ITT by generation ",a["third_gen_naive_n"],a["third_gen_exposed_n"],
          "and later registry actual",a["latest_registry_actual_enrollment"])

    s=d["savannah"]
    early=s["early"]
    assert early["high_n"]+early["lower_n"]+early["excluded_from_biomarker_groups_for_invalid_or_missing"]==early["all_n"]
    for lab in ["all","high","lower"]:
        n=early[f"{lab}_n"]
        v=early[f"{lab}_ORR_pct_and_interval"]
        print(f"SAVANNAH early {lab} n={n}, ORR candidates with exact CI / same display: {exact_display_candidates(n,v)}.")
    delta=round(early["cn26_high_PFS_months"][1]-early["early_sponsor_high_PFS_months"][1],2)
    assert delta==.5 and early["cn26_high_PFS_months"]==early["cn25_high_PFS_months"]
    print(f"SAVANNAH early-high lower PFS CI bound difference {delta:.1f} months.")

    latest=s["primary_publication"]
    n=latest["primary_efficacy_n"]
    assert latest["combination_treated"]+latest["monotherapy_treated"]==latest["actually_treated"]
    assert latest["cas_combination_n_included_in_primary"]+latest["cas_control_n_assigned"]==latest["randomized_cas"]
    assert n+latest["cas_control_n_assigned"]==105
    ihc,fish,union=[point_candidates(n,latest[f"primary_{k}_percent"])[0] for k in ("ihc","fish","union")]
    both=ihc+fish-union
    a_only,b_only=ihc-both,fish-both
    assert (ihc,fish,union,both,a_only,b_only)==(60,56,80,36,24,20)
    print(f"SAVANNAH primary n={n}: IHC={ihc}, FISH={fish}, both={both}, only counted for IHC={a_only}, only counted for FISH={b_only}.")
    inv=point_candidates(n,latest["primary_INV_ORR_pct"][0],1)
    bicr=point_candidates(n,latest["primary_BICR_ORR_pct"][0],1)
    assert (inv,bicr)==([45],[44])
    print(f"SAVANNAH primary response: investigator {inv[0]}/{n}, BICR {bicr[0]}/{n}.")
    reg=s["registry_2026"]
    assert reg["participant_flow_enrollment_PRF"]-reg["participant_flow_enrollment_RRF"]==1
    assert reg["target_ORR_investigator_n"]==n
    print("PASS: publicly reported aggregates; no patient-level inputs.")


if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    with path.open(encoding="utf-8") as f:
        main(json.load(f))
