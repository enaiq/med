#!/usr/bin/env python3
"""Verify published aggregate endpoint and reconstruction arithmetic. Python stdlib, offline."""
import json
from math import erfc, exp, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

ND = NormalDist()


def logit(p):
    return log(p / (1 - p))


def logistic(x):
    return 1 / (1 + exp(-x))


def logit_se(r, f):
    return sqrt(1 / r + 1 / f)


def arm_rate(r, f):
    return r / (r + f)


def normal_nodes(n=1600, bound=9.0):
    """Composite Simpson weights for expectation over a standard normal."""
    assert n > 0 and n % 2 == 0
    h = 2 * bound / n
    out = []
    for i in range(n + 1):
        z = -bound + h * i
        k = 1 if i in (0, n) else (4 if i % 2 else 2)
        out.append((z, h * k * exp(-z*z/2) / (3 * sqrt(2*pi))))
    assert abs(sum(w for _, w in out) - 1.0) < 1e-12
    return out


def transported_posterior(r, f, log_or, or_se, margins):
    """Independent normal aggregate-likelihood fit, flat priors on log-odds.
    This is an explicit reconstruction, not a claim about unavailable Stan code.
    """
    alpha, alpha_se = log(r/f), logit_se(r, f)
    baselines = [(alpha + z * alpha_se, w) for z, w in normal_nodes()]
    grid = [(a, logistic(a), w) for a, w in baselines]
    nd = normal_nodes(140, 8.0)
    mean = sum(wa * wb * (logistic(a + log_or + or_se*z) - p)
               for a, p, wa in grid for z, wb in nd)

    def cdf(d):
        accum = 0.0
        for a, p, w in grid:
            x = p + d
            if x >= 1:
                accum += w
            elif x > 0:
                z = (logit(x) - a - log_or) / or_se
                accum += w * erfc(-z / sqrt(2)) / 2
        return accum

    def quantile(prob):
        lo, hi = -1.0, 1.0
        for _ in range(46):
            m = (lo + hi) / 2
            if cdf(m) < prob:
                lo = m
            else:
                hi = m
        return (lo + hi) / 2

    return {"baseline": arm_rate(r, f), "mean": mean,
            "cri95": (quantile(.025), quantile(.975)),
            "tail": {m: cdf(m) for m in margins}}


def wald_rd(r0, f0, r1, f1):
    p0, p1 = arm_rate(r0, f0), arm_rate(r1, f1)
    delta = p0 - p1
    se = sqrt(p0*(1-p0)/(r0+f0) + p1*(1-p1)/(r1+f1))
    z = ND.inv_cdf(.975)
    return delta, (delta-z*se, delta+z*se)


def main(d):
    a = d["anchor_zh"]
    final, initial = d["prima"]["final"], d["prima"]["initial"]
    arms = final["arms"]
    all_n = sum(v["randomized_analysis_n"] for v in arms.values())
    events = sum(v["ttnlt_first_events_new_treatment_or_prior_death"] for v in arms.values())
    assert sum(initial["treated_counts_RCHOP_RCVP_RFCM"]) == 1193
    assert initial["entered_randomization_process"] - initial["removed_death_during_randomization"] == all_n == 1018
    assert sum(v["extension_consent_n"] for v in arms.values()) == 607
    assert sum(v["safety_n"] for v in arms.values()) == 1009
    assert a["prima_median_followup_years"] == 9.8 and final["median_followup_years_from_randomization"]["all"] == 9.0
    assert a["prima_observation_printed_median_ttnlt_years"] == arms["observation"]["median_ttnlt_years"]
    assert round(100*(1-arms["observation"]["ttnlt_first_events_new_treatment_or_prior_death"]/
                      arms["observation"]["randomized_analysis_n"]), 1) == a["prima_observation_printed_percent"]
    combined_upper_if_2l_subset = events - final["combined_documented_second_line_after_progression"]
    assert combined_upper_if_2l_subset == 43
    print(f"PRIMA cutoff {final['cutoff']}; ITT={all_n}; TTNLT first events={events}; "
          f"conditional pre-treatment deaths upper bound across both arms={combined_upper_if_2l_subset}")
    for name, v in arms.items():
        n = v["randomized_analysis_n"]
        e = v["ttnlt_first_events_new_treatment_or_prior_death"]
        raw = n - e
        loose = raw + v["all_cause_deaths"]
        conditional = raw + min(v["all_cause_deaths"], combined_upper_if_2l_subset)
        print(f"  {name}: complement {raw}/{n} = {100*raw/n:.6f}%; "
              f"year-10 KM={v['ttnlt_km_year10_percent']}%; "
              f"unrecorded treatment algebraic envelope={raw}..{loose}"
              f" (conditional same-cutoff second-line subset: {raw}..{conditional}); "
              f"progressive-disease deaths/all deaths="
              f"{100*v['progressive_disease_deaths']/v['all_cause_deaths']:.6f}%")

    rel, mod = d["relevance"]["initial"], d["reanalysis"]
    (r0, f0), (r1, f1) = mod["relevance_r_n_by_group"]
    assert [r0, r1] == rel["orr_investigator_week120"]
    assert [r0+f0, r1+f1] == rel["n"]
    misses = rel["orr_investigator_unevaluated_or_missing_week120"]
    assert [f0,f1] == [x+y for x,y in zip(misses, rel["orr_investigator_pd_or_death_week120"])]
    assert sum(rel["r_chemo_mix_n"]) == rel["n"][1]
    assert [round(100*x/rel["n"][1]) for x in rel["r_chemo_mix_n"]] == a["relevance_rchemo_mix_percent"]
    assert d["relevance"]["year6"]["pfs_percent"] == a["relevance_pfs_year6_percent"]
    estimate, (lo, hi) = wald_rd(r0, f0, r1, f1)
    log_or = log(r0*f1/(r1*f0))
    or_se = sqrt(logit_se(r0, f0)**2 + logit_se(r1, f1)**2)
    assert lo < -.07 < hi and -.12 < lo
    print(f"RELEVANCE week-120 investigator direct RD {100*estimate:.6f} pp "
          f"[{100*lo:.6f}, {100*hi:.6f}], logOR {log_or:.9f}, SE {or_se:.9f}")
    lat_lo = r0/(r0+f0) - (r1+misses[1])/(r1+f1)
    lat_hi = (r0+misses[0])/(r0+f0) - r1/(r1+f1)
    print(f"  logical latent-response sensitivity bounds with published unevaluated/missing counts: "
          f"[{100*lat_lo:.6f}, {100*lat_hi:.6f}] pp")

    a0, b0 = mod["prima_CVP_as_printed_r_n"]
    a1, b1 = mod["prima_RCHOP_r_n"]
    assert [a1+b1, a0+b0] == initial["treated_counts_RCHOP_RCVP_RFCM"][:2]
    d0, d1 = mod["duhrsen"]["r_n"]
    assert round(100*d0/(d0+d1), 1) == mod["duhrsen"]["reported_orr_percent"]
    assert d0+d1 == mod["duhrsen"]["response_subset"]
    out = {}
    for key, rs, fs in (("prima_post_induction", a0+a1, b0+b1),
                         ("duhrsen_24mo_post_maintenance", d0,d1)):
        q = transported_posterior(rs, fs, log_or, or_se, mod["margins"])
        out[key] = q
        l, h = q["cri95"]
        print(f"{key} ({rs}/{rs+fs}), mean {100*q['mean']:.6f} pp, 95% CrI "
              f"[{100*l:.6f}, {100*h:.6f}] pp, "
              + ", ".join(f"P(RD<{100*m:g}pp)={100*v:.9g}%" for m,v in q["tail"].items()))
        assert round(100*q["mean"]) == mod["printed"][key]["mean_pp"]
        assert [round(100*l),round(100*h)] == mod["printed"][key]["cri95_pp"]
    assert out["prima_post_induction"]["tail"][-.07] < .0001
    tail = out["duhrsen_24mo_post_maintenance"]["tail"][-.07]
    assert .00245 < tail < .00249
    assert out["duhrsen_24mo_post_maintenance"]["tail"][-.12] < .0001
    printed = float(mod["printed"]["duhrsen_24mo_post_maintenance"]["left_tail_at_7"].rstrip("%"))/100
    draws = mod["draw_settings_as_printed"]["iterations"]-mod["draw_settings_as_printed"]["warmup"]
    print(f"Dührsen: reconstructed/printed={tail/printed:.4f}; "
          f"expected below -7pp at reconstructed tail ≈{draws*tail:.2f} of {draws}; "
          f"raw 50k tail grid spacing={100/draws:.4f} percentage points")


if __name__ == "__main__":
    payload = (json.load(sys.stdin) if len(sys.argv)>1 and sys.argv[1]=="-"
               else json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
    main(payload)
