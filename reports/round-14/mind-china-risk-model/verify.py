#!/usr/bin/env python3
"""Recompute from the published cells and documented pixels (Python 3 stdlib)."""
import json
import math
from pathlib import Path
from statistics import NormalDist

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
Z95 = NormalDist().inv_cdf(0.975)

def rnd(x):
    return x - .005, x + .005

def inter(i, j):
    if i is None or j is None:
        return None
    a, b = max(i[0], j[0]), min(i[1], j[1])
    return [a, b] if a <= b else None

def beta_hr(b, h):
    return inter(rnd(b), [math.log(v) for v in rnd(h)])

def magn(i):
    if i is None:
        return None
    return sorted(map(abs, i)) if i[0] * i[1] > 0 else [0, max(map(abs, i))]

def cox(row):
    key, b, hr, l, u, p = row
    z = abs(math.log(hr)) * 2 * Z95 / math.log(u / l)
    p0 = math.erfc(z / math.sqrt(2))
    l0, l1 = rnd(l)
    u0, u1 = rnd(u)
    n0, n1 = magn([math.log(v) for v in rnd(hr)])
    # Conservative envelope: vary HR and endpoints independently; no centering constraint.
    p_lo = math.erfc((n1 * 2 * Z95 / math.log(u0 / l1)) / math.sqrt(2))
    p_hi = math.erfc((n0 * 2 * Z95 / math.log(u1 / l0)) / math.sqrt(2))
    pi = [0., float(p[1:])] if p.startswith("<") else [float(p)-.0005, float(p)+.0005]
    return dict(row=key, beta=b, HR=hr, exp_beta=math.exp(b), beta_x_HR=beta_hr(b, hr),
                Wald_P=p0, printed_P=p, Wald_range=[p_lo, p_hi],
                Wald_compatible=inter(pi, [p_lo,p_hi]) is not None)

def figure_contrasts(fig):
    zero, hi = [fig["points"][key] for key in ("0","100")]
    e = fig["uncertainty_each"]
    return {k: {"point":100*(x-zero)/(hi-zero),
                "outer":[100*(x-zero-2*e)/(hi-zero+2*e),
                         100*(x-zero+2*e)/(hi-zero-2*e)]}
            for k,(x,_) in fig["contrasts"].items()}

def rh(r, age):
    if r is None or age is None:
        return None
    return [100*r[0]/(30*age[1]), 100*r[1]/(30*age[0])]

def nomogram_fit(fig):
    out = {}
    for name, model in D["scores"].items():
        a, ah = model[0]
        age_b = rnd(a)
        age_both = beta_hr(a, ah)
        shared = age_both
        betas, params = {}, {}
        for key, (b,h) in zip(fig, model[1:]):
            binary_both = magn(beta_hr(b,h))
            obs = fig[key]["outer"]
            if binary_both is None:
                shared = None
            elif shared is not None:
                shared = inter(shared, [100*binary_both[0]/(30*obs[1]),
                                        100*binary_both[1]/(30*obs[0])])
            B = rh(magn(rnd(b)), age_b)
            R = rh(binary_both, age_both)
            betas[key] = dict(point=100*abs(b)/(30*a), beta_only=B, beta_and_HR=R,
                              beta_compatible=inter(B, obs) is not None,
                              beta_HR_compatible=inter(R, obs) is not None)
            params[key] = binary_both
        witness = None
        if shared is not None:
            alpha = sum(shared)/2
            witness = {"age_beta":alpha}
            for key,V in params.items():
                obs = fig[key]["outer"]
                feasible = inter(V, [30*alpha*obs[0]/100, 30*alpha*obs[1]/100])
                b = sum(feasible)/2
                witness[key] = -b if key=="literacy" else b
        out[name] = dict(age=age_both, shared_age_beta=shared, contrasts=betas, common_witness=witness)
    return out

def total_x(fig, score):
    x0, x220 = [fig["total"][k] for k in ("0","220")]
    return x0 + (x220-x0)*score/220

def interpolate_probability(x, axis, event=True):
    """Monotone Cox log(-log S) scale between closest labelled ticks."""
    by_x = sorted((pos, pr) for pr,pos in axis["marks"])
    for (x0,p0),(x1,p1) in zip(by_x,by_x[1:]):
        if x0 <= x <= x1:
            s0,s1 = ((1-p0,1-p1) if event else (p0,p1))
            a,b = (math.log(-math.log(s)) for s in (s0,s1))
            eta = a + (b-a)*(x-x0)/(x1-x0)
            survive = math.exp(-math.exp(eta))
            return 1-survive if event else survive
    raise ValueError("Requested position lies outside the marked probability scale")

def screenshot_prob(p):
    x0,x1 = p["survival_0_x"],p["survival_1_x"]
    return (p["survival_point_x"] - x0)/(x1-x0)

def main():
    m, old = D["main_cohort"], D["patent_cohort"]
    base = m["baseline"]-m["prevalent"]-m["other_baseline"]
    flow = dict(eligible_2014=base, unexamined_or_dead=m["not_examined"]+m["dead"],
                paper_endpoint=base-m["not_examined"]-m["dead"],
                patent_table_as_difference=old["paragraph_0053_final_label"]-old["reported_lost"],
                observed_cases_pct=100*m["incident"]/m["analyzed"],
                patent_eligible_loss_pct=100*old["reported_lost"]/old["paragraph_0053_final_label"],
                patent_female_pct=100*old["female_total"]/old["table1_total"],
                patent_male_pct=100*(old["table1_total"]-old["female_total"])/old["table1_total"],
                matching_case_cells=sum(cv==pv for _,_,_,cv,pv in D["cross_version_counts"]),
                compared_case_cells=len(D["cross_version_counts"]),
                noncase_increases=[k for k,x,y,_,_ in D["cross_version_counts"] if y>x])
    assert flow["paper_endpoint"]==m["analyzed"] and flow["patent_table_as_difference"]==old["table1_total"]
    assert old["female_cases"]+old["female_noncases"]==old["female_total"]
    assert old["table1_cases"]+old["table1_noncases"]==old["table1_total"]
    assert round(flow["patent_male_pct"], 2)==old["female_total_printed_pct"]
    f,g = D["pixels"]["fig5"],D["pixels"]["patent_fig4"]
    fpts,gpts = figure_contrasts(f),figure_contrasts(g)
    fit = nomogram_fit(fpts)
    assert [k for k,v in fit.items() if v["shared_age_beta"] is not None] == ["S5_ordinary_cox"]
    assert all(not v["beta_HR_compatible"] for v in fit["table2_main"]["contrasts"].values())
    assert type(fit["S5_ordinary_cox"]["common_witness"]) is dict
    f_score = 50 + sum(v["point"] for v in fpts.values())
    f_x = total_x(f, f_score)
    f_event = interpolate_probability(f_x,f["four_year_event"])
    app = D["pixels"]["sup_fig_s2"]
    app_surv = screenshot_prob(app)
    assert .56 < f_event < .58 and abs(f_event - (1-app_surv)) < .005
    edu = fpts["literacy"]
    a,e = [beta_hr(*b) for b in D["scores"]["table2_main"][:2]]
    agegap = 8
    rank = {"profiles":"78 illiterate versus 86 literate, all other variables equal",
            "fig5_point_difference":edu["point"] - 100*agegap/30,
            "fig5_outer_range":[p - 100*agegap/30 for p in edu["outer"]],
            "table2_logHR_difference":abs(D["scores"]["table2_main"][1][0])-agegap*D["scores"]["table2_main"][0][0],
            "table2_logHR_outer_range":[-e[1]-agegap*a[1], -e[0]-agegap*a[0]]}
    assert rank["fig5_outer_range"][0] > 0 > rank["table2_logHR_outer_range"][1]
    pkeys = ["illiteracy","single_widowed","stroke","unbalanced_diet","hearing_problem"]
    pat = {}
    for exercised in (0,1):
        keys = pkeys + ["exercise_1"]*exercised
        sco = 50 + sum(gpts[k]["point"] for k in keys)
        sco_lo = 49 + sum(gpts[k]["outer"][0] for k in keys)
        sco_hi = 51 + sum(gpts[k]["outer"][1] for k in keys)
        x = total_x(g, sco)
        # Age contribution allowed ±1 point; total-score and probability axes each ±2 px.
        axis_pad = 2*g["uncertainty_each"]
        wide = [total_x(g,sco_hi)+axis_pad,total_x(g,sco_lo)-axis_pad]
        outer = [interpolate_probability(xx,g["three_year_survival"],False) for xx in wide]
        pat[str(exercised)] = dict(points=sco,px=x,survival=interpolate_probability(x,g["three_year_survival"],False),outer_with_pixel_error=outer)
        assert outer[1] < .85
    su = D["pixels"]["patent_fig5"]
    tables = {}
    for key in ("table2_univariable","table2_adjusted","s3_univariable","s3_adjusted"):
        rows = [cox(x) for x in D[key]]
        tables[key] = dict(rows=rows, exp_disjoint=[a["row"] for a in rows if a["beta_x_HR"] is None],
                           wald_disjoint=[a["row"] for a in rows if not a["Wald_compatible"]])
    assert "single_widowed" in tables["table2_adjusted"]["wald_disjoint"]
    assert "ad8_ge_2" in tables["s3_adjusted"]["exp_disjoint"]
    assert "balanced_diet" in tables["s3_univariable"]["wald_disjoint"]
    print(json.dumps(dict(flow=flow, fig5=fpts, fit=fit, rank_reversal=rank,
                 figure5_vs_S2=dict(points=f_score,figure5_x=f_x,fig5_4y_event=f_event,
                   S2_4y_survival=app_surv,S2_4y_event=1-app_surv),
                 patent_fig4=dict(contrasts=gpts,case_by_exercise=pat),
                 patent_fig5=dict(survival=screenshot_prob(su),marriage_input=su["printed_marriage_input"]),
                 table_checks=tables), indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
