#!/usr/bin/env python3
"""Audit published aggregate numbers only; Python standard library."""
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def round_to(x, digits):
    return x.quantize(D("1").scaleb(-digits), rounding=ROUND_HALF_UP)


def p100(a, b, digits=2):
    return str(round_to(D(a) * 100 / D(b), digits))


def m2_interval(x, m, mode="sidak"):
    half = D(".0005")
    def calc(p):
        if mode == "bonferroni":
            return min(D(1), m * p)
        return 1 - (1 - p) ** m
    return calc(max(D(0), x - half)), calc(min(D(1), x + half))


def overlaps_printed(bounds, printed):
    half = D(".0005")
    return max(bounds[0], printed-half) <= min(bounds[1], printed+half)


def f(m, a):
    # S_2 upper bound for convex chord to top 5 and max for the rest.
    return m*a + (a-m)*(1-5*m)/4


def wis_check(q):
    m, a = [D(q[k])/100 for k in ("printed_largest_percent", "printed_largest_five_percent")]
    h = D(".0005")  # 0.05 percentage point, nearest 0.1 percentage point
    mlo, mhi, alo, ahi = m-h, m+h, a-h, a+h
    # On rectangle, derivative w.r.t. m is (10*m - 1 - A)/4;
    # derivative w.r.t. A is (1-m)/4.
    assert (10*mhi-1-alo)/4 < 0 and (1-mhi)/4 > 0
    ess_print_upper = D(q["printed_ess"])+D(".05")
    s2_max = f(mlo, ahi)
    ess_min = 1/s2_max
    necessary_a = (4/ess_print_upper + mlo*(1-5*mlo))/(1-mlo)
    assert ess_min > ess_print_upper
    # Tight positive control at nominal printed masses, on an n=61 vector:
    v = [m]+[D(".045")]*21+[D(0)]*(q["n"]-22)
    assert sum(v) == 1 and sum(v[:5]) == a
    assert sum(w*w for w in v) == f(m, a)
    x, y, z = map(D, q["points_policy_behavior_difference"])
    assert x-y == z
    assert p100(q["printed_ess"], q["n"], 1) == q["printed_ess_percent"]
    return {"s2_ceiling_rounding_favorable": str(s2_max),
            "ess_floor": str(round_to(ess_min, 8)),
            "ess_printed_rounding_upper": str(ess_print_upper),
            "ess_min_gap": str(round_to(ess_min-ess_print_upper, 8)),
            "necessary_min_top5_percent_if_ess_is_21_5_at_one_decimal": str(round_to(100*necessary_a, 6)),
            "nominal_mass_example_ess": str(round_to(1/f(m,a), 8)),
            "nominal_mass_example_top5_percent": str(100*a),
            "control_reconstructed_ess_percent": p100(q["printed_ess"], q["n"], 1),
            "control_weighted_mean_difference": str(x-y)}


def flow(c):
    counts = {}
    for k in ("dementia_fig1", "digital_med_fig2"):
        src = c[k]
        assert [sum(v) for v in src["initial_routes_active"]] == src["initial"][1:]
        assert [sum(v) for v in src["completed_routes_active"]] == src["completed"][1:]
        assert sum(a[0] for a in src["initial_routes_active"]) == sum(src["stage1_responders_active"])
        total_active = sum(src["initial"][1:])
        total_active_completers = sum(src["completed"][1:])
        responders = sum(src["stage1_responders_active"])
        complete_responder = sum(a[0] for a in src["completed_routes_active"])
        counts[k] = {"randomized": sum(src["initial"]), "completed": sum(src["completed"]),
                     "stage1_response": [responders, total_active],
                     "stage1_response_percent":p100(responders,total_active),
                     "stage1_active_routing_gap":total_active-sum(sum(seq) for seq in src["initial_routes_active"]),
                     "active_final_response_n_nonresponse_n":
                         [complete_responder, total_active_completers-complete_responder],
                     "active_final_response_percent": p100(complete_responder,total_active_completers)}
    a=c["dementia_fig1"]; b=c["digital_med_fig2"]; j=c["jmir"]
    assert j["body_initial"] == b["initial"] and j["body_completed"] == b["completed"]
    assert sum(j["abstract_initial"]) == j["abstract_total_recruited"]+1
    assert a["printed_methods_initial"] == [a["initial"][0]]+a["initial"][1:][::-1]
    observed=[p100(n,t) for n,t in zip(a["stage1_responders_active"], a["initial"][1:])]
    methods=[p100(n,t) for n,t in zip(a["stage1_responders_active"], a["printed_methods_initial"][1:])]
    assert observed == [str(n) for n in a["printed_supplement_response_percent"]]
    assert observed != methods
    reported_rt=b["printed_response_percent"]
    inv=[[k,n] for n in range(1,94) for k in range(n+1) if p100(k,n)==reported_rt]
    assert inv == [[43,67]] and counts["dementia_fig1"]["stage1_response"]==inv[0]
    t_resp,t_non=b["table1_responders_nonresponders"]
    assert t_resp+t_non==sum(b["completed"][1:])
    assert round_to(D(t_resp)/(t_resp+t_non),3)==D(b["printed_wis_r"])
    counts["reported_64_18_as_ordinary_fraction_denominator_at_most93"] = inv
    counts["dementia_supplement_rates_match_fig1_arm_order"] = observed
    counts["dementia_figure_numerators_for_methods_arm_order_would_be"] = methods
    counts["jmir_abstract_sum_vs_total"] = [sum(j["abstract_initial"]),j["abstract_total_recruited"]]
    counts["digital_med_table1_final"] = [t_resp,t_non]
    counts["digital_med_table1_final_response_percent"] = p100(t_resp,t_resp+t_non)
    return counts


def table(rows):
    out = {}
    for label,ap,p,al,ah,l,h,m in rows:
        ap,p,al,ah,l,h = map(D,[ap,p,al,ah,l,h])
        # Adj and nominal reverse for BOTH organizational partnership rows only.
        reversed_pair = ap < p and ah-al < h-l
        if reversed_pair:
            ap,p,al,ah,l,h = p,ap,l,h,al,ah
        sidak=m2_interval(p,m)
        bonf=m2_interval(p,m,"bonferroni")
        out[label] = {
            "as_printed_adjusted_lower_p_and_narrower_ci": reversed_pair,
            "after_organizational_pair_swap_nominal_p": str(p),
            "after_organizational_pair_swap_adjusted_p": str(ap),
            "after_organizational_pair_swap_nominal_ci_width": str(h-l),
            "after_organizational_pair_swap_adjusted_ci_width": str(ah-al),
            "sidak_assumed_family_size": m,
            "sidak_p_bounds_from_printed_nominal": [str(x) for x in sidak],
            "sidak_round_compatible": overlaps_printed(sidak,ap),
            "bonferroni_round_compatible": overlaps_printed(bonf,ap)
        }
    assert [k for k,x in out.items() if x["as_printed_adjusted_lower_p_and_narrower_ci"]] == [
        "partnership_low", "partnership_high"]
    assert all(out[k]["sidak_round_compatible"] for k in ("partnership_low","partnership_high",
                                                          "attendance_high","both_high"))
    assert not out["attendance_low"]["sidak_round_compatible"]
    return out


def eq5d_check(q):
    lower,upper=map(D,q["index_envelope"])
    results=[]
    for (n,mean,sd), (_,vas_mean,vas_sd) in zip(q["arms"],q["separate_vas_rows"]):
        mean=D(mean); sd=D(sd)
        min_printed_sd=sd-D(".005")
        # The mean exceeds the midpoint of the broad support. Its lower rounding
        # endpoint makes (upper-mu)*(mu-lower) maximal in its rounding interval.
        lo=mean-D(".005")
        assert lo >= (lower+upper)/2
        pop_bound=(upper-lo)*(lo-lower)
        cap_n=(D(n)/(n-1)*pop_bound).sqrt()
        cap_n2=(2*pop_bound).sqrt()
        assert cap_n2 < min_printed_sd
        m_100=D(vas_mean)-D(".005")
        v_bound=(D(n)/(n-1)*(100-m_100)*m_100).sqrt()
        assert D(vas_sd)+D(".005") < v_bound
        results.append({"n_as_printed": n, "mean_favorable_lower":str(lo),
                        "sd_as_printed_lower":str(min_printed_sd),
                        "max_sample_sd_at_n_as_printed":str(round_to(cap_n,8)),
                        "max_sample_sd_over_all_n_ge_2":str(round_to(cap_n2,8)),
                        "control_separate_vas_scale_bound_ok":True})
    # Conditional arithmetic check: a classical one-way ANOVA from the printed
    # aggregate means and sample SDs. F survival is closed-form when df1=2.
    n=[i[0] for i in q["arms"]]
    mu=[D(i[1]) for i in q["arms"]]
    sd=[D(i[2]) for i in q["arms"]]
    n_all=sum(n)
    g=sum(k*x for k,x in zip(n,mu))/n_all
    ssb=sum(k*(a-g)**2 for k,a in zip(n,mu))
    ssw=sum((k-1)*x*x for k,x in zip(n,sd))
    df=n_all-3
    def f_p(scale):
        f=(ssb/2)/(ssw*scale*scale/df)
        pp=(D(df)/(df+2*f))**(D(df)/2)
        return {"F":str(round_to(f,8)),"P":str(round_to(pp,8))}
    return {"scale_bounds":results,
            "conditional_classical_anova_as_printed":f_p(D(1)),
            "conditional_classical_anova_if_each_sd_divided_by_10":f_p(D(".1"))}


if __name__ == "__main__":
    q=json.loads((ROOT/"inputs.json").read_text())
    print(json.dumps({"wis":wis_check(q["wis"]), "participant_flow":flow(q),
                      "table4":table(q["table4"]), "baseline_eq5d":eq5d_check(q["eq5d_baseline"])}, indent=2,sort_keys=True))
