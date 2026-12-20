#!/usr/bin/env python3
"""Offline checks of published clinical aggregates. Standard library only."""
import json
from fractions import Fraction
from functools import lru_cache
from math import ceil, comb, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

D = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
Z = NormalDist().inv_cdf(0.975)
SCALES = ("identity", "log", "loglog", "logit")

def close_values(value, digits=6):
    return round(value, digits)

def dp_match(x, printed, half):
    return abs(x-printed) <= half + 1e-10

def floor95(p, low, high, scale):
    # Greenwood G >= (1-S)/(initial_n*S). Applying a chosen g(S),
    # Var(g(S))=[S*g'(S)]^2*G in the usual transformed Wald convention.
    # Bound the transformed report width from above using both rounding endpoints.
    s0, s1, l0, h1 = p/100-.005, p/100+.005, low/100-.005, high/100+.005
    if not 0 < l0 < h1 < 1 or low > p or p > high or low > high:
        return None
    fn, numerator = {
        "identity": (lambda x:x, s0*(1-s1)),
        "log": (log, (1-s1)/s1),
        "loglog": (lambda x:log(-log(x)), (1-s1)/(s1*log(s0)**2)),
        "logit": (lambda x:log(x/(1-x)), 1/(s1*(1-s0))),
    }[scale]
    v_max = (abs(fn(h1)-fn(l0))/(2*Z))**2
    return numerator/v_max

@lru_cache(maxsize=None)
def km(n):
    # Any right censoring before the first event and any tied integer event count.
    # No individual survival times or records are used.
    return frozenset({Fraction(1)} | {
        Fraction(r-d,r)*sub
        for r in range(1,n+1) for d in range(1,r+1) for sub in km(r-d)
    })

def shandong_cp(k,n):
    def bin_cdf(p,lo,hi):
        return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(lo,hi+1))
    def search(f, increasing):
        a,b=0.,1.
        for _ in range(80):
            m=(a+b)/2
            if (f(m) < .025) == increasing:
                a=m
            else:
                b=m
        return (a+b)/2
    return [100*k/n, 100*search(lambda p:bin_cdf(p,k,n), True) if k else 0.,
            100*search(lambda p:bin_cdf(p,0,k), False) if k<n else 100.]

def one_death_standard(n):
    s=1-1/n
    h=log(-log(s))
    se=sqrt(1/(n*(n-1)))/abs(log(s))
    return [100*s, 100*exp(-exp(h+Z*se)), 100*exp(-exp(h-Z*se))]

def main():
    ca=D["cancers"]
    out={}
    for endpoint, endpoints in ca["rows"].items():
        assert len(endpoints)==26 and len({row["row"] for row in endpoints})==26
        confirmed, comparisons, all_rows = [], {v:{s:0 for s in SCALES} for v in ("total","control","immune")}, []
        for r in endpoints:
            samples=r["sample"]
            assert all(samples[0][i]==samples[1][i]+samples[2][i] for i in range(2))
            v = r["estimate"]
            same = v[0]==v[2]
            if same:
                confirmed.append(r["row"])
            summary = {}
            for group, row, (_,n) in zip(comparisons, v, samples):
                tests = {s:floor95(*row,s) for s in SCALES}
                for name, value in tests.items():
                    if value is not None and value > n:
                        comparisons[group][name]+=1
                summary[group]={"n":n,"printed":row,"required_n_floor_unrounded":
                    {s:close_values(k) if k is not None else None for s,k in tests.items()},
                    "required_n_minimum_integer":{s:ceil(k) if k is not None else None for s,k in tests.items()}}
            all_rows.append({"row":r["row"],"identical_total_and_immune_triplet":same,"groups":summary})
        out[endpoint]={"n_rows":len(endpoints),"identical_triplets":len(confirmed),
                       "identical_row_names":confirmed,"width_test_failures":comparisons,
                       "rows":all_rows}
    assert out["os"]["identical_triplets"]==25 and out["efs"]["identical_triplets"]==0
    assert set(out["os"]["width_test_failures"]["immune"].values())=={25}
    assert set(out["os"]["width_test_failures"]["total"].values())=={0}
    assert set(out["os"]["width_test_failures"]["control"].values())=={0}
    assert set(out["efs"]["width_test_failures"]["immune"].values())=={0}
    assert all(row["identical_total_and_immune_triplet"] == all(
        k > row["groups"]["immune"]["n"] for k in row["groups"]["immune"]["required_n_minimum_integer"].values())
        for row in out["os"]["rows"])
    assert ca["cr_efs5_prose"][0]>ca["cr_efs5_prose"][2]
    assert ca["cr_efs5_table"]==out["efs"]["rows"][-3]["groups"]["immune"]["printed"]
    assert out["efs"]["rows"][-3]["groups"]["total"]["printed"] == [52,48,47]
    assert ca["os_stage_4s_event_and_sample"][0][0] != sum(x[0] for x in ca["os_stage_4s_event_and_sample"][1:])
    local=D["liang"]
    rows=[]
    for r in local["rows"]:
        num,den=r["crude"]
        p=100*num/den
        d=100-p
        triple=[(100+p)/2, d/sqrt(2), d/2]
        assert all(dp_match(x,y,.5) for x,y in zip(triple,r["reported"]))
        hits=sorted(i for i in km(r["group_n"]) if dp_match(100*float(i),r["reported"][0],.5))
        rows.append({"endpoint":r["endpoint"],"crude":close_values(p),"published":r["reported"],
                     "two_point_summary":[close_values(a) for a in triple],
                     "full_group_initial_n":r["group_n"],"first_event_upper":100*(1-1/r["group_n"]),
                     "ordinary_KM_matching_percentages":[close_values(100*float(x)) for x in hits]})
    assert rows[0]["ordinary_KM_matching_percentages"]==rows[3]["ordinary_KM_matching_percentages"]==[]
    assert all(a==b for a,b in local["control_os_pairs"])
    assert local["cog_attributed_two_year"]["efs_control_first"]==D["united_states"]["initial"]["efs"][::-1]
    assert local["cog_attributed_two_year"]["os_control_first"]==D["united_states"]["initial"]["os"][::-1]
    assert sum(D["united_states"]["mature"]["n"])==D["united_states"]["initial"]["n"]
    no=D["norway_t8"]
    assert local["discussion_five_year"]==[no["efs_5y"][0],no["os_5y"][0]]
    assert D["eu_lancet"]["n"]==no["arms"] and D["eu_lancet"]["primary_efs_3y"]==no["efs_3y"]
    assert D["nhsa_2024"]["randomized"]["efs5"]==no["efs_5y"] and D["nhsa_2024"]["randomized"]["os5"]==no["os_5y"]
    assert D["nhsa_2024"]["historical"]["n"]==ca["population"][1:][::-1]
    assert D["nhsa_2024"]["historical"]["efs5"]==ca["population_clinical"]["efs5_group_first"]
    assert D["nhsa_2024"]["historical"]["os5"]==ca["population_clinical"]["os5_group_first"]
    sh=D["shandong"]
    response=[]
    for label,n,k,printed in [
        ("overall ORR",33,20,sh["overall_confidence"]["orr"]),
        ("overall CRR",33,18,sh["overall_confidence"]["crr"]),
        ("bone-only ORR",27,17,sh["bone_only"]["orr"]),
        ("bone-only CRR",27,16,sh["bone_only"]["crr"]),
        ("all transplant ORR",29,17,sh["all_transplant"]["orr"]),
        ("all transplant CRR",29,15,sh["all_transplant"]["crr"]),
        ("single transplant ORR",23,13,sh["single"]["orr"]),
        ("single transplant CRR",23,12,sh["single"]["crr"]),
    ]:
        triple=shandong_cp(k,n)
        matches=[dp_match(x,y,.05) for x,y in zip(triple,printed)]
        assert matches==([False,True,True] if label=="single transplant CRR" else [True]*3), (label,triple,printed)
        response.append({"role":label,"k":k,"n":n,"printed":printed,"complete_exact_binomial_values":[close_values(a) for a in triple],"matching_printed_fields":matches})
    assert sh["post_end_body_cr"]+sh["post_end_body_vgpr"]==sh["post_end_response"]+1
    assert sh["post_end_abstract_cr"]+sh["post_end_body_vgpr"]==sh["post_end_response"]
    assert sh["bone_only"]["cr"]+sh["bone_only"]["vgpr"]==17
    assert sh["single"]["n"]+sh["tandem"]["n"]==29 and 12+sh["tandem"]["cr"]==15
    controls=[]
    for role,n,printed in [("all",sh["overall_n"],sh["os_km_total"]),
                           ("non-CR",sh["pre_maintenance_disease_n"],sh["os_km_noncr"])]:
        assert 100*(1-2/n) < printed[0]-.05
        hits=[r for r in range(2,n+1) if all(dp_match(x,y,.05) for x,y in zip(one_death_standard(r),printed))]
        controls.append({"role":role,"group_n":n,"published":printed,"unique_ordinary_loglog_first_risk_at_death":hits,
                         "raw_values":[[close_values(x) for x in one_death_standard(r)] for r in hits]})
    assert [x["unique_ordinary_loglog_first_risk_at_death"] for x in controls]==[[42],[28]]
    result={"status":"PASS","cancers_html_table2":out,
            "cancers_cross_text":{"immune_CR_5y_EFS_prose":ca["cr_efs5_prose"],"immune_CR_5y_EFS_table":ca["cr_efs5_table"],
            "stage_4s_table2_os_groups":ca["os_stage_4s_event_and_sample"]},
            "liang_aggregate_fingerprint":{"matching_positive_fields":15,"rows":rows},
            "clinical_estimand_labels":{"ANBL0032":D["united_states"],"HR-NBL1_IL2_randomization":D["eu_lancet"],
            "Norwegian_table_8":no,"HR-NBL1_historical":D["nhsa_2024"]["historical"]},
            "shandong_response":response,"shandong_ordinary_KM_positive_controls":controls}
    # Ordered response improvement in Table 4; CR is a separate binary endpoint.
    tab4 = ca["table4"]
    improved = {g:part["vgpr_to_cr"]+part["pr_to_cr"]+part["pr_to_vgpr"]
                for g,part in tab4.items()}
    cr_tab = {g:part["vgpr_to_cr"]+part["pr_to_cr"] for g,part in tab4.items()}
    def pearson_2x2(ka,na,kb,nb):
        p=(ka+kb)/(na+nb)
        z=(ka/na-kb/nb)/sqrt(p*(1-p)*(1/na+1/nb))
        return erfc(abs(z)/sqrt(2))
    ns = [tab4[x]["n"] for x in ("control","immune")]
    p_improved = pearson_2x2(improved["control"],ns[0],improved["immune"],ns[1])
    p_cr = pearson_2x2(cr_tab["control"],ns[0],cr_tab["immune"],ns[1])
    assert improved=={"control":39,"immune":64} and cr_tab=={"control":35,"immune":52}
    assert dp_match(p_cr,ca["table4_prose_p"],.0005)
    result["cancers_table4_positive_control"]={"ordered_improved":improved,"complete_response":cr_tab,
        "peer_2sided_pearson_P_for_improved":close_values(p_improved),
        "peer_2sided_pearson_P_for_CR":close_values(p_cr)}
    for endpoint in ("efs","os"):
        for row in out[endpoint]["rows"]:
            # Same order as inputs; the full formula results are summarized as
            # row-level minimum sample sizes and aggregate group test counts.
            row["groups"]={g: [r["n"],*r["required_n_minimum_integer"].values()] for g,r in row["groups"].items()}
        out[endpoint]["group_array_order"]=["printed n",*SCALES]
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))

if __name__=="__main__":
    main()
