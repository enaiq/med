#!/usr/bin/env python3
"""Independent enumeration of anonymous aggregate tables, no networking."""
from fractions import Fraction
from itertools import product
from json import loads, dumps
from math import comb, exp, log
from pathlib import Path

R = lambda x: round(float(x), 10)
Q = lambda x: Fraction(str(x))

def direction(x, n, name):
    rates = [Fraction(a,b) for a,b in zip(x,n)]
    if name=="last_highest": return rates[-1]>max(rates[:-1])
    if name=="first_highest": return rates[0]>max(rates[1:])
    if name=="first_lowest": return rates[0]<min(rates[1:])
    if name=="increasing": return rates[0]<rates[1]<rates[2]
    raise ValueError(name)

def fisher_exact(x, n):
    """Probability-ordering Freeman-Halton conditional exact two-sided p."""
    n0,n1,n2=n
    s=sum(x)
    observed=comb(n0,x[0])*comb(n1,x[1])*comb(n2,x[2])
    total=0
    for a in range(n0+1):
        for b in range(n1+1):
            c=s-a-b
            if 0<=c<=n2:
                w=comb(n0,a)*comb(n1,b)*comb(n2,c)
                if w<=observed:
                    total+=w
    return Fraction(total,comb(sum(n),s))

def check_3_by_2(d):
    n=d["group_sizes"]
    N=sum(n)
    row_data=d["clinical_rows"]
    w=Fraction(1,2000)
    windows={k:(Q(v["chi"])-w,Q(v["chi"])+w) for k,v in row_data.items()}
    res={k:{"Pearson":[],"Likelihood_ratio":[]} for k in row_data}
    tried=0
    for x in product(*(range(n_i+1) for n_i in n)):
        s=sum(x)
        if s in (0,N): continue
        tried+=1
        pear=sum((Fraction((v*N-n_i*s)**2, n_i*s*(N-s)) for v,n_i in zip(x,n)),Fraction(0))
        G=0.0
        for v,n_i in zip(x,n):
            for obs,num in ((v,n_i*s),(n_i-v,n_i*(N-s))):
                if obs: G+=2*obs*log(obs*N/num)
        for key,(lo,hi) in windows.items():
            for mode,stat in [("Pearson",pear),("Likelihood_ratio",G)]:
                if lo <= stat < hi:
                    p=fisher_exact(x,n)
                    p0 = Q(row_data[key]["p"])
                    res[key][mode].append({
                        "integer_candidate":list(x),
                        "statistic":R(stat),
                        "stated_direction_matches":direction(x,n,row_data[key]["direction"]),
                        "two_sided_probability_order_fisher":R(p),
                        "printed_fisher_p_matches":p0-w<=p<p0+w
                    })
    return tried,res

def rates(x,N):
    return [R(100*v/N) for v in x]

def percentage_denominators(x,p,Nmax=10000):
    return [n for n in range(max(1,x),Nmax+1) if Q(p)-Q(.5)<=Fraction(100*x,n)<Q(p)+Q(.5)]

def run(v):
    q,s,g,z,tr=(v[k] for k in ["qiao","song","guideline","zhang","trials"])
    n,r=check_3_by_2(q)
    assert n==66418
    assert all(not r["initial_metastasis"][k] for k in ["Pearson","Likelihood_ratio"])
    local=[x for x in r["locoregional_recurrence"]["Pearson"] if x["stated_direction_matches"]]
    distant=[x for x in r["distant_metastasis"]["Pearson"] if x["stated_direction_matches"] and x["printed_fisher_p_matches"]]
    assert len(local)==1 and not local[0]["printed_fisher_p_matches"]
    assert len(distant)==1 and distant[0]["integer_candidate"]==[12,15,22]
    n0=g["primary_allograft_n"]
    assert g["infection_controlled_n"]+g["allograft_removed_n"]==n0
    assert g["repeat_allograft_n"]+g["repeat_endoprosthesis_n"]==g["repeat_reconstruction_n"]
    assert g["repeat_allograft_infection_n"]+g["repeat_endoprosthesis_infection_n"]==g["repeat_infection_overall_n"]
    z_train=rates(z["train_fixed_N_n"],z["train"])
    z_valid=rates(z["validation_fixed_N_n"],z["validation"])
    z_train_match=[round(x,2)==y for x,y in zip(z_train,z["train_fixed_N_pct"])]
    z_valid_match=[round(x,2)==y for x,y in zip(z_valid,z["validation_fixed_N_pct"])]
    assert z_train_match==[True,True,True]
    assert z_valid_match==[True,False,True]
    assert round(z_valid[1],2)==64.68
    assert g["infection_bundle_cn"]==g["infection_bundle_en"]
    d_en=[percentage_denominators(x,p) for x,p in zip(q["group_sizes"],q["percent_en"])]
    return {
        "guide_reference_shifts": {str(d["cn"]):d["en"]-d["cn"] for d in g["refs_cn_en"]},
        "same_infection_bundle_published_twice": g["infection_bundle_cn"],
        "reference_infection_rates_pct":{
            "control_original_infection_over_all_60":R(100*g["infection_controlled_n"]/n0),
            "removed_over_all_60":R(100*g["allograft_removed_n"]/n0),
            "endoprosthesis_over_all_60":R(100*g["repeat_endoprosthesis_n"]/n0),
            "recurrence_over_all_41_second_reconstructions":R(100*g["repeat_infection_overall_n"]/g["repeat_reconstruction_n"]),
            "recurrence_over_24_second_allografts":R(100*g["repeat_allograft_infection_n"]/g["repeat_allograft_n"]),
            "recurrence_over_17_endoprosthesis_only":R(100*g["repeat_endoprosthesis_infection_n"]/g["repeat_endoprosthesis_n"])
        },
        "yu_original": {
            "recruitment_years":g["yu_primary_recruitment_span_years"],
            "public_followup_mean_months":g["yu_primary_follow_months_mean"],
            "public_followup_range_months":g["yu_primary_follow_months_bounds"],
            "mean_msts_pct":R(100*g["yu_primary_mean_msts_points"]/g["msts_points_max"])
        },
        "qiao": {
            "nondegenerate_tables":n,
            "ordinary_df2_pearson_tail_if_same_statistic":{k:R(exp(-row["chi"]/2)) for k,row in q["clinical_rows"].items()},
            "search_results":r,
            "reported_stratum_order":q["stratum_order"],
            "n":sum(q["group_sizes"]),
            "baseline_percentages_from_published_counts":rates(q["group_sizes"],sum(q["group_sizes"])),
            "per_english_percent_possible_integer_denominators":d_en,
            "common_denominators_for_english_percentages":sorted(set(d_en[0]).intersection(*d_en[1:]))
        },
        "song": {
            "dfs_point_to_lower_ci_gap_months":R(s["median_dfs_ci"][0]-s["median_dfs_months"]),
            "minimum_gap_under_independent_print_rounding_months":R((s["median_dfs_ci"][0]-.05)-(s["median_dfs_months"]+.5)),
            "os_positive_control_point_inside_own_interval":s["median_os_ci"][0]<=s["median_os_months"]<=s["median_os_ci"][1],
            "dfs_3_and_5_year_percentages":s["dfs_3_5_year_pct"]
        },
        "zhang_fixed_denominators":{
            "training_fixed_denominator_pct":z_train,
            "training_at_print_precision_matches":z_train_match,
            "validation_fixed_denominator_pct":z_valid,
            "validation_at_print_precision_matches":z_valid_match
        },
        "trial_analysis_axes":{
            "COG_initial":tr["INT0133_initial"],
            "COG_later":tr["INT0133_later"],
            "EURAMOS_registered_good_random_poor_random":[tr["EURAMOS_original"][k] for k in ["registered","good_response_randomized","poor_response_randomized"]],
            "EURAMOS_poor":tr["EURAMOS_poor_response"],
            "EURAMOS_registered":tr["EURAMOS_all_registry_2019"]
        }
    }

if __name__=="__main__":
    path=Path(__file__).with_name("source-values.json")
    print(dumps(run(loads(path.read_text(encoding="utf-8"))),ensure_ascii=False,indent=2))
