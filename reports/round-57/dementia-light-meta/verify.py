"""Reproduce all Figure 1 outcomes, solve unique displayed-row permutation, and run bounded sensitivities."""
import itertools
import json
import math
from datetime import date
from pathlib import Path

d = json.loads(Path(__file__).with_name("inputs.json").read_text())
Z95 = 1.959963984540054
def q(a):
    return round(a,8)

def standardized(x):
    m1,sd1,n1,m0,sd0,n0=x
    N=n1+n0
    pooled_sd=math.sqrt(((n1-1)*sd1**2+(n0-1)*sd0**2)/(N-2))
    hedges_g=(m1-m0)/pooled_sd*(1-3/(4*N-9))
    # Cochrane statistical methods as implemented in RevMan 5 (p.3).
    variance=N/(n1*n0)+hedges_g**2/(2*(N-3.94))
    se=math.sqrt(variance)
    return hedges_g,variance,(hedges_g-Z95*se,hedges_g+Z95*se)

def round_rows(w,y,lo,hi):
    return round(w,1),round(y,2),round(lo,2),round(hi,2)

def metaanalysis(labels, source=d["forest_left_fields"]):
    ys=[standardized(source[k]) for k in labels]
    g=[x[0] for x in ys];v=[x[1] for x in ys]
    w=[1/u for u in v]
    def weighted(g,w):
        return sum(y*p for y,p in zip(g,w))/sum(w)
    FE=weighted(g,w)
    Q=sum(a*(b-FE)**2 for a,b in zip(w,g))
    df=len(g)-1
    coef=sum(w)-sum(a*a for a in w)/sum(w)
    tau2=max(0,(Q-df)/coef) if coef else 0
    I2=max(0,1-df/Q) if Q and df else 0
    wr=[1/(u+tau2) for u in v]
    se=1/math.sqrt(sum(wr))
    result=weighted(g,wr)
    ci=[result-Z95*se,result+Z95*se]
    zero_ok=ci[0]<=0<=ci[1]
    return {"labels":labels,"n":[sum(source[k][i] for k in labels) for i in (2,5)],
            "SMD":q(result),"SE":q(se),"CI95":list(map(q,ci)),
            "unadjusted_two_sided_P":q(math.erfc(abs(result/se)/math.sqrt(2))),
            "Z":q(result/se),"Q":q(Q),"I2_percent":q(100*I2),"tau2":q(tau2),
            "CI_contains_zero":zero_ok,
            "rows":{k:{"predicted_print":[*round_rows(b,y,*i)],"g":q(y),"variance":q(vv),
                       "random_weight_percent":q(b),"unrounded_95":[*map(q,i)]}
                    for k,(y,vv,i),b in zip(labels,ys,[100*a/sum(wr) for a in wr])}}

labels=d["forest_left_order"]
print_right=[tuple(x) for x in d["forest_right_display"]]
base=metaanalysis(labels)
matches=[tuple(base["rows"][k]["predicted_print"]) for k in labels]
matched_solutions=[p for p in itertools.permutations(range(len(labels))) if all(matches[j]==print_right[i] for i,j in enumerate(p))]
mapping=[{"printed_label":labels[i],"actual_left_data_label":labels[j],"offset_rows":j-i,"printed_tuple":list(print_right[i])}
         for i,j in enumerate(matched_solutions[0])]
# Sum Table 1 and Figure 1 sizes plus studies whose endpoint is exclusively ADAS-Cog.
table_counts=[sum(pair[i] for pair in d["paper_study_counts"].values()) for i in (0,1)]
forest_counts=base["n"]
adas_only=[k for k in d["paper_study_counts"] if k not in labels]
remaining_outcomes=[sum(d["paper_study_counts"][k][i] for k in adas_only) for i in (0,1)]
forest_counts_plus_other=[a+b for a,b in zip(forest_counts,remaining_outcomes)]
study_count_discrepancies={k:[d["paper_study_counts"][k],[d["forest_left_fields"][k][i] for i in (2,5)]]
                          for k in labels if d["paper_study_counts"][k]!=[d["forest_left_fields"][k][i] for i in (2,5)]}
subgroups={}
for k, group in d["subgroups"].items():
    p=metaanalysis(group)
    pp=[round(p["SMD"],2),*[round(v,2) for v in p["CI95"]]]
    subgroups[k]={"published":d["reported_subgroups"][k],"reproduced_rounded":pp,
                   "matches_figure1_input_random_effects":pp==d["reported_subgroups"][k],**p}
tests={}
for p,k in (("Session_lt30","Session_ge30"),("Weekly_lt2h","Weekly_ge2h"),("Near_IR","Mixed_light")):
    x,y=subgroups[p],subgroups[k]
    bd=x["SMD"]-y["SMD"]
    se=math.sqrt(x["SE"]**2+y["SE"]**2)
    tests[f"{p} vs {k}"]={"SMD_difference":q(bd),"approx_independent_95":[q(bd-Z95*se),q(bd+Z95*se)],
                           "approx_p":q(math.erfc(abs(bd/se)/math.sqrt(2)))}
j=d["JAMA_2008"]
i=(2,0)
comparison={k:[v[u] for u in i] for k,v in j["n_at_visit"].items()}
comparison["randomized"]=[j["randomized"][u] for u in i]
comparison["probable_AD_at_entry"]=[j["probable_AD"][u] for u in i]
comparison["meta_printed"]=[d["forest_left_fields"]["Riemersma"][k] for k in (2,5)]
comparison["raw_2y_minus_raw_baseline_means"]=[q(j["table2_mmse_2y_means"][u]-j["table2_mmse_baseline_means"][u]) for u in i]
comparison["excess_versus_total_2y_visit"]=[a-b for a,b in zip(comparison["meta_printed"],comparison["2y"])]
less_riemersma=metaanalysis([k for k in labels if k!="Riemersma"])
less_nizamutdinov=metaanalysis([k for k in labels if k!="Nizamutdinov"])
less_three=metaanalysis([k for k in labels if k not in ("Riemersma","Nizamutdinov","Razzaghi")])
nir_less_nizamutdinov=metaanalysis([k for k in d["subgroups"]["Near_IR"] if k!="Nizamutdinov"])
nir_less_uncertain=metaanalysis([k for k in d["subgroups"]["Near_IR"] if k not in ("Nizamutdinov","Razzaghi")])
rr=d["paper_dates"]
out={"base_random_effects":base,"P_row_permutation":{"permutations_tested":math.factorial(len(labels)),
      "unique_matching_permutations":len(matched_solutions),"rows_matched":len(mapping),
      "rows_matched_as_printed":sum(v["offset_rows"]==0 for v in mapping),"map":mapping},
     "counts":{"table1":table_counts,"forest1":forest_counts,"ADAS_Cog_only_studies":adas_only,
          "counts_in_those_two_studies":remaining_outcomes,"forest_plus_ADAS_only":forest_counts_plus_other,
          "prose":d["paper_prose_counts"],"study_count_discrepancies":study_count_discrepancies},
     "subgroups":subgroups,"illustrative_direct_subgroup_tests":tests,"JAMA_comparison":comparison,
     "diagnosis_four_arms":{"all_randomized":sum(j["randomized"]),"probable_AD":sum(j["probable_AD"]),
                     "other_dementia":j["other_criteria_dementia"],"nondementia":j["non_dementia"],
                     "insufficient_diagnosis_data":j["insufficient_diagnosis_data"]},
     "sensitivity":{"omit_Riemersma":less_riemersma,"omit_Nizamutdinov":less_nizamutdinov,
                    "omit_three_population_mixed_studies":less_three,
                    "NIR_without_Nizamutdinov":nir_less_nizamutdinov,
                    "NIR_without_Nizamutdinov_Razzaghi":nir_less_uncertain},
     "Razzaghi_printed_inputs_match_source":d["Razzaghi2024_table3"]==d["forest_left_fields"]["Razzaghi"],
     "global_continuum_to_AD_dementia_ratio":q(d["global_continuum_millions"]["full_AD_continuum"]/d["global_continuum_millions"]["AD_dementia"]),
     "revision_date_days_before_received":(date.fromisoformat(rr["received"])-date.fromisoformat(rr["revised"])).days}
def fixed_md(rows):
    study=[(k,m1-m0,sd1**2/n1+sd0**2/n0,n1,n0)
           for k,(m1,sd1,n1,m0,sd0,n0) in rows.items()]
    ws=sum(1/v for k,g,v,n1,n0 in study)
    est=sum(g/v for k,g,v,n1,n0 in study)/ws
    se=1/math.sqrt(ws)
    return {"MD":q(est),"CI95":[q(est-Z95*se),q(est+Z95*se)],"SE":q(se),
            "n":[sum(t[i] for t in study) for i in (3,4)],
            "rows":{k:{"MD":q(g),"variance_if_independent_SD_inputs":q(v),
                        "weight_percent":q(100/v/ws),
                        "CI95":[q(g-Z95*math.sqrt(v)),q(g+Z95*math.sqrt(v))]}
                    for k,g,v,n1,n0 in study}}

out["Zang_PLOS_independent_SD_as_printed"]={}
f=d["Figueiro_2019"]
for panel,rows in d["Zang_PLOS_figure4"].items():
    out["Zang_PLOS_independent_SD_as_printed"][panel]={
       "published_inputs":fixed_md(rows),
       "single_row_deletion_sensitivity":fixed_md({k:v for k,v in rows.items() if k!="Figueiro"}),
       "Figueiro_trials_mean_SEM_equal_meta_mean_SD":all(
           rows["Figueiro"][i]==val for i,val in zip((0,1,3,4),f["secondary_raw_trial_table4_late_mean_and_SEM"][panel]))}
out["Figueiro_crossover_counts"]={"unique_people":f["both_periods"]+f["active_only"]+f["control_only"],
      "both":f["both_periods"],"period_contributors":[f["both_periods"]+f[k] for k in ("active_only","control_only")],
      "Zang_table1_period_contributors":f["tabulated_in_meta_table_1"],
      "Zang_forest_parallel_inputs":[d["Zang_PLOS_figure4"]["CSDD_4C"]["Figueiro"][i] for i in (2,5)],
      "original_within_person_change":f["within_person_baseline_change_test"]}
print(json.dumps(out,ensure_ascii=False,indent=2))
