"""Recompute published forest plots and trace identified fields to public primary tables."""
from pathlib import Path
import json
from math import sqrt,erfc
from itertools import permutations

d=json.loads(Path(__file__).with_name("inputs.json").read_text())
z=1.959963984540054
def rr(x): return round(x,8)

def stat(x,m):
    a,sa,na,b,sb,nb=x
    v0=sa**2/na+sb**2/nb
    if m=="MD": return a-b,v0
    n=na+nb
    sd=sqrt(((na-1)*sa**2+(nb-1)*sb**2)/(n-2))
    g=(a-b)/sd*(1-3/(4*n-9))
    return g,n/(na*nb)+g*g/(2*(n-3.94))

def meta(rows,m):
    g=[stat(x,m)[0] for x in rows.values()]
    v=[stat(x,m)[1] for x in rows.values()]
    w=[1/x for x in v]
    fe=sum(x*y for x,y in zip(g,w))/sum(w)
    Q=sum(a*(b-fe)**2 for a,b in zip(w,g))
    df=len(rows)-1
    c=sum(w)-sum(a*a for a in w)/sum(w)
    tau=max(0,(Q-df)/c) if c>0 else 0
    ws=[1/(x+tau) for x in v]
    d0=sum(x*y for x,y in zip(g,ws))/sum(ws)
    se=1/sqrt(sum(ws))
    return {"effect":[rr(d0),rr(d0-z*se),rr(d0+z*se)],"n":[sum(x[i] for x in rows.values()) for i in (2,5)],
            "tau2":rr(tau),"Q":rr(Q),"I2_percent":rr(max(0,100*(1-df/Q)) if Q else 0),
            "normal_P":rr(erfc(abs(d0/se)/sqrt(2))),
            "rows":{name:{"effect":[rr(x),rr(x-z*sqrt(u)),rr(x+z*sqrt(u))],"weight_percent":rr(100*b/sum(ws))}
                    for name,x,u,b in zip(rows,g,v,ws)}}

keys=["figure4_MMSE","figure5_negative_emotion","figure6_living_ability","figure7_sleep"]
main={}
for k,m in zip(keys,("MD","SMD","SMD","MD")):
    a=meta(d[k],m)
    b=d["reported_summary"][k]
    a["matches_print"]={"effect":[round(x,2) for x in a["effect"]]==b["effect"],"n":a["n"]==b["n"],
                        "tau2":round(a["tau2"],2)==b["tau2"],"Q":round(a["Q"],2)==b["Q"]}
    main[k]=a

def omit(k,m,names):
    return meta({i:x for i,x in d[k].items() if i not in names},m)

h=d["Flo_Table2_baseline"]
f=d[keys[0]]["Flo"]
flo_pairs=[[i,j] for i,j in permutations(range(6),2) if h[i]+h[j]==f]
g=d["Gomez_Table2"]
checks={
  "Flo_unique_matching_ordered_SOMI_pairs":flo_pairs,
  "Flo_table3_stage0_randomized_music_physical_passive":d["Flo_Table3_Music_Physical_Passive"][0],
  "Flo_table3_stage5_randomized_music_physical_passive":d["Flo_Table3_Music_Physical_Passive"][5],
  "Flo_table3_overall_randomized_music_physical_passive":[sum(q) for q in zip(*d["Flo_Table3_Music_Physical_Passive"])],
  "Flo_SOMI0_minus_SOMI5_baseline_age_difference_years":round(65-73.9,2),
  "Flo_late_visits_music_physical_passive":d["Flo_original_total_post_visits"],
  "Gomez_Fig4_is_post_active_vs_control":g["MMSE"]["post_active"]+g["MMSE"]["post_control"]==d[keys[0]]["GomezGallego"],
  "Gomez_Fig5_is_baseline_receptive_vs_control":g["NPI"]["pre_receptive"]+g["NPI"]["pre_control"]==d[keys[1]]["GomezGallego"],
  "Gomez_Fig6_is_baseline_receptive_vs_control":g["BI"]["pre_receptive"]+g["BI"]["pre_control"]==d[keys[2]]["GomezGallego"],
  "Gomez_unadjusted_baseline_post_contrasts_and_differences":{},
  "Jung_same_person_post_pre_as_parallel":{
      k:d[fig]["Jung"]==raw[2:]+[d["Jung_Table2_same_people_n"]]+raw[:2]+[d["Jung_Table2_same_people_n"]]
      for (k,raw),fig in zip(d["Jung_Table2_pre_post"].items(),keys)},
  "Cheour_same_public_end_score_inputs":d[keys[0]]["Cheour"]==d["Cheour_end_music_vs_no_treatment"],
  "Wang_numeric_mean_excess_above_MMSE_maximum":rr(d[keys[0]]["Wang"][0]-30)}
for k,l in g.items():
    checks["Gomez_unadjusted_baseline_post_contrasts_and_differences"][k]={}
    for arm in ("active","receptive"):
        a=l["pre_"+arm][0]-l["pre_control"][0]
        b=l["post_"+arm][0]-l["post_control"][0]
        checks["Gomez_unadjusted_baseline_post_contrasts_and_differences"][k][arm]=[rr(a),rr(b),rr(b-a)]
gv=d["Gulliver_pre_post_mean_SD_n_paired"]
checks["Gulliver_secondary_Fig5_n_swapped_vs_source_baseline_and_end"]=[d[keys[1]]["Gulliver"][i] for i in (2,5)]==gv["source_pre_and_post_n"][::-1]
inn=d["Innes_Table3_active_combined_vs_enhanced_usual_baseline_completers"]
def means_uncertainty(row):return [row[i] for i in (0,1,3,4)]
checks["Innes_Fig5_baseline_POMS_SE_as_SD"]=means_uncertainty(d[keys[1]]["Innes"])==inn["POMS"]
checks["Innes_Fig6_baseline_SF36_SE_as_SD_reversed_groups"]=means_uncertainty(d[keys[2]]["Innes"])==inn["SF36_physical_composite"][2:]+inn["SF36_physical_composite"][:2]
checks["Innes_Fig7_matches_baseline_PSqi_online_HTML_representation"]=means_uncertainty(d[keys[3]]["Innes"])==inn["PSQI_HTML_version"]
checks["Gulliver_Fig5_both_pairs_match_baseline_then_post"]=means_uncertainty(d[keys[1]]["Gulliver"])==d["Gulliver_pre_post_mean_SD_n_paired"]["CSDD"][:4]
out={"published_with_recalculation":main,"source_fingerprints":checks,
     "diagnostic_sensitivity_scenarios":{
        "MMSE_remove_only_baseline_Flo":omit(keys[0],"MD",{"Flo"}),
        "MMSE_remove_Flo_and_same_person_Jung":omit(keys[0],"MD",{"Flo","Jung"}),
        "MMSE_remove_Flo_Jung_and_over_max_Wang":omit(keys[0],"MD",{"Flo","Jung","Wang"}),
        "MMSE_remove_Flo_Jung_Wang_and_cluster_uncorrected_Gomez":omit(keys[0],"MD",{"Flo","Jung","Wang","GomezGallego"}),
        "emotion_omit_Gulliver_Innes_Gomez_Jung":omit(keys[1],"SMD",{"Gulliver","Innes","GomezGallego","Jung"}),
        "ADL_omit_Innes_Gomez_Jung":omit(keys[2],"SMD",{"Innes","GomezGallego","Jung"}),
        "sleep_omit_Innes":omit(keys[3],"MD",{"Innes"})}}
nma=d["Wu_NMA_table2_music_vs_routine"]
nm=[k for k,v in nma.items() if "①" in v["outcomes"]]
base=d[keys[0]]
shared={k:nma[k]["n"]==[base[k][i] for i in (2,5)] for k in base if k in nm}
play=d["Wu_NMA_play_ADL_under12_print"]
out["Wu_NMA_replication"]={"same_MMSE_arms_by_paper":shared,
    "all_MMSE_entries_by_Wu":len(nm),
    "all_MMSE_arm_slots_by_Wu":sum(sum(nma[k]["n"]) for k in nm),
    "same_MMSE_arm_slots_repeated":sum(sum(nma[k]["n"]) for k in shared if shared[k]),
    "Flo_plus_Jung_nominal_MMSE_slots":sum(sum(nma[k]["n"]) for k in ("Flo","Jung")),
    "Flo_age_corresponding_SOMI":[d["Flo_Table2_age_by_SOMI"].index(v) for v in d["Wu_NMA_Flo_age"]],
    "music_ADAS_cog_table3":d["Wu_NMA_Table3_music_ADAS_cog"],
    "music_ADAS_cog_prose":d["Wu_NMA_prose_music_ADAS_cog"],
    "play_ADL_under12_two_sided_p_for_print_z":rr(erfc(play["z"]/sqrt(2))),
    "play_ADL_under12_point_in_printed_CI":play["CI95"][0]<=play["point"]<=play["CI95"][1],
    "play_ADL_under12_if_only_lower_minus_missing_midpoint":rr((-play["CI95"][0]+play["CI95"][1])/2)}
print(json.dumps(out,indent=2,ensure_ascii=False))
