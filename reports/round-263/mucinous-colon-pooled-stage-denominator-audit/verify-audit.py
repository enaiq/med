from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
def add(x,y):
    return [a+b for a,b in zip(x,y)]
def one(w):
    bilateral=add(w["TNM_R"],w["TNM_L"])
    multiple=add(bilateral,w["TNM_rectum"])
    with_print=add(w["TNM_published_combined_RL"],w["TNM_rectum"])
    return {
        "left_plus_right_each_stage":bilateral,
        "combined_published_each_stage":w["TNM_published_combined_RL"],
        "stage_differences_R_plus_L_minus_published": [a-b for a,b in zip(bilateral,w["TNM_published_combined_RL"])],
        "derived_R_plus_L_total":sum(bilateral),
        "published_RL_tnm_cells_total":sum(w["TNM_published_combined_RL"]),
        "Table1_R_plus_L_location_total":w["primary_site_count"]["RS"]+w["primary_site_count"]["LS"],
        "Table1_all_locations_total":sum(w["primary_site_count"].values()),
        "Table1_all_sites_TNM":w["TNM_published_all_sites"],
        "all_sites_TNM_if_stagewise_R_plus_L_and_rectum":multiple,
        "all_sites_TNM_if_published_combined_plus_rectum":with_print,
        "all_sites_total_if_published_combined_plus_rectum":sum(with_print),
        "N_stage_RL_total_if_available":sum(w.get("N_published_combined_RL",[])) if "N_published_combined_RL" in w else None,
    }
ch=one(d["china"])
se=one(d["SEER"])
assert ch["stage_differences_R_plus_L_minus_published"]==[0,0,30]
assert ch["derived_R_plus_L_total"]==ch["Table1_R_plus_L_location_total"]==ch["N_stage_RL_total_if_available"]==1519
assert ch["published_RL_tnm_cells_total"]==1489
assert ch["all_sites_TNM_if_stagewise_R_plus_L_and_rectum"]==ch["Table1_all_sites_TNM"]==[136,1052,1251]
assert ch["all_sites_TNM_if_published_combined_plus_rectum"]==[136,1052,1221]
assert se["derived_R_plus_L_total"]==se["Table1_R_plus_L_location_total"]==2333
assert se["stage_differences_R_plus_L_minus_published"]==[0,0,0]
assert se["all_sites_TNM_if_stagewise_R_plus_L_and_rectum"]==se["Table1_all_sites_TNM"]
print(json.dumps({"China registry":ch,"SEER positive control":se},ensure_ascii=False,indent=2,sort_keys=True))
