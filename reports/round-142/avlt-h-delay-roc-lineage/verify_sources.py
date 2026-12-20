#!/usr/bin/env python3
"""Compare independent published-aggregate source cards with input, offline."""
import json
from pathlib import Path

def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))

j=read("inputs.json")
s=read("sources.json")
c=s["offline_source_cards"]
p=j["Zhao2012"]
gm=p["linked_domestic_Guo2014"]
co=j["consensus_2025"]
x=j["Xu2020_longitudinal_public_abstract"]
li=j["Li2016_domestic"]
jin=j["Jin2019_domestic_WHO_UCLA"]
orig=j["Guo2001_domestic_proto"]
k=p["rows"]
checks={
 "PLOS_Table_2_GroupN_and_Score_Moments": [[a["n"],a["sr"],a["lr"]] for a in k]==c["primary_T2_GroupN_and_short_long"],
 "PLOS_Table_2_Age_Cell": p["age_50_59_mild_AD"]==c["primary_T2_age_50_59_AD"],
 "PLOS_Table_3_All_Ages": [a["zero"] for a in k]==c["primary_T3_PercentShort_PercentLong_Chi_P"],
 "PLOS_Table_4_All_8_Rows": [a["roc"] for a in k]==c["primary_T4_Cut_AUC_CI_Se_Sp"],
 "PLOS_Results_AUC_Z_P": [p["results_score_difference_p_threshold_gt"],[a["auc_difference_z"] for a in k]]==c["primary_Results_P_gt_and_AUC_Z"],
 "Guo_2014_Actual_Reference_Sizes_Delays_r": [gm["n_in_order_aMCI_AD_NC"],gm["recall_times_minutes"],gm["aMCI_short_long_r"]]==c["guo_2014_groupN_delay_r"],
 "Consensus_2025_Two_Actual_Cites_Norms": [co["citation_43"],co["citation_44"],co["norm_AVLT_long_1SD_max"],co["norm_AVLT_long_1_5SD_max"]]==c["c2025_Table3_cites_norm"],
 "Xu_Longitudinal_Original_Abstract": [x["n_aMCI"],x["months_mean_and_sd"],x["AD_converted"],x["NC_reverted"]]==c["xu_Sample_followup_Conversion_Reversion"],
 "Li_2016_Independent_Assay_Abstract": [li["n_by_group"],li["cutoffs"],li["auc"]]==c["li_abstract_GroupN_cut_AUC"],
 "Jin_2019_Alternate_Assay_Abstract": [jin["n_by_group"],jin["delayed"],jin["cue"],jin["printed_selected_cohen_d"]]==c["jin_abstract_GroupN_delay_Cue_SelectedDs"],
 "Guo_2001_Original_Abstract": [orig["n_nc"],orig["n_ad"],orig["retest_n"]]==c["guo_2001_NC_AD_retest"]
}
assert all(checks.values())
print(json.dumps({"mode":"no network; independently transcribed published aggregates compared with inputs; source locations in sources.json","checks":checks},indent=2,sort_keys=True,ensure_ascii=False))
