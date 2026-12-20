#!/usr/bin/env python3
"""Check published aggregate data, label correspondence and rounding."""
import math
import json
from pathlib import Path

D=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
def rounded_whole_percent_denominator(n,rounded):
    return [c for c in range(n+1) if (2*rounded-1)*n<=200*c<(2*rounded+1)*n]

def wald_sensitivity(hr,l,u,published_resolution):
    """Two-sided, normal log-Wald conditional arithmetic, independent rounding envelope."""
    z=abs(math.log(hr))*2*1.959963984540054/math.log(u/l)
    nominal=math.erfc(z/math.sqrt(2))
    a=published_resolution/2
    # HR larger than one; numerator monotone and all interval endpoints positive.
    zlo=math.log(hr-a)*2*1.959963984540054/math.log((u+a)/(l-a))
    zhi=math.log(hr+a)*2*1.959963984540054/math.log((u-a)/(l+a))
    return dict(normal_z=z,normal_p=nominal,p_rounding_bounds=[math.erfc(zhi/math.sqrt(2)),math.erfc(zlo/math.sqrt(2))])

p=D["chinese_publications"]
sun,cai,xu=p["sun_2019"],p["cai_2022"],p["xu_2023"]
a,b,c=D["artist"],D["artist2"],D["critics"]
a0,late,ratio=a["initial"],a["mature"],a["n_ratio_primary"]
b0,b1=b["interim"],b["mature"]
n0,n1=b0["interim_set"],sum(b1["by_arm"])
assert sum(a0["randomized"])==ratio["denominator"]==sum(ratio["node_counts"])==458
assert b0["planned"]==sun["artist2_n_written_as_enrolled"]==900
assert (n0,n1)==(538,546)
assert all((b0["node_positive_eligibility"],b1["node_positive_eligibility"],sun["artist2_all_nodes_entry"]))
assert sun["artist2_table_DFS3"]==b0["DFS3"] and sun["artist2_text_DFS3"][1:]==b0["DFS3"][1:]
assert b0["DFS3"][0]==round(b1["DFS3"][0])!=sun["artist2_text_DFS3"][0]
assert late["doi"]==cai["artist_citation_doi"]
os=wald_sensitivity(late["OS_hr"],*late["OS_ci"],0.001)
assert os["p_rounding_bounds"][0]>0.05
assert ratio["high_ratio_DFS5"]==sun["art_nratio_DFS5"] and ratio["high_ratio_DFS_p"]==sun["art_nratio_DFS_p"]
assert sun["ref_11_doi"]==late["doi"] and sun["ref_12_doi"]==c["original_doi"]
assert sun["wrong_artist_ref"]==19 and sun["ref_19_doi"]!=late["doi"]
assert sun["wrong_critics_ref"]==11 and sun["ref_11_doi"]!=c["original_doi"]
assert len(set(xu["english_table5y_groups"]))==1 and len(set(xu["chinese_body5y_groups"]))==2
assert sum(c["initial_randomized"])==788 and sum(c["per_protocol_started"])==478
out={
  "artist_os_mature":{"published_HR":late["OS_hr"],"published_CI":late["OS_ci"],"published_P":late["OS_p"],"conditional_95pct_log_Wald":os,"initial_DFS_P_separate":a0["DFS_p"]},
  "n_ratio":{"printed_pair_and_p":ratio["high_ratio_DFS5"]+[ratio["high_ratio_DFS_p"]],"within_high_group_treatment_difference_pp":ratio["high_ratio_DFS5"][0]-ratio["high_ratio_DFS5"][1],"original_arm_order":ratio["group_order_for_high_ratio"],"condition_original":"both >25%","condition_domestic_print":sun["art_nratio_written_groups"],
       "crude_node_pct":[100*c/ratio["denominator"] for c in ratio["node_counts"]],"printed_node_pct":ratio["node_display_pct"],"number_compatible_with_original_printed_85pct":rounded_whole_percent_denominator(ratio["denominator"],85)},
  "artist2":{"design_minus_interim":b0["planned"]-n0,"design_minus_mature":b0["planned"]-n1,"mature_minus_interim":n1-n0,"positive_count_if_rounding_to_13pct":{n:rounded_whole_percent_denominator(n,13) for n in [n0,n1,b0["planned"]]},"DFS3_S1":{"domestic_prose":sun["artist2_text_DFS3"][0],"domestic_table":sun["artist2_table_DFS3"][0],"interim":b0["DFS3"][0],"mature":b1["DFS3"][0]}},
  "references":{"for_ARTIST_correct_and_other":[sun["correct_artist_ref"],sun["wrong_artist_ref"]],"for_CRITICS_correct_and_other":[sun["correct_critics_ref"],sun["wrong_critics_ref"]]},
  "critics":{"randomized_total":sum(c["initial_randomized"]),"started_postoperative_per_protocol_total":sum(c["per_protocol_started"]),"no_start_in_that_PP_set_n":sum(c["initial_randomized"])-sum(c["per_protocol_started"]),"crude_start_pct":[100*u/v for u,v in zip(c["per_protocol_started"],c["initial_randomized"])],"five_year_OS_difference_PP_pp":round(c["PP_group_OS_5years"][0]-c["PP_group_OS_5years"][1],3),"PP_adjusted_HR_CRT_over_CT":c["PP_group_HR_CRT_over_CT"],"text_table_number_of_distinct_groups":[len(set(xu["chinese_body5y_groups"])),len(set(xu["english_table5y_groups"]))]}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
