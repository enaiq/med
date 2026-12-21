#!/usr/bin/env python3
"""Reproduce checks on printed aggregate text and grouped counts."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

p = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
c = p["conko_003"]
a = c["author_abstract"]
h = c["pumch_2022_official_html"]
w = c["wjg_2021"]
b = c["bjcancer_2014"]
pan = p["pancreox"]
csr = pan["public_sponsor_csr"]
def rounded_percent(k,n,d=1):
    return str((Decimal(100)*k/n).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP))
def ns(k,s,cap):
    return [n for n in range(k,cap+1) if rounded_percent(k,n)==s]

assert h["pfs_print_months"]==w["table_1_pfs_print_months"]==b["ttp_months"]==a["ttp_months"]
assert h["pfs_print_p"]==b["ttp_logrank_p"]==a["ttp_logrank_p"]
assert len({a["ttp_label"], h["pfs_print_label"], w["column_label"]})==2
assert b["followup_months"]==a["followup_months"] and b["followup_summary"]!=a["followup_summary"]
assert b["randomized"]==a["randomized"]==c["fda_2015"]["randomized"]
assert b["analysed"]==a["primary_analysis"]==w["n_print"]==c["fda_2015"]["analysis_n"]
assert w["os_months"]==h["os_months"]==a["os_months"]==c["fda_2015"]["os_months"]

se = list(csr["randomized"])
orr = [ns(k,s,z) for k,s,z in zip(csr["orr_n"],csr["orr_pct"],se)]
dcr = [ns(k,s,z) for k,s,z in zip(csr["dcr_n"],csr["dcr_pct"],se)]
assert orr==dcr==[[38],[47]]
frozen = [x[0] for x in orr]
assert sum(se)==pan["journal_author_abstract"]["randomized_total"]==pan["wjg_2021"]["n_print"]
assert pan["wjg_2021"]["orr_pct"]==csr["orr_pct"]
assert pan["pumch_2022"]["pfs_months"]==pan["wjg_2021"]["pfs_months"]==pan["journal_author_abstract"]["pfs_months"]
assert pan["pumch_2022"]["pfs_p"]==pan["journal_author_abstract"]["pfs_p"]
assert pan["pumch_2022"]["os_months"]==pan["wjg_2021"]["os_months"]==pan["journal_author_abstract"]["os_months"]

refs = p["wjg_reference"]
mapped = {k:refs["booklist_"+str(v)] for k,v in refs["table_1_labels"].items()}
assert sum(k==v for k,v in mapped.items())==1 and refs["booklist_23"]=="NAPOLI-1"

conko_neuro = [ns(k,s,a["primary_analysis"]) for k,s in zip(a["grade1_2_neuro_cases"],a["grade1_2_neuro_percent"])]
assert conko_neuro==[[76],[84,85]]
conko_neuro_joint = [[x,y] for x in conko_neuro[0] for y in conko_neuro[1] if x+y==a['primary_analysis']]
assert conko_neuro_joint==[[76,84]]

out={
 "conko_003":{
   "ttp_fingerprint_months":a["ttp_months"],
   "ttp_logrank_p":a["ttp_logrank_p"],
   "row_labels":[a["ttp_label"],h["pfs_print_label"],w["column_label"]],
   "randomized_vs_primary":[a["randomized"],a["primary_analysis"]],
   "absolute_difference_in_population":a["randomized"]-a["primary_analysis"],
   "followup_amount_months":a["followup_months"],
   "followup_labels":[a["followup_summary"],b["followup_summary"]],
   "neurotoxicity_desc_numerator_candidate_denominator":conko_neuro,
   "neurotoxicity_joint_candidate_total_160":conko_neuro_joint
 },
 "pancreox":{
   "randomized":se,
   "safety":csr["safety"],
   "sponsor_exact_raw_proportion_candidate_denominators":frozen,
   "orr_pct_using_all_randomized_instead":[rounded_percent(k,n) for k,n in zip(csr["orr_n"],se)],
   "dcr_pct_using_all_randomized_instead":[rounded_percent(k,n) for k,n in zip(csr["dcr_n"],se)],
   "journal_and_domestic_matched_pfs_and_os":{
    "pfs_months":pan["journal_author_abstract"]["pfs_months"],
    "pfs_p":pan["journal_author_abstract"]["pfs_p"],
    "os_months":pan["journal_author_abstract"]["os_months"],
    "os_p":pan["journal_author_abstract"]["os_p"]
   }
 },
 "reference_37_results":mapped
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
