"""R270, public aggregate only: compare denominator roles and exact displayed rates."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path

source=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())
a,du=source["xiang"],source["du"]

def pc(k,n,display=".1"):
    return str((D(k)*100/D(n)).quantize(D(display),rounding=ROUND_HALF_UP))

def unique_display(r,n):
    return [i for i in range(n+1) if pc(i,n)==r]

screen=a["local_initial_screen"]
eligible=a["local_eligible"]
cases=a["local_has_identified"]
total=a["has_total"]
assert screen-a["first_exclusion_count"]-a["second_exclusion_count"]==eligible
external=sum(a["other_centers"])
assert external+cases==total
screen_pct=pc(cases,screen)
eligible_pct=pc(cases,eligible)
assert screen_pct==a["prevalence_printed"]=="1.1" and eligible_pct=="1.7"

n0,n1=a["matched_non_has_n"],a["matched_has_n"]
yes0,yes1=a["matched_non_has_table_yes"],a["matched_has_table_yes"]
assert n0==yes0+a["matched_non_has_table_no"]
assert n1==yes1+a["matched_has_table_no"]
assert n0==4*n1
non_has_pct=pc(yes0,n0)
has_pct=pc(yes1,n1)
assert non_has_pct==a["matched_non_has_table_pct"]
assert has_pct==a["matched_has_table_pct"]==a["matched_has_text_pct"]
cand0=unique_display(a["matched_non_has_text_pct"],n0)
cand1=unique_display(a["matched_has_text_pct"],n1)
assert cand0==[193] and cand1==[47]

known=sum(a["serum_afp_bins"])
higher=sum(a["serum_afp_bins"][1:])
assert known+a["serum_afp_missing"]==total and (known,higher)==(82,40)
ap,ak=pc(higher,total),pc(higher,known)
assert ap==a["abstract_serum_afp_percent"] and ak=="48.8"
rp=pc(a["recurrence_n"],total)
lp=pc(a["liver_first_recurrence_n"],a["recurrence_n"])
assert [rp,lp]==[a["recurrence_printed_pct"],a["liver_first_recurrence_pct"]]
assert sum(du["stomach_site_counts"])==du["adult_count"] and du["age_span"][0]>=18

print(json.dumps({"matched":{"denominators":[n0,n1],"table_published_numerators":[yes0,yes1],
  "table_recomputed_percent":[non_has_pct,has_pct],"text_implied_numerator_candidates":[cand0,cand1],
  "conditional_non_has_numerator_gap":cand0[0]-yes0},
 "screening":{"screened":screen,"eligible":eligible,"identified_among_eligible":cases,
  "proportion_relative_to_initial_screen_pct":pc(cases,screen,".0001"),
  "proportion_relative_to_eligible_pct":pc(cases,eligible,".0001"),
  "external_centers_case_total":external,"has_combined_total":total},
 "serum_aggregate":{"whole_group":total,"known_four_bins":known,"missing":a["serum_afp_missing"],
  "missing_as_pct_of_all":pc(a["serum_afp_missing"],total),"three_higher_bin_count":higher,
  "pct_of_all":ap,"pct_of_known":ak,"recurrence_denominator_positive_control":[rp,lp]},
 "distinct_adult_source":{"n":du["adult_count"],"age_span":du["age_span"]}},
 ensure_ascii=False,sort_keys=True,indent=2))
