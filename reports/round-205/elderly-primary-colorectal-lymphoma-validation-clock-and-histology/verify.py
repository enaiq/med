#!/usr/bin/env python3
"""R205: calendar, rounding, and source-role checks using published aggregates."""
from datetime import date
from decimal import Decimal
from fractions import Fraction
import json

code_methods = "9731/3"
codes_nci_icdo3 = {
    "solitary_plasmacytoma_of_bone": "9731/3",
    "diffuse_large_b_cell_lymphoma_nos":"9680/3",
}
assert code_methods == codes_nci_icdo3["solitary_plasmacytoma_of_bone"]
assert code_methods != codes_nci_icdo3["diffuse_large_b_cell_lymphoma_nos"]

n_early=1893
n_train=1305
n_internal=588
n_external=207
n_screening_text=1893
dlbcl_all,dlbcl_train,dlbcl_internal=882,611,271
assert n_train+n_internal==n_early
assert dlbcl_train+dlbcl_internal==dlbcl_all
assert n_screening_text-n_train==n_internal

start=date(2014,1,1)
day_limit=date(2018,12,31)
first_anniversary_60=date(2019,1,1)
last_later_start=date(2015,1,1)
later_anniversary_60=date(2020,1,1)
max_days=(day_limit-start).days
max_days_from_2015_start=(day_limit-last_later_start).days
days_per_seer_month=Fraction(36524,100)/12
max_seer_months=(Fraction(max_days)/days_per_seer_month).__floor__()
later_max_seer_months=(Fraction(max_days_from_2015_start)/days_per_seer_month).__floor__()
assert day_limit<first_anniversary_60
assert max_seer_months==59 and later_max_seer_months==47
assert max_days==1825

def trim_interval(s):
    d=Decimal(s)
    margin=Decimal("0.0005")
    return [d-margin,d+margin]

auc = {
  "training": ["0.745","0.761","0.766"],
  "validation_internal": ["0.741","0.727","0.732"],
  "validation_temporal_same_seer": ["0.817","0.798","0.829"],
}
all_values=[Decimal(s) for values in auc.values() for s in values]
printed_lower,printed_upper=Decimal("0.732"),Decimal("0.829")
obs_lower,obs_upper=min(all_values),max(all_values)
gap=trim_interval(str(printed_lower))[0]-trim_interval(str(obs_lower))[1]
assert obs_lower==Decimal("0.727") and obs_upper==printed_upper
assert gap==Decimal("0.004")

methods_abstract = ["age","sex","marital_status","ann_arbor_stage","primary_site","surgery","histology","chemotherapy"]
results_factors = ["age","ann_arbor_stage","histology","sex","chemotherapy","surgery","marital_status"]
assert set(methods_abstract)-set(results_factors)=={"primary_site"}
print(json.dumps({
  "code_labels": {
     "article_methods_code":code_methods,
     "official_icdo3":codes_nci_icdo3,
     "article_dlbcl_counts_all_training_internal":[dlbcl_all,dlbcl_train,dlbcl_internal]
  },
  "external_support_under_stated_cutoff": {
     "early_bound_not_an_observed_record":start.isoformat(),
     "last_followup_date":day_limit.isoformat(),
     "earliest_60_month_anniversary":first_anniversary_60.isoformat(),
     "later_year_60_month_anniversary":later_anniversary_60.isoformat(),
     "max_elapsed_days_2014_entrants":max_days,
     "max_elapsed_days_2015_entrants":max_days_from_2015_start,
     "max_complete_seer_months_2014_entrants":max_seer_months,
     "max_complete_seer_months_2015_entrants":later_max_seer_months,
     "seer_days_per_month_as_fraction":str(days_per_seer_month),
     "published_external_5y_auc":float(auc["validation_temporal_same_seer"][2])
  },
  "number_roles":[n_early,n_train,n_internal,n_external,n_screening_text],
  "abstract_vs_selected_predictor_count":[len(methods_abstract),len(results_factors)],
  "abstract_only_predictor":sorted(set(methods_abstract)-set(results_factors)),
  "auc_years":[1,3,5],
  "auc_reported_results":{k:list(map(float,v)) for k,v in auc.items()},
  "abstract_auc_range":[float(printed_lower),float(printed_upper)],
  "results_auc_range":[float(obs_lower),float(obs_upper)],
  "auc_minimum_printed_gap_after_rounding":float(gap),
},sort_keys=True,indent=2))
