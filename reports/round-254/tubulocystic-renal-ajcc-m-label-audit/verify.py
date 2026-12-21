#!/usr/bin/env python3
"""Recompute printed aggregate label counts; no patient-level restaging."""
from decimal import Decimal
import json

n=30
rows={"pMx":18,"pM1":3,"pM0":4,"data_unavailable":5}
usable_labels_at_stage_grouping=("cM0","cM1","pM1")
assert sum(rows.values())==n
mapped_publication_labels=("pMx","pM0")
assert set(mapped_publication_labels).isdisjoint(usable_labels_at_stage_grouping)
pct=lambda k: str((Decimal(100*k)/Decimal(n)).quantize(Decimal(".1")))
o={"review_population":{"n":n,"age_years_min_max":[15,90]},
   "review_printed_m_labels_or_data_status":rows,
   "review_printed_m_labels_pct_1dp": {key:pct(k) for key,k in rows.items()},
   "combined_printed_count_for_pMx_pM0_metadata_only":sum(rows[x] for x in mapped_publication_labels),
   "kidney_ajcc8_form_labels_for_stage_grouping":usable_labels_at_stage_grouping,
   "separate_clinically_documented_distant_metastasis_field":9,
   "domestic_historical_series_adult_age_years_min_max":[44,71],
   "domestic_historical_series_n":3}
print(json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2))
