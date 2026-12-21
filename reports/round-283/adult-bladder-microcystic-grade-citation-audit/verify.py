#!/usr/bin/env python3
"""Check printed cohort arithmetic and keep component wording apart from case grade."""
import json
from fractions import Fraction

paz_grade = {"high": 11, "low": 1}
paz_depth = {"epithelium_only": 3, "lamina_propria": 6, "muscle": 3}
su_sites = {"bladder": 8, "renal_pelvis": 2}
su_t_stage = {"T1": 1, "T2": 3, "T3": 4, "T4": 2}
assert sum(paz_grade.values()) == sum(paz_depth.values()) == 12
assert sum(su_sites.values()) == sum(su_t_stage.values()) == 10
paz_without_muscle = paz_depth["epithelium_only"] + paz_depth["lamina_propria"]
out = {
    "paz_1997": {"age_years": [52, 85], "n": 12, "overall_printed_grade": paz_grade,
                 "published_depth": paz_depth,
                 "epithelium_or_lamina_propria_patient_fraction": str(Fraction(paz_without_muscle, 12)),
                 "epithelium_or_lamina_propria_raw_count": [paz_without_muscle, 12]},
    "tiwari_2020": {"ref_to_paz": 41, "case_count": 12, "label_domain": "admixed component",
                     "has_explicit_11_high_1_low_split_in_quoted_sentence": False},
    "su_2023": {"age_years": [35, 86], "n": 10, "printed_primary_site_counts": su_sites,
                 "printed_t_stage_whole_sample": su_t_stage, "followup_n_whole_sample": 5,
                 "paz_reference": 5, "paz_citation_role": "stage description"},
}
print(json.dumps(out, ensure_ascii=False, indent=2))
