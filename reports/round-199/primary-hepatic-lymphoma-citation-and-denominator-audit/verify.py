"""R199: verify the published aggregate denominators and statistical labels."""
from fractions import Fraction as F
import json


def p(k, n):
    return 100 * F(k, n)


def one_decimal(x, rounding):
    tail = x*10 + (F(1,2) if rounding else 0)
    return F(tail.numerator // tail.denominator, 10)


literature_n, pathology_n, nhl_n, hl_n = 376, 291, 283, 8
b_n, t_n = 187, 45
b_survival, t_survival = 90, 25
assert nhl_n + hl_n == pathology_n
assert b_n + t_n == 232
assert one_decimal(p(232, pathology_n), True) == F("79.7")
assert one_decimal(p(nhl_n, pathology_n), True) == F("97.3")
assert one_decimal(p(hl_n, pathology_n), True) == F("2.7")

b_printed, t_printed = F("64.3"), F("15.4")
def matching_denoms(k, printed, rounding):
    return [n for n in range(k, literature_n+1)
            if one_decimal(p(k,n), rounding) == printed]


db = matching_denoms(b_n, b_printed, True)
dt = matching_denoms(t_n, t_printed, True)
assert db == [291] and dt == [292,293]
assert not set(db).intersection(dt)
assert one_decimal(p(b_n,pathology_n), True) == b_printed
assert one_decimal(p(t_n,pathology_n), False) == t_printed
assert one_decimal(p(t_n,pathology_n), True) == F("15.5")
assert one_decimal(p(b_n,pathology_n), False) == F("64.2")

ji_referenced_5year = F(43)
page_all_os, page_all_css, page_all_ffs = F("83.1"), F("87.1"), F("70.1")
assert all(x != ji_referenced_5year for x in (page_all_os,page_all_css,page_all_ffs))

fields = {
    "ji_literature_review": {
        "overall_pathology_and_nhl_counts": [literature_n,pathology_n,nhl_n,hl_n],
        "unclassified_pathology_record_count": literature_n-pathology_n,
        "B_T_group_counts": [b_n,t_n],
        "B_T_pct_with_NHL_denominator_283": [float(p(k,nhl_n)) for k in (b_n,t_n)],
        "B_T_pct_with_pathology_denominator_291": [float(p(k,pathology_n)) for k in (b_n,t_n)],
        "one_decimal_standard_at_291": [
            float(one_decimal(p(k,pathology_n),True)) for k in (b_n,t_n)],
        "one_decimal_truncation_at_291": [
            float(one_decimal(p(k,pathology_n),False)) for k in (b_n,t_n)],
        "standard_rounding_B_T_compatible_denominators_at_most_376": [db,dt],
        "B_T_total_232_as_pct_of_291": float(p(232,pathology_n)),
        "each_group_with_prognosis_information_ratio_pct": [
            float(p(b_survival,b_n)),float(p(t_survival,t_n))],
        "combined_with_prognosis_information_pct": float(p(b_survival+t_survival,b_n+t_n))
    },
    "cited_page_source": {
        "ji_discussion_5year_pct": float(ji_referenced_5year),
        "source_total_primary_liver_lymphoma_count": 24,
        "source_diagnosis_window_years": [1974,1995],
        "source_total_5year_overall_survival_pct": float(page_all_os),
        "source_total_5year_cause_specific_survival_pct": float(page_all_css),
        "source_total_5year_failure_free_survival_pct": float(page_all_ffs)
    }
}
print(json.dumps(fields, ensure_ascii=False, indent=2))
