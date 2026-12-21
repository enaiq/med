"""R218: compute two page-range boundaries and published follow-up fractions."""
import json
from fractions import Fraction
from decimal import Decimal, localcontext


def pct(v, n):
    q = Fraction(100 * v, n)
    with localcontext() as c:
        c.prec = 32
        return str((Decimal(q.numerator) / q.denominator).quantize(Decimal("0.00000001")))


def shape(pages):
    return pages[-1] - pages[0] + 1


indexed = [52, 57]  # original abbreviated 52-7
citing = [52, 57]
catalog = [60, 65]
assert indexed == citing
assert shape(indexed) == shape(catalog) == 6
assert [a - b for a, b in zip(catalog, indexed)] == [8, 8]

a = {"enrolled": 12, "followed": 11, "local_recurrence": 7}
b = {"enrolled": 15, "followed": 14, "recurrence": 7}
assert a["enrolled"] - a["followed"] == b["enrolled"] - b["followed"] == 1
assert Fraction(7, 11) - Fraction(7, 14) == Fraction(3, 22)

out = {
    "bibliography_2011": {
        "indexed_journal_volume_issue": [43, 1],
        "indexed_journal_pages": indexed,
        "citing_reference_4_pages": citing,
        "institutional_catalog_pages": catalog,
        "page_span_inclusive": 6,
        "institutional_minus_indexed_boundary_offsets": [8, 8],
    },
    "published_followup_roles": {
        "2010": dict(a, crude_local_recurrence_pct_of_followed=pct(7, 11)),
        "2011": dict(b, crude_recurrence_pct_of_followed=pct(7, 14)),
        "numeric_distance_percentage_points_only": pct(3, 22),
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
