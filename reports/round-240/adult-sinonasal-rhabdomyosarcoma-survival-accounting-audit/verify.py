"""Offline audit of group data printed in DOI 10.1002/ohn.70271 and the 2015 abstract."""
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction


def rate(n, d):
    return str((Decimal(100)*Decimal(n)/Decimal(d)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def pearson_two_columns(tab):
    row = [sum(v) for v in tab]
    col = [sum(v[j] for v in tab) for j in range(2)]
    n = sum(row)
    expect = [[Fraction(a*b, n) for b in col] for a in row]
    chi = sum((Fraction(tab[i][j])-expect[i][j])**2/expect[i][j]
              for i in range(len(tab)) for j in range(2))
    df = len(tab)-1
    assert df == 2
    return {
        "n": n, "counts": tab, "row_sums": row, "column_sums": col,
        "expected": [[round(float(x), 9) for x in e] for e in expect],
        "chi2": round(float(chi), 10), "df": df,
        "p_chi2_asymptotic": round(math.exp(-float(chi)/2), 10),
        "phi": round(math.sqrt(float(chi)/n), 10)
    }


# In order of the Table 3 labels. Endpoints are transcribed, not estimated.
KEYS = ["sex", "age", "histology", "risk", "irsg_stage", "ict",
        "ict_response", "margin"]
OS = [
    [("20.8","15.15","65.39"),("20.0","23.74","48.77")],
    [("20.8","20.37","56.47"),("11.8","11.39","36.14"),("31.3","26.48","78.65")],
    [("32.1","31.42","72.08"),("6.3","15.54","37.83"),("14.3","3.47","45.67")],
    [("14.3","13.91","60.09"),("22.7","27.08","55.97")],
    [("14.3","13.12","48.45"),("24.3","28.17","60.10")],
    [("20.3","23.62","49.08"),("21.4","16.05","65.67")],
    [("27.8","28.08","60.81"),("20.0","10.64","18.36"),("21.4","12.66","16.05")],
    [("58.3","15.87","53.47"),("5.0","1.64","12.69"),("1.4","7.97","15.76")]
]
PFS = [
    [("12.5","8.01","47.78"),("20.0","18.08","45.12")],
    [("20.8","15.02","54.28"),("11.8","8.04","33.60"),("18.8","10.64","57.11")],
    [("25.0","20.78","56.94"),("6.3","7.66","32.09"),("14.3","5.68","44.29")],
    [("14.3","2.06","54.22"),("18.2","18.83","44.53")],
    [("14.3","7.295","44.42"),("18.9","18.77","47.02")],
    [("15.8","6.11","17.50"),("21.4","6.96","60.32")],
    [("21.6","20.73","52.05"),("0.0","7.05","14.55"),("21.4","6.96","60.32")],
    [("58.3","50.52","115.15"),("0.0","7.24","12.86"),("10.5","9.53","38.68")]
]


def intervals(rows):
    scanned = 0
    disjoint = []
    over100 = []
    for key, arr in zip(KEYS, rows):
        for subgroup_ordinal, (point, low, high) in enumerate(arr, start=1):
            scanned += 1
            p, l, h = map(Decimal, (point, low, high))
            dp, dl, dh = [Decimal("0.5")*Decimal(1).scaleb(x.as_tuple().exponent) for x in (p,l,h)]
            if p+dp < l-dl or p-dp > h+dh:
                disjoint.append([key, subgroup_ordinal, point, low, high])
            if h > Decimal(100):
                over100.append([key, subgroup_ordinal, point, low, high])
    return {"scanned_subgroup_cells":scanned,
            "point_outside_including_rounding_envelopes":disjoint,
            "upper_endpoint_over_100_if_percent":over100}


t4=pearson_two_columns([[8,4],[1,6],[3,10]])
t4["printed"]={"table_p":"0.387","abstract_results_p":"0.028","chi2":"7.119","phi":"0.472","df":2}
t4["column_share_of_R0"]=[rate(n, 12) for n in (8,1,3)]
t4["within_each_response_row_R0_share"]=[rate(a,a+b) for a,b in t4["counts"]]
t2=pearson_two_columns([[2,10],[8,12],[6,13]])
t2["table_sex_p"]="0.387"
t2["stage_III_non_surgical_printed_percent"]="77.7"
t2["stage_III_non_surgical_reconstructed_percent"]=rate(14,19)
t2["stage_II_non_surgical_positive_control_percent"]=rate(5,19)
t3={
    "direct_same_label_five_year_os_pct":{
        "negative_ict_response":{"body":"0.0","table3":"20.0"},
        "non_surgery":{"body":"14.0","table3":"1.4"}
    },
    "os":intervals(OS), "pfs":intervals(PFS)
}
assert round(t4["chi2"],3)==7.119 and round(t4["p_chi2_asymptotic"],3)==0.028
assert round(t4["phi"],3)==0.472 and round(t2["p_chi2_asymptotic"],3)==0.387
assert t4["column_share_of_R0"]==["66.7","8.3","25.0"]
assert t4["within_each_response_row_R0_share"]==["66.7","14.3","23.1"]
assert len(t3["os"]["point_outside_including_rounding_envelopes"])==10
assert len(t3["pfs"]["point_outside_including_rounding_envelopes"])==4
assert t3["os"]["scanned_subgroup_cells"]==20 and t3["pfs"]["scanned_subgroup_cells"]==20

print(json.dumps({
    "table4":t4, "table2_positive_control_and_stage_percent":t2, "table3":t3,
    "2015_same_paper_abstract": {
        "total":23, "printed_outcome_counts":[14,9], "closed_total":14+9,
        "followup_months":20, "Chinese_label":"mean", "English_label":"median",
        "age_lower_bound_methods":"older than 18", "english_printed_ages":[18,59]
    }
}, indent=2, sort_keys=True))
