#!/usr/bin/env python3
"""Recalculate published vulvar tumor predictor aggregates. Standard library only."""
from fractions import Fraction as F
from itertools import product
from json import dumps, loads
from math import comb, erfc, exp, gamma, log, sqrt
from pathlib import Path
from sys import argv

# Zhou and Yue, Frontiers in Medicine (2021), Table 1.
# Each entry is (printed P, category rows [name, training count/%, validation count/%]).
FRONT = loads("{\"Year of diagnosis\":{\"p\":\"0.638\",\"rows\":[[\"2004–2009\",\"2084\",\"40.5\",\"659\",\"39.9\"],[\"2010–2016\",\"3056\",\"59.5\",\"993\",\"60.1\"]]},\"Primary site\":{\"p\":\"0.346\",\"rows\":[[\"Labium majus\",\"423\",\"8.2\",\"125\",\"7.6\"],[\"Labium minus\",\"238\",\"4.6\",\"68\",\"4.1\"],[\"Clitoris\",\"100\",\"1.9\",\"23\",\"1.4\"],[\"Overlapping lesion of vulva\",\"228\",\"4.4\",\"68\",\"4.1\"],[\"Vulva, NOS\",\"4151\",\"80.8\",\"1368\",\"82.8\"]]},\"Age\":{\"p\":\"0.859\",\"rows\":[[\"18–39\",\"258\",\"5.0\",\"85\",\"5.1\"],[\"40–59\",\"1694\",\"33.0\",\"528\",\"32.0\"],[\"60–79\",\"1949\",\"37.9\",\"643\",\"38.9\"],[\"≥80\",\"1239\",\"24.1\",\"396\",\"24.0\"]]},\"Insurance\":{\"p\":\"0.594\",\"rows\":[[\"Insured\",\"3124\",\"60.8\",\"1011\",\"61.2\"],[\"Medicaid\",\"675\",\"13.1\",\"225\",\"13.6\"],[\"Uninsured\",\"159\",\"3.1\",\"41\",\"2.5\"],[\"Unknown\",\"1182\",\"23.0\",\"375\",\"22.7\"]]},\"Marital status\":{\"p\":\"0.81\",\"rows\":[[\"Married\",\"1856\",\"36.1\",\"598\",\"36.2\"],[\"Single\",\"932\",\"18.1\",\"297\",\"18.0\"],[\"Divorced/separated/windowed\",\"1953\",\"38.0\",\"640\",\"38.7\"],[\"Unknown\",\"399\",\"7.8\",\"117\",\"7.1\"]]},\"Tumor size\":{\"p\":\"0.999\",\"rows\":[[\"<2 cm\",\"1464\",\"28.5\",\"471\",\"28.5\"],[\"2–4 cm\",\"1239\",\"24.1\",\"399\",\"24.2\"],[\"≥4 cm\",\"1375\",\"26.8\",\"443\",\"26.8\"],[\"Unknown\",\"1062\",\"20.7\",\"339\",\"20.5\"]]},\"Pathological grade\":{\"p\":\"0.176\",\"rows\":[[\"Grade I\",\"1344\",\"26.1\",\"401\",\"24.3\"],[\"Grade II\",\"1976\",\"38.4\",\"627\",\"38.0\"],[\"Grade III/IV\",\"836\",\"16.3\",\"271\",\"16.4\"],[\"Unknown\",\"984\",\"19.1\",\"353\",\"21.4\"]]},\"Historic stage\":{\"p\":\"0.386\",\"rows\":[[\"Localized\",\"2808\",\"54.6\",\"923\",\"55.9\"],[\"Regional\",\"1879\",\"36.6\",\"569\",\"34.4\"],[\"Distant\",\"286\",\"5.6\",\"99\",\"6.0\"],[\"Unstaged\",\"167\",\"3.2\",\"61\",\"3.7\"]]},\"Radiotherapy\":{\"p\":\"0.147\",\"rows\":[[\"No\",\"3521\",\"68.5\",\"1163\",\"70.4\"],[\"Yes\",\"1619\",\"31.5\",\"489\",\"29.6\"]]},\"Chemotherapy\":{\"p\":\"0.797\",\"rows\":[[\"No/unknown\",\"4189\",\"81.5\",\"1351\",\"81.8\"],[\"Yes\",\"951\",\"18.5\",\"301\",\"18.2\"]]},\"Invasion depth\":{\"p\":\"0.846\",\"rows\":[[\"<1 mm\",\"584\",\"11.4\",\"190\",\"11.5\"],[\"≥1 mm\",\"1733\",\"33.7\",\"568\",\"34.4\"],[\"Unknown\",\"2823\",\"54.9\",\"894\",\"54.1\"]]},\"Lymphadenectomy\":{\"p\":\"0.258\",\"rows\":[[\"No\",\"2819\",\"54.8\",\"912\",\"55.2\"],[\"Yes\",\"2279\",\"44.3\",\"733\",\"44.4\"],[\"Unknown\",\"42\",\"0.8\",\"7\",\"0.4\"]]},\"SLNB\":{\"p\":\"0.125\",\"rows\":[[\"No\",\"4755\",\"92.5\",\"1520\",\"92.0\"],[\"Yes\",\"343\",\"6.7\",\"125\",\"7.6\"],[\"Unknown\",\"42\",\"0.8\",\"7\",\"0.4\"]]},\"Surgery type\":{\"p\":\"0.146\",\"rows\":[[\"None\",\"1036\",\"20.2\",\"331\",\"20.0\"],[\"LTE\",\"2421\",\"47.1\",\"822\",\"49.8\"],[\"Vulvectomy\",\"667\",\"13.0\",\"185\",\"11.2\"],[\"Debulking\",\"1016\",\"19.8\",\"314\",\"19.0\"]]},\"FIGO stage\":{\"p\":\"0.809\",\"rows\":[[\"I\",\"1838\",\"35.8\",\"599\",\"36.3\"],[\"II\",\"269\",\"5.2\",\"85\",\"5.1\"],[\"III\",\"772\",\"15.0\",\"230\",\"13.9\"],[\"IV\",\"1008\",\"19.6\",\"320\",\"19.4\"],[\"Unknown\",\"1253\",\"24.4\",\"418\",\"25.3\"]]},\"AJCC stage\":{\"p\":\"0.926\",\"rows\":[[\"I\",\"2129\",\"41.4\",\"691\",\"41.8\"],[\"II\",\"640\",\"12.5\",\"195\",\"11.8\"],[\"III\",\"892\",\"17.4\",\"276\",\"16.7\"],[\"IVA\",\"286\",\"5.6\",\"93\",\"5.6\"],[\"IVB\",\"195\",\"3.8\",\"69\",\"4.2\"],[\"Unknown\",\"998\",\"19.4\",\"328\",\"19.9\"]]},\"T stage\":{\"p\":\"0.689\",\"rows\":[[\"T1\",\"2970\",\"57.8\",\"963\",\"58.3\"],[\"T2\",\"1134\",\"22.1\",\"348\",\"21.1\"],[\"T3\",\"471\",\"9.2\",\"151\",\"9.1\"],[\"T4\",\"71\",\"1.4\",\"18\",\"1.1\"],[\"TX\",\"494\",\"9.6\",\"172\",\"10.4\"]]},\"N stage\":{\"p\":\"0.333\",\"rows\":[[\"N0\",\"3616\",\"70.4\",\"1165\",\"70.5\"],[\"N1\",\"711\",\"13.8\",\"227\",\"13.7\"],[\"N2\",\"510\",\"9.9\",\"150\",\"9.1\"],[\"N3\",\"54\",\"1.1\",\"27\",\"1.6\"],[\"NX\",\"249\",\"4.8\",\"83\",\"5.0\"]]},\"M stage\":{\"p\":\"0.494\",\"rows\":[[\"M0\",\"4828\",\"93.9\",\"1543\",\"93.4\"],[\"M1\",\"209\",\"4.1\",\"78\",\"4.7\"],[\"MX\",\"103\",\"2.0\",\"31\",\"1.9\"]]},\"Outcome\":{\"p\":\"0.500\",\"rows\":[[\"Alive\",\"3099\",\"60.3\",\"1002\",\"60.7\"],[\"Dead attributable to vulvar cancer\",\"1290\",\"25.1\",\"396\",\"24.0\"],[\"Dead of other causes\",\"729\",\"14.2\",\"243\",\"14.7\"],[\"Dead of unknown reason\",\"22\",\"0.4\",\"11\",\"0.7\"]]}}")
# Zhang et al., BMC Cancer (2023), Abstract and Construction of prognostic nomograms.
# Here each item is (hazard ratio, reported P, point contribution for the higher-risk level if explicitly listed).
ZHANG = loads("{\"OS\":{\"age\":[5.899,0.009,null],\"HPV\":[0.092,0.016,100],\"Ki-67\":[7.899,0.006,88],\"PD-L1\":[4.736,0.077,null],\"CD8\":[0.214,0.024,60]},\"PFS\":{\"age\":[2.902,0.058,51],\"LNM\":[5.038,0.056,53],\"HPV\":[0.116,0.011,100],\"Ki-67\":[3.68,0.042,65],\"PD-L1\":[5.311,0.045,65],\"CD8\":[0.236,0.014,null]}}")

def rounded(x):
    return round(float(x), 12)

def chi2_tail(x, df):
    z = x / 2.0
    if df % 2:
        p, a = erfc(sqrt(z)), 0.5
    else:
        p, a = exp(-z), 1.0
    while a < df / 2:
        p += exp(-z) * z ** a / gamma(a + 1)
        a += 1
    return p

def half_up(fr, decimals):
    v = F(fr) * 10 ** decimals + F(1, 2)
    return F(v.numerator // v.denominator, 10 ** decimals)

def as_printed(value, d):
    return f"{value:.{d}f}"

def pearson(table):
    rows = [sum(row) for row in table]
    cols = [sum(row[j] for row in table) for j in range(len(table[0]))]
    n = sum(rows)
    terms = []
    for i, row in enumerate(table):
        for j, val in enumerate(row):
            expected = F(rows[i] * cols[j], n)
            terms.append((val - expected) ** 2 / expected)
    x = sum(terms)
    df = (len(table) - 1) * (len(table[0]) - 1)
    return float(x), df, chi2_tail(float(x), df)

def table_layers():
    printed = [5094, 1698]
    effective = [5140, 1652]
    detail = {}
    for name, item in FRONT.items():
        cats = item["rows"]
        cells = [[int(c[1]), int(c[3])] for c in cats]
        margin = [sum(c[j] for c in cells) for j in (0, 1)]
        x2, df, p = pearson(cells)
        matches = lambda denoms: [
            sum(half_up(F(100 * cells[i][j], d), 1) == F(cats[i][2+2*j])
                for i in range(len(cats)))
            for j, d in enumerate(denoms)
        ]
        detail[name] = {
            "category_count": len(cats), "observed_margins": margin,
            "pearson_chi_square": rounded(x2), "df": df,
            "P_reported": item["p"], "P_recomputed": rounded(p),
            "P_matches_at_published_precision": as_printed(p, len(item["p"].split(".")[1])) == item["p"],
            "percentages_matching_printed_denominators": matches(printed),
            "percentages_matching_observed_margins": matches(margin),
        }
    candidates = []
    for j in range(2):
        viable = [
            d for d in range(1, 6792)
            if all(
                half_up(F(100*int(row[1+2*j]), d), 1) == F(row[2+2*j])
                for entry in FRONT.values() for row in entry["rows"]
            )
        ]
        candidates.append(viable)
    result = {
        "body_and_table_header": printed, "all_frequency_columns": effective,
        "both_totals": sum(printed), "absolute_difference_each_column": abs(effective[0]-printed[0]),
        "empirical_split": [rounded(F(x, sum(effective))) for x in effective],
        "complete_categorical_blocks": len(detail),
        "paired_category_rows": sum(v["category_count"] for v in detail.values()),
        "matching_pearson_P_count": sum(v["P_matches_at_published_precision"] for v in detail.values()),
        "percent_matches_from_counts": [sum(v["percentages_matching_observed_margins"][j] for v in detail.values()) for j in range(2)],
        "percent_matches_from_header": [sum(v["percentages_matching_printed_denominators"][j] for v in detail.values()) for j in range(2)],
        "denominators_consistent_with_row_percentages_alone": candidates,
        "details": detail,
    }
    assert all(v["observed_margins"] == effective for v in detail.values())
    assert (len(detail), result["paired_category_rows"], result["matching_pearson_P_count"]) == (20, 76, 20)
    assert result["percent_matches_from_counts"] == [76, 76]
    assert result["percent_matches_from_header"] == [14, 5]
    return result

def log_abs_extent(h):
    d = .0005
    v = sorted(abs(log(x)) for x in [h-d, h+d])
    return v

def point_rows():
    report = {}
    for endpoint, entries in ZHANG.items():
        anchor = entries["HPV"][0]
        anchor_l, anchor_h = log_abs_extent(anchor)
        le = {}
        for label, (h, p, published_point) in entries.items():
            l,hg = log_abs_extent(h)
            if label == 'HPV':
                center, lower, upper = 100, 99.5, 100.5
            else:
                center = 100 * abs(log(h))/abs(log(anchor))
                lower, upper = 99.5 * l/anchor_h, 100.5 * hg/anchor_l
            le[label] = {"printed_HR": h, "printed_P": p,
              "same_coefficient_points": rounded(center), "points_range_with_published_inputs_rounding": [rounded(lower), rounded(upper)],
              "printed_adverse_state_points": published_point,
              "rounding_windows_intersect": None if published_point is None else max(lower, published_point-.5) <= min(upper, published_point+.5),
            }
        report[endpoint] = le
    lnratio = lambda a,b: log(a)/log(b)
    rank_control={
        "comparison":"PFS lymph-node positivity over high Ki-67 coefficient contrast",
        "log_HR_ratio_range":[rounded(lnratio(5.038-.0005,3.680+.0005)),rounded(lnratio(5.038+.0005,3.680-.0005))],
        "points_ratio_range":[rounded(F(105,131)),rounded(F(107,129))],
    }
    assert rank_control["log_HR_ratio_range"][0] > rank_control["points_ratio_range"][1]
    assert [a for a,v in report["OS"].items() if v["printed_P"]-.0005 >=.02] == ["PD-L1","CD8"]
    return {"points":report,"PFS_invariant_ratio":rank_control,
        "OS_printed_selection_P_less_than":.02,
        "OS_published_over_threshold":["PD-L1","CD8"],
        "proof_condition":"Same additive binary Cox coefficients, each axis has its minimum zero, common point scale fixed by HPV negative. Alternative fits or graphical read-offs change interpretation."}

def fisher2(n, a, b, x):
    lo, hi = max(0,a+b-n), min(a,b)
    mass = lambda t: F(comb(a,t)*comb(n-a,b-t),comb(n,b))
    m=mass(x)
    return sum(mass(t) for t in range(lo,hi+1) if mass(t)<=m)

def positive_fisher_candidates(n,a,b,p):
    return [rounded(fisher2(n,a,b,x)) for x in range(max(0,a+b-n),min(a,b)+1)
            if n*x>a*b and half_up(fisher2(n,a,b,x),3)==F(p)]

def main():
    # The cumulative table index count and the public body sizes are intentionally kept distinct.
    center = table_layers()
    stage_control = fisher2(69,16,48,15)
    assert half_up(stage_control,3) == F(".027")
    alt = positive_fisher_candidates(69,48,57,".036")
    assert len(alt)==1
    return {"Zhou_Yue_2021_Table1":center,
        "Zhang_2023_Cox_nomogram":point_rows(),
        "Zhang_2023_reports_and_tests":{
            "patients":69,
            "bootstrap_repetitions":1000,
            "body_calibration_compares_years":[3,5],
            "published_figure_2_caption_calibration_years":[2,3],
            "CD8_PDL1_binary_results_P":.036,
            "binary_margins_CD8_high_PDL1_positive":[48,57],
            "same_margins_positive_sign_and_published_P_compatible_Fisher_results":alt,
            "published_FIGO_CD8_counts": [[15,16],[33,53]],
            "positive_control_Fisher_for_stage_and_CD8":rounded(stage_control),
        },
        "Lei_2020_internal_observed_split":{
            "total":2166,"train":1518,"validation":648,
            "calibration_years":[3,5],
            "printed_lower_endpoints":[.75,.755],
            "compatible_same_value_range":[.7545,.755],
        },
        "Zhu_2025_public_abstract":{
            "stage":1,"endpoint":"CSS","C_index_training_external":[.785,.729],
            "publicly_stated_diagnosis_window":[2010,2019],
            "reference_numbers_Zhou_Yue_Lei_Zhang":[17,18,19],
        },
        "Hu_2019_initial_official_indexed_p924_abstract":{
            "stage_I_n":51,"stage_IA_IB":[12,39],"recurrences":20,"deaths":3,
            "crude_recurrence_fraction_not_survival_estimate":rounded(F(20,51))},
    }

if __name__=="__main__":
    serial=dumps(main(),ensure_ascii=False,indent=2,sort_keys=True)+"\n"
    if "--check" in argv:
        if Path(__file__).with_name("results.json").read_bytes()!=serial.encode():
            raise SystemExit("results.json differs")
    else:
        print(serial,end="")

