"""Reproduce published aggregate checks; Python 3 standard library, offline."""
import itertools
import json
from fractions import Fraction as F
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def rat(x):
    return F(str(x))

def out(x):
    return round(float(x), 12)

def pct(x):
    return out(100 * x)

def interval(q, percent=True):
    x = rat(q)
    half_printed_step = F(1, 2 * 10**len(str(q).partition(".")[2]))
    d = 100 if percent else 1
    return ((x - half_printed_step) / d, (x + half_printed_step) / d)

def boxed(f, *boxes):
    v = [f(*r) for r in itertools.product(*boxes)]
    return (min(v), max(v))

def gap(x, y):
    return max(F(0), y[0] - x[1], x[0] - y[1])

def infer_prev_ppv(v, se, sp):
    return v * (1 - sp) / (v * (1 - sp) + (1 - v) * se)

def infer_prev_npv(v, se, sp):
    return sp * (1 - v) / (sp * (1 - v) + v * (1 - se))

def metrics(m):
    t, u, v, w = m
    return {"ACC": F(t + w, sum(m)), "Se": F(t, t + u), "Sp": F(w, v + w),
            "PPV": F(t, t + v), "NPV": F(w, w + u)}

def bps(q):
    return [pct(m) for m in q]

song = data["song"]
assert song["GBM"] + song["PCNSL"] == song["total_people"]
assert sum(r["n"] for r in song["combined"].values()) == song["total_people"]

combined = {}
for k, row in song["combined"].items():
    b = {metric: interval(row[metric]) for metric in ("ACC", "Se", "Sp", "PPV", "NPV")}
    sa = (min(b["Se"][0], b["Sp"][0]), max(b["Se"][1], b["Sp"][1]))
    va = (min(b["PPV"][0], b["NPV"][0]), max(b["PPV"][1], b["NPV"][1]))
    p_by_ppv = boxed(infer_prev_ppv, b["PPV"], b["Se"], b["Sp"])
    p_by_npv = boxed(infer_prev_npv, b["NPV"], b["Se"], b["Sp"])
    a, n = rat(row["ACC"])/100, row["n"]
    counts = sorted(range(n+1), key=lambda t: (abs(F(t,n)-a),t))
    feasible = [t for t in range(n+1) if b["ACC"][0] <= F(t,n) <= b["ACC"][1]]
    assert not feasible and gap(sa,b["ACC"]) > 0 and gap(va,b["ACC"]) > 0
    assert gap(p_by_ppv,p_by_npv) > 0
    combined[k] = {"reported_ACC_rounding_band_percent": bps(b["ACC"]),
        "common_matrix_ACC_by_Se_Sp_percent": bps(sa),
        "minimum_Se_Sp_vs_reported_ACC_gap_pp": pct(gap(sa,b["ACC"])),
        "common_matrix_ACC_by_PPV_NPV_percent": bps(va),
        "minimum_PPV_NPV_vs_reported_ACC_gap_pp": pct(gap(va,b["ACC"])),
        "compatible_ACC_correct_counts_at_printed_n": feasible,
        "two_nearest_correct_count_rates_at_printed_n":
            [{"correct": t,"n":n,"percent":pct(F(t,n))} for t in counts[:2]],
        "positive_prevalence_from_PPV_percent":bps(p_by_ppv),
        "positive_prevalence_from_NPV_percent":bps(p_by_npv),
        "minimum_prevalence_gap_pp":pct(gap(p_by_ppv,p_by_npv))}

st = data["han"]["table2_headache_dizziness_nausea"]
body = data["han"]["body_headache_dizziness_nausea"]
han = {}
for label, record in st.items():
    a,b = map(sum,zip(record["train"],record["test"]))
    assert [a,b] == record["overall"]
    assert interval(record["printed_pct"])[0] <= F(a,b) <= interval(record["printed_pct"])[1]
    swapped_label = next(r for r in st if r != label)
    assert (a,b,record["printed_pct"]) == (body[swapped_label]["num"],body[swapped_label]["den"],body[swapped_label]["printed_pct"])
    han[label] = {"table_percent":pct(F(a,b)),"table_num_den":[a,b],
                 "same_fraction_attached_to_body_label":swapped_label}
p, n = st["aGBM"]["overall"][1], st["PCNSL"]["overall"][1]
by_model = data["han"]["table5_model1_overall"]
valid = []
for t,w in itertools.product(range(1,p+1),range(1,n+1)):
    m = [t,p-t,n-w,w]
    v = metrics(m)
    if all(interval(by_model[k],False)[0] <= q <= interval(by_model[k],False)[1] for k,q in v.items()):
        valid.append((m,v))
assert len(valid) == 1
m,v = valid[0]
han_control = {"conditional_positive_label":"aGBM","TP_FN_FP_TN":m,
               "rate":{k:out(q) for k,q in v.items()}}

liu = data["liu"]
n = liu["GBM"] + liu["PCNSL"] + liu["single_metastatic_tumor"]
scores = {k:F(t,n) for k,t in liu["correct_counts"].items()}
winner = max(scores, key=scores.get)
named = liu["abstract_named_top"]
assert winner != named
assert all(interval(liu["abstract_printed_percent"][k])[0] <= scores[k] <= interval(liu["abstract_printed_percent"][k])[1] for k in (winner,named))

folds = {}
for k, example in data["synthetic_fold_matrices_TP_FN_FP_TN"].items():
    ms = [metrics(x) for x in example]
    folds[k] = {f:out(sum((r[f] for r in ms), F(0))/len(example)) for f in ("ACC","Se","Sp")}

ctl = song["cited_kunimatsu"]
mx = song["whole_data_multiplicity"]
res = {
    "song_combined":combined,
    "song_explicit_train_comparison":{"p_exceeds_alpha":rat(song["train_multi_vs_T1_p"]) > rat(song["comparison_alpha"])},
    "song_enhancement_comparison":{"printed_GBM_heterogeneous_minus_preceding_homogeneous_pp":
        out(rat(song["train_GBM_heterogeneous_percent"])-rat(song["preceding_text_GBM_homogeneous_literature_percent"])),
        "field_roles":"100 percent training cases with heterogeneous enhancement; 25 percent nearby text for homogeneous enhancement; Yu 25 percent is non-enhancing volume-ratio cutoff"},
    "song_control_whole_data_multiplicity":{k:pct(F(x["num"],x["den"])) for k,x in mx.items()},
    "song_reference_controls":{"kunimatsu_test_accuracy_percent":pct(F(ctl["test_correct"],ctl["test_n"])),
        "xia_group_counts_add_to_reported_n":song["cited_xia"]["PCNSL"]+song["cited_xia"]["GBM"]==song["cited_xia"]["n"]},
    "han_symptom_groups":han,
    "han_PCNSL_minus_aGBM_symptom_percent_points":pct(F(*st["PCNSL"]["overall"])-F(*st["aGBM"]["overall"])),
    "han_model1_overall_positive_control":han_control,
    "liu_abstract_top_accuracy":{
         "group_total":n,"top_algorithm_by_count":winner,"named_top_algorithm":named,
         "correct_counts":liu["correct_counts"],
         "accuracy_percent":{k:pct(v) for k,v in scores.items()},
         "leader_over_named_pp":pct(scores[winner]-scores[named])},
    "synthetic_equal_fold_macro_mean_examples":folds}
print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))
