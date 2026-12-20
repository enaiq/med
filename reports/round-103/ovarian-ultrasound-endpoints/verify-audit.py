#!/usr/bin/env python3
"""Published aggregates only. Optional code validation parses authors' public config literals."""
import argparse
import ast
import json
import math
from fractions import Fraction as F
from pathlib import Path

S = json.loads(Path(__file__).with_name("source-values.json").read_text())
parser = argparse.ArgumentParser()
parser.add_argument("--code-cache", type=Path, help="locally saved public static files, with names in sources.md")
opt = parser.parse_args()


def nearly(x, printed):
    midpoint = F(printed)
    half = F(1, 2 * 10**len(printed.split(".")[-1]))
    return midpoint-half <= x < midpoint+half


def r(x):
    return round(float(x), 8)


def chi2(table, yates=False):
    rs=[sum(row) for row in table]
    cs=list(map(sum,zip(*table)))
    n=sum(rs)
    chisq=F(0)
    for i,rsum in enumerate(rs):
        for j,csum in enumerate(cs):
            expectation=F(rsum*csum,n)
            d=abs(table[i][j]-expectation)
            if yates:
                d=max(F(0),d-F(1,2))
            chisq+=d*d/expectation
    return {"chi2":r(chisq),"two_sided_p":r(math.erfc(math.sqrt(float(chisq)/2)))}


def fisher2(table):
    a,b=table[0];c,d=table[1]
    n=a+b+c+d
    row1=a+b
    c1=a+c
    freq=lambda k:math.comb(row1,k)*math.comb(n-row1,c1-k)
    fi=freq(a)
    return r(F(sum(freq(k) for k in range(max(0,row1+c1-n),min(row1,c1)+1) if freq(k)<=fi),math.comb(n,c1)))


def confusion_matches(p,n,vals):
    return [[tp,p-tp,tn,n-tn] for tp in range(p+1) for tn in range(n+1)
            if all(nearly(x,v) for x,v in zip((F(tp+tn,p+n),F(tp,p),F(tn,n)),vals))]


def auc_on_pairs_bounds(p,n,printed):
    grid=2*p*n
    possible=[k for k in range(grid+1) if nearly(F(k,grid),printed)]
    k0=math.floor(F(printed)*grid)
    return {"matching_twice_u":possible,
            "neighbour_values_for_display":([r(F(k0,grid)),r(F(k0+1,grid))]
                if not possible else [])}

def t_two_estimates(n0,n1,m0,m1,s0,s1):
    a=F(n0-1)*s0*s0 + F(n1-1)*s1*s1
    p=math.sqrt(a/(n0+n1-2)*(F(1,n0)+F(1,n1)))
    w=math.sqrt(s0*s0/n0+s1*s1/n1)
    return {"pooled_abs_t":r((m1-m0)/p),"welch_abs_t":r((m1-m0)/w)}

def assigned(tree,name):
    return next(item.value for item in tree.body if isinstance(item,ast.Assign) and any(
        isinstance(x,ast.Name) and x.id==name for x in item.targets))

def getkw(node,k):
    return next(a.value for a in node.keywords if a.arg==k)

def static_split(tree,paired):
    node=assigned(tree,"data")
    p={k:ast.literal_eval(getkw(getkw(node,k),"split")) for k in ("train","val","test")}
    if paired:
        p["train_second_domain"]=ast.literal_eval(getkw(getkw(node,"train"),"B_split"))
    return p


h=S["hong_2026"]
tm=h["table_1_menopause_pre_post"]
tc=h["table_1_CA125_35_or_less_other"]
k0,k1=h["patient_class_n_benign_malignant"]
(m0,s0),(m1,s1)=[list(map(F,x)) for x in h["table_1_age_mean_sd"]]
hh=F(1,20)
nn,pp=h["methods_patients_benign_malignant_train_valid_test"][-1]
test_images=h["methods_images_train_valid_test"][-1]
diagnostic={}
nmatched=0
for t in ("table_2_typical","table_3_random","table_4_readers"):
    diagnostic[t]={}
    for model,vals in h[t].items():
        a,*d=vals
        f=confusion_matches(pp,nn,d)
        nmatched+=bool(f)
        diagnostic[t][model]={"candidate_at_35_patients_tp_fn_tn_fp": f,
                             "if_unweighted_empirical_auc_at_14_by_21":auc_on_pairs_bounds(pp,nn,a)}
        if t=="table_2_typical":
            diagnostic[t][model]["correct_count_if_single_pooled_accuracy_over_209_images"]=[
                k for k in range(test_images+1) if nearly(F(k,test_images),d[0])]
        if t=="table_4_readers" and len(f)==1:
            tp,fn,tn,fp=f[0]
            diagnostic[t][model]["binary_call_balanced_accuracy_matches_AUC"]=nearly((F(tp,tp+fn)+F(tn,tn+fp))/2,a)
rh={"menopause_Pearson":chi2(tm),"menopause_Yates":chi2(tm,True),
    "menopause_two_sided_Fisher_p":fisher2(tm),"CA125_Pearson_positive_control":chi2(tc),
    "age_as_printed":t_two_estimates(k0,k1,m0,m1,s0,s1),
    "age_sup_after_one_decimal_rounding":t_two_estimates(k0,k1,m0-hh,m1+hh,s0-hh,s1-hh),
    "number_of_diagnostic_triples_closed_at_35_patients":nmatched,
    "diagnostic_tables":diagnostic,
    "Swin_minus_DenseNet_random_specificity_pp":r(100*(F(h["table_3_random"]["Swin Transformer-Tiny"][3])-F(h["table_3_random"]["DenseNet121"][3]))),
    "VGG_random_minus_typical_auc":r(F(h["table_3_random"]["VGG19_bn"][0])-F(h["table_2_typical"]["VGG19_bn"][0]))}

m=S["mmotu_preprint_v4"]
f=m["figure_2"]
images=m["table_1_images_by_group_in_figure_order"]
patients=m["table_1_patients_by_group_in_figure_order"]
assert list(map(sum,f.values()))==images
norm=m["figure_2_category_order"].index("normal ovary")
p=S["pmffnet_2024"]
pmtags=p["IoU_Dice_percent"]
pm={}
for prefix in ("2d","ceus"):
    common={}; per={}
    for table,rows in pmtags.items():
        if not table.startswith(prefix):
            continue
        bad=sum(F(i)-F(d)>F(1,100) for i,d in rows.values())
        per[table]={"Dice_below_IoU_past_two_decimal_rounding":bad,"total_rows":len(rows)}
        for model,vs in rows.items():
            if model in common: assert vs==common[model]
            common[model]=vs
    gaps=[F(i)-F(d) for i,d in common.values()]
    bad=[x for x in gaps if x>F(1,100)]
    pm[prefix]={"per_table":per,"unique_rows":len(gaps),"unique_rows_with_nonoverlapping_reversal":len(bad),
                "reversal_range_percentage_points":[r(min(bad)),r(max(bad))]}
expected_removed=[u-f[k][norm] for k,u in zip(f,images)]
tr,va,te=p["table_1_OTU_2D_train_valid_test_images"]

c=S["mmotu_public_code"]
cv=c["derived_from_static_configs"]
iters,every=c["2d_to_ceus_published_example_total_iter_interval"]
if opt.code_cache:
    names=(("2d_direct","data-base.py",False),("2d_to_ceus","data-adap.py",True))
    for key,name,paired in names:
        assert static_split(ast.parse((opt.code_cache/name).read_text()),paired)==cv[key]
    main=ast.parse((opt.code_cache/"ds2-seg-transform.py").read_text())
    assert [ast.literal_eval(assigned(main,"total_iters")),
            ast.literal_eval(getkw(assigned(main,"evaluation"),"interval"))]==[iters,every]
rc={"val_test_exact_same_split_string_per_static_config": {k:v["val"]==v["test"] for k,v in cv.items()},
    "periodic_evaluation_calls_at_positive_multiples_of_interval": iters//every}

u=S["um_tota_2026"]
n=u["table_4_patient_disjoint_test_images"]
def exact_correct(per):
    return [x for x in range(n+1) if nearly(100*F(x,n),per)]
acc2=u["table_4_imageCV_and_patientDisjoint_accuracy_percent"]
old8=exact_correct(m["table_10_OTU2D_8class_EfficientNetV2_M_top1_pct"])
new8=exact_correct(acc2["eight_class"][1])
new3=exact_correct(acc2["three_class"][1])
assert all(len(z)==1 for z in (old8,new8,new3))
target_n=f["OTU_2d_test"][-1]
def student4_two_sided(t):
    t=abs(float(t))
    z=t/math.sqrt(t*t+4)
    return 1-1.5*z+0.5*z*z*z

nst=u["table_3_paired_folds"]
assert nst==5
(mx,sx),(my,sy)=[list(map(F,u["table_3_8class_mean_sd_percentage"][k])) for k in ("CNN-MTL","UM-TOTA")]
mt={}
for name,eps in [("as_printed",F()),("with_two_decimal_percentage_rounding",F(1,100))]:
    ts=math.sqrt(nst)*float((abs(mx-my)+eps)/(abs(sx-sy)-eps))
    mt[name]={"max_abs_t":r(ts),"two_sided_p_minimum":r(student4_two_sided(ts)),
              "one_sided_p_minimum":r(student4_two_sided(ts)/2)}
mcontrol=[]
for t,p0 in u["table_7_same_folds_printed_t_p_controls"]:
    sval=abs(F(t))
    pa=student4_two_sided(sval+F(1,200))
    pb=student4_two_sided(sval-F(1,200))
    mid=F(p0)
    mcontrol.append(mid+F(1,2000)>pa and mid-F(1,2000)<pb)
mm={"patient_counts_2d_ceus": [sum(patients[:2]),sum(patients[2:])],
    "um_tota_OTU_2D_excess_patient_count_vs_source_table":u["reported_OTU_2D_patients"]-sum(patients[:2]),
    "original_table_1_and_figure_2_images_close":True,
    "normal_exclusion_2d_train_test": [f["OTU_2d_train"][norm],f["OTU_2d_test"][norm]],
    "pmffnet_margins_after_removing_normal_by_official_split":expected_removed[:2],
    "pmffnet_margin_matches_official_minus_normal_and_inner_80_20": [tr+va,te]==expected_removed[:2] and F(tr,tr+va)==F(4,5),
    "official_test_8class_original_and_um_tota_correct_counts":old8+new8,
    "um_tota_table_3_8class_five_fold_p_bounds":mt,
    "um_tota_table_7_same_folds_t_p_rounding_controls":mcontrol,
    "official_test_8class_um_tota_minus_original_accuracy_percentage_points":r(F(acc2["eight_class"][1])-F(m["table_10_OTU2D_8class_EfficientNetV2_M_top1_pct"])),
    "3class_um_tota_test_correct_count":new3[0],
    "3class_um_tota_total_and_only_malignant_histotype_images": [n,target_n],
    "3class_um_tota_malignant_tp_bounds_from_overall_correctness_alone": [max(0,new3[0]-(n-target_n)),min(target_n,new3[0])]}
print(json.dumps({"hong":rh,"benchmark_and_tasks":mm,"pmffnet_dice_vs_iou":pm,"mmotu_code":rc},indent=2,sort_keys=True,ensure_ascii=False))
