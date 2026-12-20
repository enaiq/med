#!/usr/bin/env python3
"""Offline audit of the published cohort, Table 1/2/4 and Figure 4 only."""
from itertools import product
from fractions import Fraction as Q
from math import erfc, sqrt
import json

NAMES = ("LR", "KNN", "DT", "RF", "XGBoost")
# Table 4: Accuracy, AUC, sensitivity, specificity, precision, in thousandths.
ROWS = {
    "LR":      (769,841,750,800,857),
    "KNN":     (730,764,706,778,857),
    "DT":      (846,806,813,900,929),
    "RF":      (731,766,733,727,786),
    "XGBoost": (769,732,750,800,857),
}
TOTAL_P, TOTAL_N, VALIDATION_SIZE = 49, 39, 26
# Figure 4 on the official article landing, native 926×868 image.
# Coordinates are pixel centers, with origin top-left; y decreases as TPR rises.
FX0, FX1, FY0, FY1 = Q(123),Q("886.5"),Q("782.5"),Q("26.5")
FX_OBS, FY_OBS = [171,218,266,362,505,696],[556,481,367,140,102,64]
# Digitized visible LR and RF step heights (units 1/20) over 16 FPR intervals.
H = {"LR":[6,8,11,17,17,18,18,18,19,19,19,19,20,20,20,20],
     "RF":[2,4,7,14,16,17,17,17,18,18,19,19,19,19,19,20]}

def same(num,den,k,mode):
    if mode=="floor":
        return k*den <= 1000*num < (k+1)*den
    lo,hi,a=(2*k-1)*den,(2*k+1)*den,2000*num
    return lo <= a and (a <= hi if mode=="closed" else a < hi)

def show(x):
    return round(float(x),12)

def table_for_name(name):
    ac,a,se,sp,prec=ROWS[name]
    out={"published":dict(zip(("accuracy","AUC","sensitivity","specificity","precision"),
                               (v/1000 for v in ROWS[name]))),
         "all_four_at_26":{}, "conditional_rates_at_26":{}, "AUC_on_nearest_conditional_rates_class_counts":[]}
    for mode in ("nearest_half_up","closed","floor"):
        all4,only3= [],[]
        for p in range(1,VALIDATION_SIZE):
            n=VALIDATION_SIZE-p
            for tp,tn in product(range(p+1),range(n+1)):
                fp,fn=n-tn,p-tp
                if tp+fp==0:
                    continue
                if (same(tp,p,se,mode) and same(tn,n,sp,mode)
                        and same(tp,tp+fp,prec,mode)):
                    d={"P":p,"N":n,"TP":tp,"FN":fn,"TN":tn,"FP":fp,
                       "accuracy_exact_fraction":str(Q(tp+tn,p+n)),
                       "accuracy_from_matrix":show(Q(tp+tn,p+n))}
                    only3.append(d)
                    if same(tp+tn,p+n,ac,mode):
                        all4.append(d)
        out["all_four_at_26"][mode]=all4
        out["conditional_rates_at_26"][mode]=only3
    for c in out["conditional_rates_at_26"]["nearest_half_up"]:
        den=2*c["P"]*c["N"]
        numer=(Q(a,1000)*den)
        low=numer.numerator//numer.denominator
        modes=("nearest_half_up","closed","floor")
        out["AUC_on_nearest_conditional_rates_class_counts"].append({
            "P":c["P"],"N":c["N"],"rank_halfwins_denominator":den,
            "neighbor_rank_grid":[[k,show(Q(k,den))] for k in (low,low+1)],
            "grid_compatible":{mode:[k for k in range(den+1) if same(k,den,a,mode)]
                               for mode in modes}})
    return out

def candidate_axis(zero,one,measured,upper):
    # Give each axis endpoint up to two image pixels of shift in either direction.
    # At every such axis, let each independent observed feature be within 2 px
    # of an integer-lattice coordinate. Existence, not uniqueness of real size.
    enabled=[]
    for den in range(1,upper+1):
        fit=False
        for z,o in product(range(-2,3),repeat=2):
            grid=[zero+z+(one+o-zero-z)*Q(j,den) for j in range(den+1)]
            if all(min(abs(q-p) for q in grid)<=2 for p in measured):
                fit=True
                break
        if fit:
            enabled.append(den)
    return enabled

def figure():
    ns=candidate_axis(FX0,FX1,FX_OBS,TOTAL_N)
    ps=candidate_axis(FY0,FY1,FY_OBS,TOTAL_P)
    effective=[{"P":p,"N":n,"size":p+n} for p,n in product(ps,ns)]
    assert ps==[20,40] and ns==[16,32]
    areas={}
    for name,seq in H.items():
        assert len(seq)==16 and seq==sorted(seq)
        n=sum(seq)
        q=Q(n,16*20)
        m=table_for_name(name)["conditional_rates_at_26"]["nearest_half_up"][0]
        f,t=Q(m["FP"],m["N"]),Q(m["TP"],m["P"])
        k=int(16*f)
        assert Q(k,16)<f<Q(k+1,16)
        geometry_y=Q(seq[k],20)
        areas[name]={"TPR_step_heights_in_units_of_1_over_20":seq,
                     "rank_area_numerator_over_320":n,
                     "area":show(q),"published":ROWS[name][1]/1000,
                     "same_3_decimal_print":same(n,320,ROWS[name][1],"nearest_half_up"),
                     "Table4_operating_point":{"FPR":show(f),"TPR":show(t),
                          "Figure4_TPR_at_same_FPR":show(geometry_y),
                          "image_TPR_minus_Table4_TPR":show(geometry_y-t)}}
    return {"axis_pixels":[float(x) for x in [FX0,FX1,FY0,FY1]],
            "x_anchor_pixels":FX_OBS,"y_anchor_pixels":FY_OBS,
            "candidate_P_class_grid_up_to_49":ps,"candidate_N_class_grid_up_to_39":ns,
            "joint_grid_candidates":effective,"step_areas":areas}

def baseline():
    a,b,c,d=20,29,15,24
    n=a+b+c+d
    chi=Q(n*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))
    printed=Q(500,1000)
    pp=erfc(sqrt(float(chi)/2))
    p_from_printed_stat=erfc(sqrt(float(printed)/2))
    return {"Table1_sex":{"PD_male_female":[a,b],"control_male_female":[c,d],
                          "printed_chi_square":float(printed),"printed_P":.823,
                          "Pearson_chi_square":show(chi),"Pearson_P":round(pp,12),
                          "P_implied_by_printed_chi_square_df1":round(p_from_printed_stat,12)},
            "Table1_age_printed_P":.053,
            "Table2_ganglion_cell_complex":{"A6_printed_P":.164,"A9_printed_P":.017,
                "Chinese_abstract_significant_area":"A9","English_abstract_named_area":"A6"}}

def main():
    out={"cohort":{"PD":TOTAL_P,"control":TOTAL_N,"train":62,"validation":VALIDATION_SIZE},
         "Table4":{name:table_for_name(name) for name in NAMES},
         "Figure4":figure(),"other_printed_comparisons":baseline()}
    T=out["Table4"]
    classes=[[(v["P"],v["N"]) for v in T[name]["conditional_rates_at_26"]["nearest_half_up"]] for name in NAMES]
    assert classes==[[(16,10)],[(17,9)],[(16,10)],[(15,11)],[(16,10)]]
    assert T["KNN"]["all_four_at_26"]["nearest_half_up"] == []
    assert [bool(T[k]["AUC_on_nearest_conditional_rates_class_counts"][0]["grid_compatible"]["nearest_half_up"]) for k in NAMES]==[True,False,True,False,False]
    assert not T["XGBoost"]["AUC_on_nearest_conditional_rates_class_counts"][0]["grid_compatible"]["floor"]
    assert all(k["same_3_decimal_print"] for k in out["Figure4"]["step_areas"].values())
    assert round(out["other_printed_comparisons"]["Table1_sex"]["Pearson_P"],3)==.823
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
