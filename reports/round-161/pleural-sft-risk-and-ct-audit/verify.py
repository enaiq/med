#!/usr/bin/env python3
"""Recompute published chest-SFT aggregate statistics. Python 3 standard library."""
import json
from fractions import Fraction as Q
from math import comb, erfc, sqrt
from decimal import Decimal, ROUND_HALF_UP

def show(q, places=9):
    return round(float(q), places)

def printed(x, places):
    return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-places),
                                       rounding=ROUND_HALF_UP))

def fisher(a, b, c, d):
    n, g, k = a+b+c+d, a+b, a+c
    w = lambda x: comb(k, x) * comb(n-k, g-x)
    p = w(a)
    return Q(sum(w(x) for x in range(max(0, g-(n-k)), min(g,k)+1)
                 if w(x) <= p), comb(n,g))

def chi(a,b,c,d,corrected=False):
    n = a+b+c+d
    cross = Q(abs(a*d-b*c))
    if corrected:
        cross = max(Q(0), cross-Q(n,2))
    v = n * cross**2 / ((a+b)*(c+d)*(a+c)*(b+d))
    return show(v), show(erfc(sqrt(float(v)/2)))

def tab(a,b,c,d):
    return {"cells":[[a,b],[c,d]], "Pearson_chi2_and_P":chi(a,b,c,d),
            "Yates_chi2_and_P":chi(a,b,c,d,True),
            "Fisher_two_sided_P":show(fisher(a,b,c,d))}

def bound(lo,hi,m):
    # The 11 below-5 group includes the minimum, and the 25 above-10 group the maximum.
    # At the relaxed optimum 10 remaining small and 14 medium values reach their upper caps.
    lo,hi,m=map(Q,(lo,hi,m))
    z=(50*m-lo-10*5-14*10-hi)/24
    assert lo < 5 < 10 < z < hi and z>m
    ss=(lo-m)**2 + 10*(5-m)**2 + 14*(10-m)**2 + (hi-m)**2 + 24*(z-m)**2
    return {"quadratic_lower_bound_cm_squared":show(ss), "sample_sd_lower_cm":show(sqrt(ss/49)),
            "population_sd_lower_cm":show(sqrt(ss/50))}

def band(v):
    return ("low" if v<=3 else "intermediate" if v<=5 else "high") if v is not None else "undefined"

def modified(scores, m, nec, derived_table):
    if derived_table and m==4:
        return None
    ms=0 if m==0 else 1 if m<=3 else 2
    return scores+ms+(nec>0 if derived_table else nec>=10)

def main():
    out={}
    out["zhang_2021"]={
        "diameters_printed":{"n":50, "bins":[11,14,25], "limits_cm":[1.8,21.5],
                             "mean_cm":10.56,"pm_cm":3.18},
        "bounds_at_printed_centres":bound("1.8","21.5","10.56"),
        "bounds_allowing_last_digit_rounding":bound("1.85","21.45","10.555"),
        "printed_sd_rounding_upper_cm":3.185,
        "table2_sex_as_printed":tab(9,18,4,4),
        "table2_sex_at_table1_margins":tab(9,16,4,4),
        "table2_primary_positive_control_necrosis":tab(10,15,7,1),
        "risk_counts_positive_control":{"moderate_from_benign":6,"moderate_from_malignant":5,
          "total_benign":25,"total_malignant":8,"Fisher_P":show(fisher(6,19,5,3))},
        "malignant_SFTP":{"count":8,"denominator":33,"percent":show(Q(800,33)),
                          "discussion_percent":21.2,"one_less_percent":show(Q(700,33))}
    }
    assert out["zhang_2021"]["bounds_allowing_last_digit_rounding"]["population_sd_lower_cm"]>3.185
    assert printed(out["zhang_2021"]["table2_sex_at_table1_margins"]["Fisher_two_sided_P"],3)=="0.681"
    assert printed(out["zhang_2021"]["table2_sex_as_printed"]["Fisher_two_sided_P"],3)=="0.433"
    assert printed(out["zhang_2021"]["table2_primary_positive_control_necrosis"]["Fisher_two_sided_P"],3)=="0.039"

    # These are synthetic score-boundary inputs, not patients or attempts to infer patient values.
    rows=[]
    for score,m,percent in [(1,4,0),(2,1,5),(3,5,5),(2,5,10)]:
        x,y=modified(score,m,percent,False),modified(score,m,percent,True)
        rows.append({"synthetic_age_size_subtotal":score,"mitoses_per_10_HPF":m,
                     "necrosis_percent":percent,"demicco_2017_score":x,"demicco_2017_band":band(x),
                     "reisenauer_2018_zhang_2021_table_literal_score":y,
                     "reisenauer_2018_zhang_2021_table_literal_band":band(y)})
    out["score_boundary_examples"]=rows
    assert [d["demicco_2017_band"] for d in rows]==["low","low","intermediate","intermediate"]
    assert [d["reisenauer_2018_zhang_2021_table_literal_band"] for d in rows]==["undefined","intermediate","high","intermediate"]

    xiao={
       "shape":(13,12,20,22,".729"), "contour":(25,0,36,6,".049"),
       "density":(6,19,5,37,".791"), "calcification":(4,21,11,31,".506"),
       "intratumoral_vessels":(15,10,6,36,".000"), "marked_enhancement":(13,12,9,33,".010"),
       "pulmonary_supply":(14,11,3,39,".000"), "pleural_effusion":(5,20,15,27,".174")
    }
    out["xiao_2025"]={k:{"printed_P":p,**tab(a,b,c,d)} for k,(a,b,c,d,p) in xiao.items()}
    out["xiao_2025"]["binary_pulmonary_supply_ROC"]={
       "auc_exact_fraction":str((Q(14,25)+Q(39,42))/2), "auc":show((Q(14,25)+Q(39,42))/2),
       "printed_AUC":0.744,"sensitivity":show(Q(14,25)),"specificity":show(Q(39,42))}
    assert printed(out["xiao_2025"]["binary_pulmonary_supply_ROC"]["auc"],3)=="0.744"
    assert all(printed(out["xiao_2025"][k]["Pearson_chi2_and_P"][1],3) ==
               "0"+xiao[k][-1] for k in ("shape","marked_enhancement","pleural_effusion"))
    assert printed(out["xiao_2025"]["calcification"]["Yates_chi2_and_P"][1],3)=="0.506"

    you={
       "sex":(24,25,4,7,".18",".67"),"symptoms":(21,28,8,3,".14","2.13"),
       "calcification":(4,45,2,9,".66",".20"),"intratumoral_vessels":(6,35,6,4,".009","6.85"),
       "pleural_thickening":(2,47,2,9,".31","1.05"),"effusion":(4,45,5,6,".008","7.09")
    }
    out["you_2017"]={k:{"printed_P":p,"printed_chi2":v,**tab(a,b,c,d)}
                    for k,(a,b,c,d,p,v) in you.items()}
    c,p=out["you_2017"]["sex"]["Yates_chi2_and_P"]
    assert (printed(c,2),printed(p,2))==("0.18","0.67")
    for k in ("calcification","intratumoral_vessels","pleural_thickening","effusion"):
        ptxt,ctxt=you[k][-2:]
        assert printed(out["you_2017"][k]["Yates_chi2_and_P"][1],len(ptxt.split(".")[1]))=="0"+ptxt
        assert float(printed(out["you_2017"][k]["Yates_chi2_and_P"][0],2))==float(ctxt)
    # Published symptoms chi-square 2.13 differs from the exact 2.124934 by 0.005066;
    # the p-value rounds to .14. Keep this separately from the four strict pair controls.
    out["you_2017"]["contrast_subpool"]={"overall":51,"benign_n":41,"malignant_n":10,
        "benign_6_of_41_percent":show(Q(600,41)),"malignant_6_of_10_percent":60.0,
        "all_12_of_51_percent":show(Q(1200,51))}
    liu={"heterogeneous_density":(9,2,4,16,".002"),"tortuous_vessels":(10,1,8,12,".008"),
         "invasion":(6,5,0,20,".001"),"pleural_effusion":(6,5,3,17,".038"),
         "calcification":(2,9,2,18,".6")}
    out["liu_2012_abstract_only"]={k:{"printed_P":p,**tab(a,b,c,d)} for k,(a,b,c,d,p) in liu.items()}
    observed=out["liu_2012_abstract_only"]
    assert all(printed(v["Fisher_two_sided_P"],len(v["printed_P"])-1)=="0"+v["printed_P"]
               for v in observed.values())
    cn={"male":35,"female":36,"malignancy":6,"lower_thoracic_pleura":35,"calcification":10,
        "degeneration":7,"gas_lucency":13,"mild_or_moderate_enhancement":64,
        "marked_enhancement":7,"tortuous_intratumoral_vessels":42}
    out["zhang_2025_domestic_abstract"]={k:{"n":a,"percent":printed(Q(100*a,71).__float__(),1)}
                                       for k,a in cn.items()}
    return out

print(json.dumps(main(), ensure_ascii=False, sort_keys=True, indent=2))
