#!/usr/bin/env python3
"""R130: reproducible arithmetic from the public aggregate tables. Python 3 stdlib."""
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt
import json

HONG_T7_TEXT = """
combined .835 .714 .824 .538
entorhinal_L .664 .619 .765 .384
entorhinal_R .720 .762 .706 .468
entorhinal_AI .521 .667 .529 .196
parahippocampal_L .588 .524 .824 .347
parahippocampal_R .507 .476 .647 .123
parahippocampal_AI .611 .381 .882 .263
superior_temporal_L .538 .381 .882 .263
superior_temporal_R .532 .286 .941 .227
superior_temporal_AI .521 .476 .706 .182
middle_temporal_L .611 .381 .941 .322
middle_temporal_R .518 .286 .941 .227
middle_temporal_AI .630 .619 .706 .325
inferior_temporal_L .535 .238 .941 .179
inferior_temporal_R .515 .714 .529 .244
inferior_temporal_AI .599 .476 .882 .359
transverse_temporal_L .557 .524 .706 .230
transverse_temporal_R .518 .238 .941 .179
transverse_temporal_AI .574 .952 .294 .246
"""

HONG_T4 = {
 "group": ([4.390,1.038,.878,1.875,.963,1.339,2.945,.562,1.490,1.875,.901,1.094],
           ".149 .453 .453 .453 .453 .453 .316 .570 .453 .453 .453 .453",2),
 "time": ([22.504,15.395,23.450,17.350,15.877,4.719,52.747,5.411,20.836,6.753,1.535,.008],
          "<.001 <.001 <.001 <.001 <.001 .036 <.001 .027 <.001 .014 .235 .927",1),
 "interaction": ([7.474,2.442,5.256,4.293,3.555,1.640,2.148,1.323,4.407,1.842,2.415,.633],
                 ".007 .153 .031 .041 .069 .233 .175 .290 .041 .211 .153 .531",2)}
HONG_T6 = {
 "AI_group": ([.580,2.245,3.138,3.168,.807,1.403],
              ".560 .212 .130 .130 .535 .369",2),
 "AI_time": ([1.857,2.405,1.355,2.821,5.554,4.393],".208 .181 .244 .181 .108 .108",1),
 "AI_interaction": ([4.257,.406,.959,.712,.568,2.516],".085 .666 .666 .666 .666 .242",2)}

# Deng tables 3–4 aggregation. ACC Sens Spec PPV FPR FNR AUC.
DENG_TEST = """
T3_SVM .773 .800 .746 .762 .254 .200 .794
T3_XGBoost .689 .667 .712 .702 .288 .333 .800
T3_LightGBM .706 .667 .746 .727 .254 .333 .772
T3_TabPFN .765 .800 .729 .750 .271 .200 .823
T4_LR_LASSO .731 .867 .593 .684 .407 .133 .815
T4_TabPFN .740 .833 .644 .704 .356 .167 .823
"""

def round3(q,s):
    return F(s)-F(1,2000)<=q<F(s)+F(1,2000)

def fmt_check(q,s):
    return q<float(s[1:]) if s.startswith("<") else round3(q,s)

def fraction_grid(s,n):
    return [i for i in range(n+1) if round3(F(i,n),s)]

def auc_half_grid(s,m,n):
    return fraction_grid(s,2*m*n)

def chi_group(a,b):
    # Stable loops without sorting; tie direction does not matter.
    sums=[sum(a),sum(b)]; cols=[x+y for x,y in zip(a,b)]
    n=sum(sums)
    return sum((obs-s*c/n)**2/(s*c/n) for row,s in zip((a,b),sums)
                for obs,c in zip(row,cols))

def matching():
    a,b,c=(49,17,21)
    normal=(33,16)
    stable=(14,3)
    prog=(16,5)
    maxima=[3*i for i in stable]
    required_women=(normal[1]+2)//3
    if_all_three_dropped_women=[required_women-stable[1],20-b]
    count_aligned=sum(min(x,y) for x,y in zip(normal,maxima))
    sex_chi=chi_group([normal[0],stable[0],prog[0]],[normal[1],stable[1],prog[1]])
    apoe_chi=chi_group([22,5,15],[27,12,6])
    # p for chi-square df=2, survival exp(-x/2).
    assert round3(sex_chi,"1.620") and round3(exp(-sex_chi/2),".445")
    assert round3(apoe_chi,"7.155") and round3(exp(-apoe_chi/2),".028")
    assert normal[1]-maxima[1]==7 and a-count_aligned==7
    return {"prefilter_normal_stable_progress":[106,20,24],
            "retained_normal_stable_progress":[a,b,c],
            "retained_male_female":[normal,stable,prog],
            "normal_sex_capacity_if_strict_1to3_on_final_anchors":maxima,
            "minimum_female_outside_stated_capacity":normal[1]-maxima[1],
            "minimum_female_anchors_at_cap3":required_women,
            "min_extra_female_anchors_if_earlier_controls_retained":
                if_all_three_dropped_women[0],
            "all_dropped_anchors_n_upper_bound":if_all_three_dropped_women[1],
            "paper_sex_Pearson_control":{"chi2":sex_chi,"p":exp(-sex_chi/2)},
            "paper_APOE_Pearson_control":{"chi2":apoe_chi,"p":exp(-apoe_chi/2)}}

def hong_t7():
    m,n=21,17
    rows=[]
    for nm,auc,se,sp,j in map(str.split,HONG_T7_TEXT.strip().splitlines()):
        tp,=fraction_grid(se,m)
        tn,=fraction_grid(sp,n)
        yy=F(tp,m)+F(tn,n)-1
        assert round3(yy,j)
        ok=auc_half_grid(auc,m,n)
        rows.append({"feature":nm,"printed_AUC_Se_Sp_Youden":[auc,se,sp,j],
                     "TP":tp,"TN":tn,"J":float(yy),"auc_half_wins_twice_candidates":ok})
        assert len(ok)==1
    app,=rows[0]["auc_half_wins_twice_candidates"]
    loo,=auc_half_grid(".513",m,n)
    assert app==596 and loo==366
    return {"cases":m,"controls":n,"all_rows":rows,
            "apparent_half_wins_twice":app,
            "LOO_if_pooled_on_38_subjects_half_wins_twice":loo,
            "apparent_AUC":float(F(app,2*m*n)),"loo_pooled_AUC":float(F(loo,2*m*n)),
            "gap_apparent_minus_LOO":float(F(app-loo,2*m*n)),
            "paper_bootstrap_corrected_numeric_not_an_integer_target":.697}

def bh(p):
    idx=sorted(range(len(p)),key=p.__getitem__)
    q=[None]*len(p)
    lo=1.
    for j in range(len(p),0,-1):
        i=idx[j-1];lo=min(lo,len(p)*p[i]/j);q[i]=lo
    return q

def tail(v,df):
    # Equivalent: asymptotic F(df, infinity), or chi-square(df) at df*v.
    return erfc(sqrt(v/2)) if df==1 else exp(-v)

def bh_audit():
    result={}
    for label,(f,p,df) in (HONG_T4|HONG_T6).items():
        p=p.split()
        qcenter=bh([tail(z,df) for z in f])
        alternative=list(f)
        if label=="time":
            alternative[-1]=0.0084
        if label=="interaction":
            alternative[7]=1.3234
        assert all(abs(a-b)<.0005 for a,b in zip(f,alternative))
        qother=bh([tail(z,df) for z in alternative])
        assert all(fmt_check(x,s) for x,s in zip(qother,p))
        result[label]={"numerator_df":df,"printed_F":f,"printed_P":p,
                       "BH_at_printed_F":qcenter,
                       "match_at_center":sum(fmt_check(x,s) for x,s in zip(qcenter,p)),
                       "BH_all_printed_roundings_witness_input":alternative,
                       "BH_all_printed_roundings_witness_output":qother}
    assert sum(o["match_at_center"] for o in result.values())==52
    return result

def deng_test():
    m,n=60,59
    rows=[]
    for name,acc,se,sp,ppv,fpr,fnr,auc in map(str.split,DENG_TEST.strip().splitlines()):
        tp,=fraction_grid(se,m)
        tn,=fraction_grid(sp,n)
        fn,fp=m-tp,n-tn
        rates=[F(tp+tn,m+n),F(tp,m),F(tn,n),F(tp,tp+fp),F(fp,n),F(fn,m)]
        checks=[round3(q,r) for q,r in zip(rates,(acc,se,sp,ppv,fpr,fnr))]
        assert checks==([False,True,True,True,True,True] if name=="T4_TabPFN" else [True]*6)
        assert auc_half_grid(auc,m,n)
        rows.append({"name":name,"TP_FN_TN_FP":[tp,fn,tn,fp],
                     "match_ACC_Se_Sp_PPV_FPR_FNR":checks,
                     "fraction_Accuracy":str(rates[0]),
                     "printed_ACC_Se_Sp_PPV_FPR_FNR_AUC":[acc,se,sp,ppv,fpr,fnr,auc],
                     "AUC_half_win_count_times_two":auc_half_grid(auc,m,n)})
    return {"n":[m,n],"rows":rows,"TabPFN_T4_minus_T3_TP_TN":[2,-5],
            "reported_T4_thresholds_LR_and_TabPFN":[.258,.353],
            "direct_vs_staged_TabPFN_T4_ACC":
               {"input":float(F(88,119)),"gap_to_breakpoint":float(F(".7395")-F(88,119)),
                "rounded_direct_to_3":".739","rounded_4_then_3":".740"}}

out={"Hong_matching":matching(),"Hong_Table7":hong_t7(),
     "Hong_Table4_and_Table6_BH_reference":bh_audit(),
     "Deng_test_set_threshold_rounding_controls":deng_test()}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
