#!/usr/bin/env python3
"""R141: offline replay of published cohort totals, performance, and an aggregate ROC position.
Standard library only. No images or person-level records are read or returned.
"""
from itertools import product
from fractions import Fraction as F
from math import comb, exp, erfc, log, pi, prod, sqrt
import json

# Xia et al., printed pp. 1431–1433. Cases = FNCLCC G2–3, controls = G1.
COHORTS = {
    "Qingdao_train": dict(high=[4,1,26,3], low=[25,3,50,4], male_high=23, male_low=39),
    "Ningxia_external": dict(high=[4,1,17,1], low=[17,1,32,4], male_high=12, male_low=27),
}
PERF = {
    "Qingdao_train": {
        "clinical": ["0.923", "0.836", "0.941", "0.793"],
        "DL":       ["0.984", "0.974", "0.971", "0.976"],
        "DLN":      ["0.988", "0.974", "0.971", "0.976"],
    },
    "Ningxia_external": {
        "clinical": ["0.530", "0.481", "0.826", "0.333"],
        "DL":       ["0.878", "0.831", "0.783", "0.852"],
        "DLN":      ["0.882", "0.857", "0.783", "0.889"],
    },
}

def compatible(x, printed):
    # Half-open rounding window for a three-decimal nonnegative number.
    eps = F(1, 2000)
    return F(printed)-eps <= x < F(printed)+eps

def mat_rows(H, L, rates):
    _, a, se, sp = rates
    return [[t,H-t,L-s,s] for t in range(H+1) if compatible(F(t,H),se)
            for s in range(L+1) if compatible(F(s,L),sp)
            if compatible(F(t+s,H+L),a)]

def stage_sex_margins(high, low, male_high, male_low):
    H, L = sum(high), sum(low)
    return {
        "published_grade_by_stage": [high,low],
        "grade_totals": [H,L],
        "male_by_grade": [male_high,male_low],
        "female_by_grade": [H-male_high,L-male_low],
        "minimum_stage_III_high_by_sex": [
            max(0, high[2]-(H-male_high)), max(0, high[2]-male_high)],
        "same_AJCC8_and_grade_mismatches_I_high_II_low": [high[0],low[1]],
        "would_require_at_least_this_many_N1_M0_if_low_grade_stage_III_is_same_AJCC8": low[2],
    }

def allowed_male_by_stage(s, m):
    return [x for x in product(*(range(x+1) for x in s)) if sum(x)==m]

# State k encodes how many of the two sex cells per stage have already been
# placed below the next score. Relative order within a stage is fixed and
# common to all stages; ordering BETWEEN stages is arbitrary in this relaxation.
RADIX = (1,3,9,27)
MASKS = tuple(tuple(i for i in range(8) if m & (1<<i)) for m in range(256))
STATES = []
for k in range(81):
    t = tuple((k//q)%3 for q in RADIX)
    earlier = tuple(2*j+i for j,value in enumerate(t) for i in range(value))
    options = tuple((k+RADIX[j],2*j+v) for j,v in enumerate(t) if v<2)
    STATES.append((earlier, options))

def monotone_sex_rank_max(high8, low8):
    # Twice concordant pair count, including one unit for a tie.
    dp = [-1]*81
    dp[0] = 0
    for k,(earlier, options) in enumerate(STATES):
        n_below = sum(low8[i] for i in earlier)
        for nxt, group in options:
            add = high8[group]*(2*n_below+low8[group])
            dp[nxt] = max(dp[nxt],dp[k]+add)
    return dp[-1]

def brute_joint(c, target):
    h,l,mh,ml = c["high"],c["low"],c["male_high"],c["male_low"]
    H,L = sum(h),sum(l)
    pos, neg = allowed_male_by_stage(h,mh),allowed_male_by_stage(l,ml)
    need,_,want_fp,_ = target
    free_auc = 0
    sex_max = [0,0]
    free_min_fp, free_matches = L+1,0
    max_tp_at_reported_fp = -1
    empirical_auc_target = "0.923" if H==34 else "0.530"
    matched_max_rank_aucs = set()
    for p,n in product(pos,neg):
        highs = tuple(x for g,m in zip(h,p) for x in (g-m,m))
        lows  = tuple(x for g,m in zip(l,n) for x in (g-m,m))
        here_auc = sum(u*v for u,v in zip(highs,lows)) + sum(
            2*max(highs[i]*lows[j],highs[j]*lows[i])
            for i in range(8) for j in range(i))
        free_auc = max(free_auc,here_auc)
        if compatible(F(here_auc,2*H*L), empirical_auc_target):
            matched_max_rank_aucs.add(here_auc)
        for order in (0,1):
            ix = tuple((i^order) for i in range(8))
            sex_max[order] = max(sex_max[order],
                monotone_sex_rank_max(tuple(highs[i] for i in ix),tuple(lows[i] for i in ix)))
        # Eight anonymous category bins are kept local; only extrema/counts are returned.
        sh=[0]*256;sl=[0]*256
        for m in range(1,256):
            b=m&(-m);j=b.bit_length()-1
            sh[m]=sh[m-b]+highs[j];sl[m]=sl[m-b]+lows[j]
        for t,s in zip(sh,sl):
            if t>=need: free_min_fp=min(free_min_fp,s)
            if s<=want_fp: max_tp_at_reported_fp=max(max_tp_at_reported_fp,t)
            if t==need and s==want_fp: free_matches+=1
    return {
        "marginal_joint_table_count": [len(pos),len(neg),len(pos)*len(neg)],
        "any_rule_minimum_FP_for_TP_ge_printed": free_min_fp,
        "any_rule_maximum_TP_for_FP_le_printed": max_tp_at_reported_fp,
        "number_of_abstract_joint_table_and_threshold_rule_pairs_matching": free_matches,
        "halfwin_AUC_denominator_twice_pairs": 2*H*L,
        "maximum_halfwin_numerator_arbitrary_interaction": free_auc,
        "maximum_AUC_arbitrary_interaction": float(F(free_auc,2*H*L)),
        "values_rounding_to_printed_AUC_among_unconstrained_optima_twice_wins": sorted(matched_max_rank_aucs),
        "max_halfwin_numerator_common_sex_order_female_first_male_first": sex_max,
        "max_AUC_common_sex_order_either_direction": float(F(max(sex_max),2*H*L)),
    }

def sf3(x):
    return erfc(sqrt(x/2))+sqrt(2*x/pi)*exp(-x/2)

def pearson(high,low):
    H,L = sum(high),sum(low); N = H+L
    return sum(((a-(a+b)*H/N)**2)/((a+b)*H/N) +
               ((b-(a+b)*L/N)**2)/((a+b)*L/N) for a,b in zip(high,low))

def fisher_freeman_halton(high, low):
    margins=[a+b for a,b in zip(high,low)]
    H=sum(high)
    def weight(row):
        return prod(comb(n,x) for n,x in zip(margins,row))
    observed=weight(high)
    allweights=0
    for row in product(*(range(n+1) for n in margins)):
        if sum(row)==H:
            a=weight(row)
            if a<=observed: allweights+=a
    return float(F(allweights,comb(sum(margins),H)))

def standard_logit(xs, high, low):
    a,b=log(sum(high)/sum(low)),0.0
    for _ in range(25):
        z=[1/(1+exp(-(a+b*x))) for x in xs]
        weights=[p*(1-p)*(u+v) for p,u,v in zip(z,high,low)]
        err=[u-p*(u+v) for p,u,v in zip(z,high,low)]
        W=sum(weights); W1=sum(x*w for x,w in zip(xs,weights))
        W2=sum(x*x*w for x,w in zip(xs,weights)); det=W*W2-W1*W1
        e=sum(err); e1=sum(x*i for x,i in zip(xs,err))
        da=(W2*e-W1*e1)/det;db=(W*e1-W1*e)/det
        if max(abs(da),abs(db))<1e-14: break
        a+=da; b+=db
    se=sqrt(W/det);q=1.959963984540054
    return {"OR":exp(b), "CI95_Wald":[exp(b-q*se),exp(b+q*se)],"P_Wald":erfc(abs(b)/se/sqrt(2))}

def table_models(c):
    h,l,mh,ml=c["high"],c["low"],c["male_high"],c["male_low"]
    H,L=sum(h),sum(l)
    cat=max(F(h[i]*l[j],h[j]*l[i]) for i in range(4) for j in range(4))
    cut=max(F(sum(h[i] for i in ix)*sum(l[i] for i in range(4) if i not in ix),
              sum(l[i] for i in ix)*sum(h[i] for i in range(4) if i not in ix))
            for ix in MASKS[1:15])
    q=pearson(h,l)
    return {"AJCC_Pearson_df3":q,"AJCC_Pearson_P":sf3(q),
            "AJCC_Fisher_Freeman_Halton_two_sided_P":fisher_freeman_halton(h,l),
            "AJCC_unweighted_per_stage_unit":standard_logit([1,2,3,4],h,l),
            "max_unadjusted_pairwise_stage_OR_both_directions":float(cat),
            "max_unadjusted_binary_stage_pool_OR_both_directions":float(cut),
            "female_vs_male_unweighted":standard_logit([0,1],[mh,H-mh],[ml,L-ml])}

def fig1():
    # Aggregate coordinates, not image content. The review viewport was made
    # from the original Fig 1 area, print p. 1433, at scale 2.8 per PDF point.
    x0,x1,y0,y1 = 72,348,332,54
    x,y = 150,56
    k=4
    fpr_hi=F(x+k-(x0-k),(x1-k)-(x0-k))
    tpr_lo=F(y0-k-(y+k),(y0-k)-(y1-k))
    # For a probabilistic point between finite neighboring thresholds, the
    # mean positive-class fraction is fixed per cell. At least one stage III
    # sex cell has positive-class fraction <= FP / 50 and at least 3 high-grade cases.
    tpr_bound=1-F(3,34)*(1-fpr_hi*F(82,50))
    return {"render_figure_viewport_PDF_points":[182,244,444,386],"render_scale":2.8,
            "viewport_px":[735,398],"axes_px":[x0,x1,y0,y1],"orange_point_px":[x,y],
            "tolerated_error_per_coordinate_px":k,
            "FPR_upper":float(fpr_hi),"TPR_lower":float(tpr_lo),
            "TPR_upper_even_with_linear_interpolation_given_same_feature_cells":float(tpr_bound),
            "comparison_chart_point_near_reported_threshold_px":[130,70],
            "comparison_chart_point_approx_FPR_TPR":[float(F(130-x0,x1-x0)),float(F(y0-70,y0-y1))]}

result={"matrix_order":"TP,FN,FP,TN","cohorts":{}}
for name,c in COHORTS.items():
    H,L=sum(c["high"]),sum(c["low"])
    results={k:{"reported_AUC_Acc_Se_Sp":v,"matrix_candidates":mat_rows(H,L,v),
                "reverse_label_matrix_candidate_count":len(mat_rows(L,H,v))}
             for k,v in PERF[name].items()}
    a=brute_joint(c,results["clinical"]["matrix_candidates"][0])
    result["cohorts"][name]={"table2":stage_sex_margins(**c),"table4":results,
                             "same_two_features":a,"standard_aggregate_logistic":table_models(c)}
x,y=COHORTS.values()
pooled={"high":[a+b for a,b in zip(x["high"],y["high"])],
        "low":[a+b for a,b in zip(x["low"],y["low"])],
        "male_high":x["male_high"]+y["male_high"],
        "male_low":x["male_low"]+y["male_low"]}
result["standard_aggregate_logistic_pooled_sensitivity_control"]=table_models(pooled)
result["Xia_table3_printed"]={
    "unadjusted_AJCC_OR":"38.515","unadjusted_AJCC_CI":["5.585","265.605"],
    "unadjusted_AJCC_P":"<0.001","adjusted_AJCC_OR":"110.369",
    "unadjusted_sex_OR":"0.484","unadjusted_sex_P":"0.084"}
result["figure1A_clinical_curve"]=fig1()
result["RADSARC_R_comparator_not_used_in_replay"]={
    "discovery":170,"external_STRASS":89,"external_AUC_grade":"0.882",
    "external_accuracy_grade":"0.823","external_Se_grade":"0.800","external_Sp_grade":"0.848"}
q=result["cohorts"]["Qingdao_train"]
e=result["cohorts"]["Ningxia_external"]
assert q["table4"]["clinical"]["matrix_candidates"]==[[32,2,17,65]]
assert e["table4"]["clinical"]["matrix_candidates"]==[[19,4,36,18]]
assert all(len(r["matrix_candidates"])==1 for case in (q,e) for r in case["table4"].values())
assert q["same_two_features"]["marginal_joint_table_count"]==[40,520,20800]
assert round(q["standard_aggregate_logistic"]["AJCC_Fisher_Freeman_Halton_two_sided_P"],3)==.120
assert round(e["standard_aggregate_logistic"]["AJCC_Fisher_Freeman_Halton_two_sided_P"],3)==.521
assert q["same_two_features"]["any_rule_minimum_FP_for_TP_ge_printed"]==50
assert q["same_two_features"]["number_of_abstract_joint_table_and_threshold_rule_pairs_matching"]==0
assert e["same_two_features"]["number_of_abstract_joint_table_and_threshold_rule_pairs_matching"]>0
assert q["same_two_features"]["max_halfwin_numerator_common_sex_order_female_first_male_first"]==[4646,3560]
assert q["same_two_features"]["maximum_halfwin_numerator_arbitrary_interaction"]==5244
assert q["same_two_features"]["values_rounding_to_printed_AUC_among_unconstrained_optima_twice_wins"]==[5144]
assert q["table4"]["clinical"]["reverse_label_matrix_candidate_count"]==0
assert result["figure1A_clinical_curve"]["TPR_lower"]>result["figure1A_clinical_curve"]["TPR_upper_even_with_linear_interpolation_given_same_feature_cells"]
print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
