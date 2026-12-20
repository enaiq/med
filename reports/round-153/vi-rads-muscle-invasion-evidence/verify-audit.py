#!/usr/bin/env python3
"""Published aggregate consistency checks. Uses only the standard library; no network."""
import json
import math
from fractions import Fraction
from pathlib import Path
import sys

def val(x):
    return round(float(x), 12)

def rounded(value, token):
    # The small published values are nonnegative; use conventional nearest
    # and a half-open decimal cell, testing exact values from integer counts.
    scale = 10 ** len(token.partition(".")[2])
    epsilon = Fraction(1, 2 * scale)
    center = Fraction(token)
    return center - epsilon <= value < center + epsilon

def clicks(n, pct):
    return [i for i in range(n + 1) if rounded(100 * Fraction(i, n), pct)]

def one_decimal_padded(token):
    assert token[-1]=="0" and len(token.partition(".")[2])==2
    return token[:-1]

def cohen(c):
    a, b, d, e = c
    N = sum(c)
    observed = Fraction(a + e, N)
    chance = Fraction((a + b) * (a + d) + (d + e) * (b + e), N*N)
    return (observed - chance) / (1 - chance)

def paired_two_sided(m, n, population):
    p = []
    for both in range(max(0,m+n-population),min(m,n)+1):
        x,y=m-both,n-both
        total=x+y
        exact= min(Fraction(1),Fraction(2*sum(math.comb(total,i) for i in range(min(x,y)+1)), 2**total))
        p.append((total,exact))
    return {"discordances_min_max":[min(t for t,_ in p),max(t for t,_ in p)],
            "conditional_two_sided_exact_p_min_max":[val(min(pv for _,pv in p)),val(max(pv for _,pv in p))]}

def auc_de_long(marg_pos, marg_neg, printed):
    # Mathematical (not observed) five-score-bin witness: published two
    # thresholds fix counts in groups 1-2, 3, and 4-5 only. Split wide bins
    # exhaustively; test the ordinal AUC and ordinary DeLong interval.
    P=sum(marg_pos); N=sum(marg_neg)
    a,b,c=marg_pos; f,g,h=marg_neg
    cross=2*(b*f+c*(f+g)) + a*f+b*g+c*h
    for p1 in range(a+1):
        for n1 in range(f+1):
            left=cross+a*n1-p1*f
            for p4 in range(c+1):
                for n4 in range(h+1):
                    twice=left+c*n4-p4*h
                    if not (8555 * 2 * P * N <= twice * 10000 < 8565 * 2 * P * N):
                        continue
                    pos=[p1,a-p1,b,p4,c-p4]
                    neg=[n1,f-n1,g,n4,h-n4]
                    A=twice/(2*P*N)
                    positives=[(sum(neg[:i])+neg[i]/2)/N for i in range(5)]
                    negatives=[(sum(pos[i+1:])+pos[i]/2)/P for i in range(5)]
                    varpos=sum(k*(v-A)**2 for k,v in zip(pos,positives))/(P*(P-1))
                    varneg=sum(k*(v-A)**2 for k,v in zip(neg,negatives))/(N*(N-1))
                    z=1.959963984540054*math.sqrt(varpos+varneg)
                    intervals=[A,A-z,A+z]
                    if [format(q,'.3f') for q in intervals] == printed:
                        return {"compatible_hypothetical_five_bin_counts":[pos,neg],
                                "auc_delong_normal":list(map(val,intervals))}
    return None

def cf(a, b, x):
    # Continued fraction for the regularized incomplete beta.
    sing=1e-300
    c=1.0
    d=1.0-(a+b)*x/(a+1)
    d=1/(d if abs(d)>sing else sing)
    h=d
    for m in range(1,201):
        for aa in (m*(b-m)*x/((a+2*m-1)*(a+2*m)),
                   -(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))):
            d=1+aa*d
            d=1/(d if abs(d)>sing else sing)
            c=1+aa/c
            c=c if abs(c)>sing else sing
            delta=d*c
            h*=delta
        if abs(delta-1)<1e-14:
            return h
    raise RuntimeError("beta continued fraction convergence")

def ibeta(a,b,x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    pref=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):return pref*cf(a,b,x)/a
    return 1-pref*cf(b,a,1-x)/b

def t_p(t,df):
    return ibeta(df/2,.5,df/(df+t*t))

def report(d):
    x=d["xu2024"]; P,N=x["p"],x["n"]
    metrics=[]; counts={}
    for k, printed in x["table3"].items():
        se, sp = [one_decimal_padded(v) for v in printed[:2]]
        tp,=clicks(P,se); tn,=clicks(N,sp)
        fn,fp=P-tp,N-tn
        counts[k]=[tp,fn,tn,fp]
        vals=[Fraction(tp,P),Fraction(tn,N),Fraction(tp,tp+fp),Fraction(tn,tn+fn),Fraction(tp+tn,P+N)]
        digits=[se,sp,printed[2],printed[3],printed[4][:-1] if k=="r1_mp3" else printed[4]]
        metrics.append({"row":k,"count_order_TP_FN_TN_FP":counts[k],
                        "reported_pct":printed,"recomputed_pct":[val(v*100) for v in vals],
                        "matches_by_published_precision":[rounded(v*100,p) for v,p in zip(vals,digits)]})
    k_out={}
    for k, c in x["table5"].items():
        a,b,d1,e=c
        kappa=cohen(c)
        rj=[counts['r'+str(i)+'_'+k] for i in [1,2]]
        pos_expected=[q[0]+q[3] for q in rj]
        pos_other=[a+d1,a+b]
        assert sum(c)==P+N and pos_expected==pos_other
        assert rounded(kappa,x["published_kappas"][k])
        k_out[k]={"reader_positive_margins":pos_other,"kappa":val(kappa)}
    bad=[i['row'] for i in metrics if not all(i["matches_by_published_precision"])]
    assert bad==['r1_bp3']
    ageall,sdall = map(float,x["cohort"])
    agep,sdp = map(float,x["mibc"])
    agen,sdn = map(float,x["nmibc"])
    ages = (P*agep+N*agen)/(P+N)
    pooled_sd = math.sqrt(((P-1)*sdp**2+(N-1)*sdn**2+P*(agep-ages)**2+N*(agen-ages)**2)/(P+N-1))
    min_sd = math.sqrt(((P-1)*(sdp-.005)**2+(N-1)*(sdn-.005)**2)/(P+N-1))
    assert ages+.005 < ageall-.005 and min_sd>sdall+.005
    paired={}
    for g, ix, NN in [('sensitivity',0,P),('specificity',2,N)]:
        m=counts['r1_mp3'][ix]; n=counts['r1_bp3'][ix]
        paired[g]={"mp_bp_correct_counts":[m,n],"denominator":NN,
                   **paired_two_sided(m,n,NN)}
    witness={}
    for modality in ["mp","bp"]:
        a=counts['r2_'+modality+'3']; b=counts['r2_'+modality+'4']
        pos=[a[1],a[0]-b[0],b[0]]
        neg=[a[2],b[2]-a[2],b[3]]
        proof=auc_de_long(pos,neg,x["published_table2_auc_ci_r2"])
        witness[modality]={"grouped_positive_counts":pos,"grouped_negative_counts":neg,
           "same_printed_auc_and_ci_example_if_standard_DeLong": proof}
    Z=d["zhang2024"];p,n=Z["p"],Z["n"]
    tests=Z["quantitative_table2_rates_pct"]
    possible=[[],[]]
    for side, maxn in enumerate([p,n]):
        possible[side]=[nn for nn in range(1,maxn+1) if all(clicks(nn,v[side]) for v in tests.values())]
    assert possible==[[17],[53]]
    a=possible[0][0];b=possible[1][0]
    tab2={}
    for k,v in tests.items():
        A,=clicks(a,v[0]);B,=clicks(b,v[1])
        tab2[k]={"unique_with_common_denominator_TP_FN_TN_FP":[A,a-A,B,b-B],
             "fits_full_19_60":[bool(clicks(p,v[0])),bool(clicks(n,v[1]))]}
    A,=clicks(p,Z["plain_VIRADS_at_4_rate_pct"][0])
    B,=clicks(n,Z["plain_VIRADS_at_4_rate_pct"][1])
    mp,sp,mn,sn=map(float,Z["groups_ADC_mean_sd"])
    tp,tprob=map(float,Z["printed_t_p_ADC"])
    S1,S2=sp**2/p,sn**2/n
    tw=(mp-mn)/math.sqrt(S1+S2)
    dft=(S1+S2)**2/(S1**2/(p-1)+S2**2/(n-1))
    pool=((p-1)*sp**2+(n-1)*sn**2)/(p+n-2)
    ts=(mp-mn)/math.sqrt(pool*(1/p+1/n))
    bounds=[((mn-mp)-.010)/math.sqrt((sp+.005)**2/p+(sn+.005)**2/n),
            ((mn-mp)+.010)/math.sqrt((sp-.005)**2/p+(sn-.005)**2/n)]
    return {"Xu2024":{"n_MIBC_NMIBC":[P,N],"metrics_by_reader_modality_and_cutoff":metrics,
             "table5_cross_checks":k_out,"reader1_paired_exact_bounds_threshold3":paired,
             "reader2_equal_AUC_counters":witness,
             "age_rounded_summary":{"true_subdivisions_weighted_mean_from_printed":val(ages),
                "weighted_mean_range_from_two_decimal_rounding":list(map(val,[ages-.005,ages+.005])),
                "published_total_mean_SD":[ageall,sdall],"combined_SD_from_printed_as_sample":val(pooled_sd),
                "lower_bound_SD_under_rounding_ignoring_between_group_variation":val(min_sd)}},
            "Zhang2024":{"Table2_joint_common_denominators_within_table1":possible,
             "Table2_cells":tab2,"Table1_plain_VI_RADS_unique_TP_FN_TN_FP":[A,p-A,B,n-B],
             "Table1_plain_VI_RADS_Youden":val(Fraction(A,p)+Fraction(B,n)-1),
             "published_ADC_t_and_p":[tp,tprob],"ADC_t_conditionals":{
                "Welch_test_t_df_p":[val(tw),val(dft),val(t_p(tw,dft))],
                "equal_variance_t_df_p":[val(ts),p+n-2,val(t_p(ts,p+n-2))],
                "possible_abs_Welch_t_rounding_envelope":list(map(val,bounds)),
                "two_sided_p_for_printed_t_using_nominal_df_77":val(t_p(tp,p+n-2)),
                "two_sided_normal_p_for_printed_t":val(math.erfc(abs(tp)/math.sqrt(2)))}}}

if __name__ == '__main__':
    if sys.argv[1:] == ['--stdin']:
        data=json.load(sys.stdin)
    elif not sys.argv[1:]:
        data=json.loads(Path(__file__).with_name('aggregate-inputs.json').read_text(encoding='utf-8'))
    else:
        raise SystemExit('Usage: python3 -I verify-audit.py [--stdin]')
    print(json.dumps(report(data),ensure_ascii=False,indent=2,sort_keys=True))
