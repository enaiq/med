#!/usr/bin/env python3
"""Audit only publicly printed group counts. Python standard library; offline."""
from fractions import Fraction as Q
from itertools import product
from math import comb, erfc, exp, sqrt
import json

def binomial_two_tail(b, c):
    return min(Q(1), Q(2*sum(comb(b+c,i) for i in range(min(b,c)+1)), 2**(b+c)))

def record(n, a, b, same_positive):
    d1, d2 = a-same_positive, b-same_positive
    d = d1+d2
    chance = Q(a*b+(n-a)*(n-b),n*n)
    kappa = (Q(n-d,n)-chance)/(1-chance)
    return {
        "overlap":same_positive, "kappa":float(kappa), "kappa_fraction":str(kappa),
        "p_exact":float(binomial_two_tail(d1,d2)),
        "p_asymptotic":erfc(abs(d1-d2)/sqrt(2*d)) if d else 1.,
        "p_continuity_corrected":erfc(max(0,abs(d1-d2)-1)/sqrt(2*d)) if d else 1.,
        "discordant_counts":[d1,d2],
    }

def nearer(vals, target):
    return sorted(set(vals),key=lambda x:abs(x-target))[:2]

def window(target, places, observed):
    q = Q(target)
    return abs(observed-q)<Q(1,2*10**places)

def stats_for(rowset):
    ps = ["p_exact","p_asymptotic","p_continuity_corrected"]
    return {
        "count_unique_pair_tables":len(rowset),
        "nearest_kappa":nearer([r["kappa"] for r in rowset],.568),
        "p_min":{k:min(r[k] for r in rowset) for k in ps},
        "nearest_p":{k:nearer([r[k] for r in rowset],.031) for k in ps},
        "compatible_kappa_and_exact_p":[r for r in rowset
                if window(".568",3,r["kappa"]) and window(".031",3,r["p_exact"])]
    }

def Pearson_chi_homogeneity(groups, positives):
    q=Q(sum(positives),sum(groups))
    return sum((Q(x)-n*q)**2/(n*q*(1-q)) for n,x in zip(groups,positives))

def simple_anova(groups,means,sds):
    k=len(groups)
    mu=sum(n*m for n,m in zip(groups,means))/sum(groups)
    b=sum(n*(m-mu)**2 for n,m in zip(groups,means))/(k-1)
    w=sum((n-1)*s*s for n,s in zip(groups,sds))/(sum(groups)-k)
    df=sum(groups)-k
    assert k==3
    f=b/w
    return [f, (df/(df+2*f))**(df/2)]

def fisher_two_sided(a,b,c,d):
    pos, n1, total=a+c,a+b,a+b+c+d
    vals={i:comb(pos,i)*comb(total-pos,n1-i) for i in range(max(0,n1+pos-total),min(pos,n1)+1)}
    return float(Q(sum(x for x in vals.values() if x<=vals[a]),comb(total,n1)))

def rates(p,q,tp,fp):
    return { 
        "sensitivity":float(Q(tp,p)), "specificity":float(Q(q-fp,q)),
        "positive_predictive_value":float(Q(tp,tp+fp)), "accuracy":float(Q(tp+q-fp,p+q))
    }

groups=[25,15,30]
tcs0=[12,9,8]
chi=Pearson_chi_homogeneity(groups,tcs0)
ascertained_pd, other = 35, 35
tremor_tp, tremor_fp = 29, 11
tcs_tp, tcs_fp = 23, 13
positive_overlaps=range(max(0,tremor_tp+tcs_tp-ascertained_pd),min(tremor_tp,tcs_tp)+1)
other_overlaps=range(max(0,tremor_fp+tcs_fp-other),min(tremor_fp,tcs_fp)+1)
all_overlaps=sorted(set(x+y for x,y in product(positive_overlaps,other_overlaps)))
acc_overlaps=[x+other-tremor_fp-tcs_fp for x in all_overlaps]
fo = [record(70,40,36,x) for x in all_overlaps]
ao = [record(70,53,45,x) for x in acc_overlaps]
po = [record(35,29,23,x) for x in positive_overlaps]
no = [record(35,24,22,x) for x in range(11,23)]
assert len(fo)==len(ao)==18 and len(po)==7
assert not stats_for(fo)["compatible_kappa_and_exact_p"]
assert not stats_for(ao)["compatible_kappa_and_exact_p"]
stri=stats_for(po)["compatible_kappa_and_exact_p"]
assert len(stri)==1 and stri[0]["overlap"]==23
assert stri[0]["kappa_fraction"]=="46/81"
qu={}
for s,(exp_d,exp_n,unexp_d,unexp_n) in {
    "essential":(11,21,3,38), "undetermined":(31,34,17,34)
}.items():
    rr=Q(exp_d,exp_n)/Q(unexp_d,unexp_n)
    qchi=Pearson_chi_homogeneity([exp_n,unexp_n],[exp_d,unexp_d])
    qu[s]={
        "published_event_denominators":[[exp_d,exp_n],[unexp_d,unexp_n]],
        "proportions":[float(Q(exp_d,exp_n)),float(Q(unexp_d,unexp_n))],
        "raw_risk_ratio":float(rr), "raw_risk_ratio_fraction":str(rr),
        "pearson_p_two_sided":erfc(sqrt(float(qchi)/2)),
        "fisher_p_two_sided":fisher_two_sided(exp_d,exp_n-exp_d,unexp_d,unexp_n-unexp_d),
    }
a,b=[ [j for j in range(den+1) if window(r,2,Q(j,den))] for den,r in [(122,".91"),(50,".54")]]
assert a==[111] and b==[27]
res={
    "liu":{
        "TCS_baseline":{"three_group_positive_counts":tcs0,"three_group_denominators":groups,
          "positive_total":sum(tcs0),"positive_fraction":float(Q(sum(tcs0),70)),
          "chi_square":float(chi),"p_df2":exp(-float(chi)/2)},
        "TCS_followup_table3_positive_total": tcs_tp+tcs_fp,
        "outcome_counts_pd_ET_parkinson_plus_unresolved":[35,19,7,9],
        "table3_by_method":{"tremor":rates(35,35,tremor_tp,tremor_fp),"TCS":rates(35,35,tcs_tp,tcs_fp)},
        "paired_full_test_labels":stats_for(fo),
        "paired_full_test_correctness":stats_for(ao),
        "paired_pd_subset_test_labels":stats_for(po),
        "paired_other_subset_correctness":stats_for(no),
        "article_hy_table_f_to_p_df2_67":(67/(67+2*6.955))**(67/2),
        "anova_hy_from_group_moments":simple_anova(groups,[1.21,1.07,.63],[.68,.58,.52]),
        "anova_onset_age_from_group_moments":simple_anova(groups,[61.27,60.86,64.63],[9.85,9.95,9.59]),
        "documented_non_PD_only_specificity_range_given_9_unresolved":{
            "tremor":[float(Q(24-9,26)),float(Q(24,26))],
            "TCS":[float(Q(22-9,26)),float(Q(22,26))]
        },
    },
    "qu":{
        "n_screened":180, "n_after_baseline_exclusion":180-19, "n_completed":180-19-11-23,
        "completion_rate_of_baseline_eligible":127/161,
        "completion_rate_of_screened":127/180,
        "interaction_p_df1_at_chi_printed_center":erfc(sqrt(.55/2)),
        "interaction_p_df1_allowing_chi_to_round_to_.55":[erfc(sqrt(x/2)) for x in [.555,.545]],
        "strata":qu
    },
    "alonso_published_endpoint_retention":{
        "SN_positive_group_n":122,"SN_negative_group_n":50,
        "counts_retained_compatible_with_published_91_54_percent":[a,b],
        "sensitivity_specificity_given_common_denominators":[111/138,23/34]
    }
}
print(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2))
