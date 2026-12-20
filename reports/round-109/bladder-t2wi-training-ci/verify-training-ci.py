#!/usr/bin/env python3
"""Print aggregate training rate/95% CI fingerprint replay. Requires SciPy."""
import json
from math import sqrt
from scipy.optimize import brentq
from scipy.special import ndtri
from scipy.stats import beta, binom

AUC = {"train":(.863,.799,.913), "internal":(.856,.723,.941), "external":(.814,.686,.906)}
PRINTED = {"ACC": (839,785,893), "SEN": (794,673,885), "SPE": (880,796,939)}
RANGE = 259
METHODS = ("wald", "clopper_pearson", "wilson", "jeffreys", "agresti_coull")
Z = ndtri(.975)

def ci(k,n,method):
    p=k/n
    if method=="wald":
        h=1.96*sqrt(p*(1-p)/n)
        return p-h,p+h
    if method=="clopper_pearson":
        return (float(beta.ppf(.025,k,n-k+1)) if k else 0,
                float(beta.ppf(.975,k+1,n-k)) if k<n else 1)
    if method=="wilson":
        c=(p+Z*Z/(2*n))/(1+Z*Z/n)
        h=Z*sqrt((p*(1-p)+Z*Z/(4*n))/n)/(1+Z*Z/n)
        return c-h,c+h
    if method=="jeffreys":
        lo,hi=beta.ppf([.025,.975],k+.5,n-k+.5)
        return float(lo),float(hi)
    assert method=="agresti_coull"
    adj=n+Z*Z; c=(k+Z*Z/2)/adj; h=Z*sqrt(c*(1-c)/adj)
    return c-h,c+h

def enum(name,method):
    r,lo,hi=PRINTED[name]
    rows=[]
    plausible=0
    for n in range(1,RANGE+1):
        for k in range(n+1):
            if abs(2000*k-2*r*n)>n:
                continue
            plausible+=1
            l,h=ci(k,n,method)
            if abs(1000*l-lo)<=.5 and abs(1000*h-hi)<=.5:
                rows.append([k,n,[round(k/n,12),round(l,12),round(h,12)]])
    return {"point_matching_pairs":plausible,"all_matches":rows}

def binomial_independent(k,n):
    l=brentq(lambda p:binom.sf(k-1,n,p)-.025,0.,1.)
    h=brentq(lambda p:binom.cdf(k,n,p)-.025,0.,1.)
    return l,h

def auc_beta(a,n):
    k=a*n
    return (float(beta.ppf(.025,k,n-k+1)),float(beta.ppf(.975,k+1,n-k)))

def matches_two(got,target):
    return all(abs(a-b)<=.0005 for a,b in zip(got,target))

def auc_bounded_input(n,mid,target):
    # Each tail bound rises strictly with the input AUC.
    l=mid-.0005; h=mid+.0005
    for j,t in enumerate(target):
        lower=t-.0005; upper=t+.0005
        if auc_beta(h,n)[j]<lower or auc_beta(l,n)[j]>upper:
            return False
        if auc_beta(l,n)[j]<lower:
            l=brentq(lambda a:auc_beta(a,n)[j]-lower,l,h)
        if auc_beta(h,n)[j]>upper:
            h=brentq(lambda a:auc_beta(a,n)[j]-upper,l,h)
    return l<=h

def main():
    out={
        "source":"Huang et al., CJMRI 2024; Table 3 training row (p.128); Table 2 sample counts",
        "print_scale":"Probability times 1000; inclusive rounding uncertainty 0.0005",
        "reported_training_lesions":109,
        "num_all_k_n_pairs":sum(n+1 for n in range(1,RANGE+1)),
        "max_N":RANGE,
        "max_N_primary_all_published_lesions":211,
        "results":{k:{m:enum(k,m) for m in METHODS} for k in PRINTED}
    }
    r=out["results"]
    assert len(r["SEN"]["clopper_pearson"]["all_matches"])==1
    assert len(r["SPE"]["clopper_pearson"]["all_matches"])==1
    assert len(r["ACC"]["wald"]["all_matches"])==1
    tp,p,_=r["SEN"]["clopper_pearson"]["all_matches"][0]
    tn,q,_=r["SPE"]["clopper_pearson"]["all_matches"][0]
    num,den,_=r["ACC"]["wald"]["all_matches"][0]
    tol=1e-10
    for k,n in [(tp,p),(tn,q)]:
        assert max(abs(a-b) for a,b in zip(ci(k,n,"clopper_pearson"),binomial_independent(k,n)))<tol
    lo,hi=ci(tp+tn,p+q,"wald")
    out["conditional_same_threshold_same_pool_if_using_CP_for_SEN_and_SPE"]={
        "pooled_P_N_TP_TN":[p,q,tp,tn],
        "accuracy_from_both_CP_margins":round((tp+tn)/(p+q),12),
        "accuracy_95pct_wald_using_both_CP_margins":[round(lo,12),round(hi,12)],
        "ACC_Wald_only_fingerprint":[num,den]
    }
    out["conditional_AUC_beta_continuous_shape"]={
        k:{"printed":list(AUC[k]),
           "N_if_using_printed_AUC_at_center":[n for n in range(1,RANGE+1)
                   if matches_two(auc_beta(AUC[k][0],n),AUC[k][1:])],
           "N_if_using_any_AUC_in_print_rounding_cell":[n for n in range(1,RANGE+1)
                   if auc_bounded_input(n,AUC[k][0],AUC[k][1:])],
           "interval_at_published_n":[round(x,12) for x in auc_beta(AUC[k][0],n0)]}
        for k,n0 in [("train",109),("internal",47),("external",55)]
    }
    out["conditional_AUC_beta_continuous_shape"]["exact_plot_AUC_controls"]={
        k:{"auc_from_fig2":a,"N":n,"interval":[round(x,12) for x in auc_beta(a,n)],
           "absolute_limits_N_with_exact_AUC":[d for d in range(1,RANGE+1)
                if matches_two(auc_beta(a,d),AUC[k][1:])]}
        for k,a,n in [("internal",447/522,47),("external",394/484,55)]
    }
    assert out["conditional_AUC_beta_continuous_shape"]["train"]["N_if_using_printed_AUC_at_center"]==[155,156,157]
    assert out["conditional_AUC_beta_continuous_shape"]["internal"]["N_if_using_printed_AUC_at_center"]==[47]
    assert out["conditional_AUC_beta_continuous_shape"]["external"]["N_if_using_printed_AUC_at_center"]==[55]
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
