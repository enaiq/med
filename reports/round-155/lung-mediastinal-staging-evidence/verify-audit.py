#!/usr/bin/env python3
"""Reproduce public aggregate clinical-statistics checks offline."""
import json
from fractions import Fraction
from math import sqrt, erfc, comb
from pathlib import Path
import sys

def val(x):
    return round(float(x), 13)

def two_sided_mcnemar(b,c):
    n=b+c
    if not n:
        return (1., 1., 1.)
    e=Fraction(2*sum(comb(n,i) for i in range(min(b,c)+1)),2**n)
    p0=erfc(abs(b-c)/sqrt(2*n))
    pc=erfc(max(0,abs(b-c)-1)/sqrt(2*n))
    return tuple(map(val,(min(1,e),p0,pc)))

def pairings(a,b,N):
    out=[]
    for aa in range(max(0,a+b-N),min(a,b)+1):
        b0,c0=a-aa,b-aa
        out.append((aa,b0,c0,*two_sided_mcnemar(b0,c0)))
    return out

def exact_fisher(a,b,c,d):
    N,K,n=a+b+c+d,a+c,a+b
    feasible=range(max(0,n-(N-K)),min(K,n)+1)
    masses={x:comb(K,x)*comb(N-K,n-x) for x in feasible}
    minimum=masses[a]
    return Fraction(sum(m for m in masses.values() if m<=minimum),comb(N,n))

def pearson(a,b,c,d,cc=False):
    N,K,m=a+b+c+d,a+c,a+b
    dx=abs(a*d-b*c)
    if cc:
        dx=max(0,dx-N/2)
    S=N*dx*dx/(K*(N-K)*m*(N-m))
    return [val(S),val(erfc(sqrt(S/2)))]

def groups(x,n,y,m):
    a,b,c,d=x,n-x,y,m-y
    return {"matrix":[[a,b],[c,d]],"risks_pct":[val(Fraction(x*100,n)),val(Fraction(y*100,m))],
       "fisher_two_sided":val(exact_fisher(a,b,c,d)),"Pearson_chi2_p":pearson(a,b,c,d),
       "Yates_chi2_p":pearson(a,b,c,d,True)}

def score(a,n):
    p=a/n
    z=1.959963984540054
    divisor=1+z*z/n
    mu=(p+z*z/(2*n))/divisor
    half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/divisor
    return [val(100*(mu-half)),val(100*(mu+half))]

def diagnostic(c):
    tp,fn,tn,fp=c
    p,q=tp+fn,tn+fp
    t,u=tp+fp,tn+fn
    N=p+q
    po=Fraction(tp+tn,N)
    pe=Fraction(p*t+q*u,N*N)
    return {"metrics_in_accuracy_sensitivity_specificity_PPV_NPV_order_pct":
           [val(100*x) for x in [po,Fraction(tp,p),Fraction(tn,q),Fraction(tp,t),Fraction(tn,u)]],
           "kappa":val((po-pe)/(1-pe))}

def report(v):
    w=v["xu2024"]
    c=w["table2_pet_by_path_TP_FN_TN_FP"];tp,fn,tn,fp=c
    assert sum(c)==w["nodes"]
    p=diagnostic(c);p_inverted=diagnostic([tp,fp,tn,fn])
    assert p["kappa"]==p_inverted["kappa"]
    assert ['%.2f'%x for x in p_inverted["metrics_in_accuracy_sensitivity_specificity_PPV_NPV_order_pct"]]==w["published_pet_accuracy_sensitive_specific_ppv_npv_pct"]
    assert '%.3f'%p["kappa"]==w["published_kappa"]
    A,N=w["combined_path_positive"],w["combined_group_n"]
    a,n=w["ebus_only_path_positive"],w["ebus_only_group_n"]
    b=w["ebus_path_positive_total"]-a
    e=w["tblb_path_positive_in_combined"]
    assert N+n==w["cohort_n"]
    B=b+e-A
    t=(b-B,e-B)
    subset={"both_positive":B,"ebus_alone_positive_within_same_64":t[0],
            "tblb_alone_positive_within_same_64":t[1],"both_negative":N-A,
            "ebus_positive_marginal":b,"tblb_positive_marginal":e,"either_positive":A,
            "paired_two_sided_exact_new_add_on_versus_ebus":two_sided_mcnemar(t[1],0)[0]}
    xx={"test_PET_reference_path":p,"test_path_reference_PET":p_inverted,
       "published_direction_pct":w["published_pet_accuracy_sensitive_specific_ppv_npv_pct"],
       "path_positive_pct_of_all_nodes":val(Fraction(100*(tp+fn),sum(c))),
       "independent_separate_groups":groups(A,N,a,n),
       "invalid_as_independent_reused_group_example":groups(A,N,w["ebus_path_positive_total"],w["cohort_n"]),
       "same_64_union_and_same_person_definition":subset}
    u=v["um2015"];N0=u["paired_n"];p0=u["reference_positive"];n0=u["reference_negative"]
    a1,a2=u["ebus_per_person"],u["surgical_per_person"]
    assert a1["TN"]==a2["TN"]==n0 and p0+n0==N0
    rr=pairings(a1["TP"],a2["TP"],p0)
    qq=pairings(a1["TP"]+n0,a2["TP"]+n0,N0)
    assert [m[1:] for m in rr]==[m[1:] for m in qq]
    join={k:[min(r[i] for r in rr),max(r[i] for r in rr)] for i,k in enumerate(
        ["joint_TP","discordant_only_ebus","discordant_only_mediastinoscopy",
         "P_exact_two_sided","P_asymptotic_uncorrected_two_sided","P_asymptotic_Yates_two_sided"])}
    count_overlap=a1["TP"]+a2["TP"]-(p0-u["negative_endosonography_and_mediastinoscopy_if_sole_final_dissection"])
    special=[x for x in rr if x[0]==count_overlap]
    uu={"where_specificity_same_all_negative_true":join,
        "conditionally_if_sole_dissection_3_defines_union":{"jointTP_ebus_only_mediastinoscopy_only_Pexact_Pasympt_PYates":special},
        "printed_sensitivity_accuracy_NPV_p":u["printed_sens_accuracy_npv_p"]}
    b0=v["aster2012"]
    surg=b0["surgery_true_positive_at_surgery"];s0=b0["surgery_disease_positive_print"];s1=s0-b0["surg_missed_assigned_unstaged_path_positive"]
    en=b0["dual_endosonography_detected"];arm=b0["dual_arm_disease_positive"]
    f=b0["dual_plus_surgery_detected"];tn0=b0["surgery_true_negative"];n0=b0["surgery_negative_test_total_print"]
    tn=b0["staged_rule_true_negative"];n=b0["staged_rule_negative_n"]
    tests={"sensitivity_endosonography_not_yet_surgical_follow_on_p_52":groups(surg,s0,en,arm),
       "sensitivity_endosonography_not_yet_surgical_follow_on_p_51":groups(surg,s1,en,arm),
       "sensitivity_surgical_vs_full_stepwise_52":groups(surg,s0,f,arm),
       "surgery_NPV_then_full_stepwise_p_77":groups(tn0,n0,tn,n),
       "surgery_NPV_then_full_stepwise_p_76":groups(tn0,n0-1,tn,n),
       "surgery_sensitivity_Wilson95_pct_52_and_51":[score(surg,s0),score(surg,s1)],
       "published_subcomparison_sens_p_and_primary_strategy_npv_p_table_abstract":
          [b0["printed_sensitivity_subcomparison_p"],b0["printed_NPV_strategy_p_table6"],b0["printed_NPV_strategy_p_abstract"]]}
    d=v["mediastrial2023"]; da,db=d["trial_label_ITT_resection_uN2_denom"]
    xa,xb=d["uN2"]; k,j=d["add_on_scope_detected_N2_N3"]
    r=100*(Fraction(xa,da)-Fraction(xb,db))
    dd={"published_resection_based_rates_and_difference_pp":[val(100*Fraction(xa,da)),val(100*Fraction(xb,db)),val(r)],
        "different_detection_endpoint_mediastinoscopy_N2_or_N3_pct":val(100*Fraction(k,j)),
        "assigned_resection_and_detection_denominators":[d["randomized"],[da,db],j]}
    return {"Xu2024":xx,"Um2015":uu,"ASTER_HTA2012":tests,"MEDIASTrial2023":dd}

if __name__=='__main__':
    if sys.argv[1:]==['--stdin']:
        v=json.load(sys.stdin)
    elif not sys.argv[1:]:
        v=json.loads(Path(__file__).with_name('aggregate-inputs.json').read_text(encoding='utf-8'))
    else:
        raise SystemExit('Usage: python3 -I verify-audit.py [--stdin]')
    print(json.dumps(report(v),ensure_ascii=False,indent=2,sort_keys=True))
