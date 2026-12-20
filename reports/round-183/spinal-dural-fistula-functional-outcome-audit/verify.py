#!/usr/bin/env python3
"""Recompute published SDAVF counts, effect measures and endpoint summaries offline."""
from fractions import Fraction as F
from math import comb, erfc, exp, log, sqrt
import json

# Per row: exposed improved/not improved, comparator improved/not improved.
rows=[
  ("age",10,9,1,10,11.11,1.178,104.813,.020),
  ("symptom_duration",10,10,1,9,9.,.954,84.899,.049),
  ("sex",11,15,0,4,.577,.415,.802,.141),
  ("baseline_als",8,6,3,13,5.788,1.118,29.847,.029),
  ("t2_flag",6,14,5,5,.429,.090,2.051,.425),
  ("second_binary_factor",10,9,1,10,11.11,1.178,104.813,.020),
  ("published_group",11,19,0,11,.633,.482,.832,.020),
  ("score_high_vs_low_same_development_group",10,4,1,15,37.50,3.638,386.513,.000)
]
Z=1.959963984540054

def fixed_probabilities(a,b,c,d):
    n1,n2=a+b,c+d
    s=a+c
    denom=comb(n1+n2,s)
    observed=comb(n1,a)*comb(n2,c)
    xlo,xhi=max(0,s-n2),min(n1,s)
    exact=F(sum(comb(n1,i)*comb(n2,s-i) for i in range(xlo,xhi+1)
                if comb(n1,i)*comb(n2,s-i)<=observed),denom)
    upper=F(sum(comb(n1,i)*comb(n2,s-i) for i in range(a,xhi+1)),denom)
    chisq=F((n1+n2)*(a*d-b*c)**2,n1*n2*s*(b+d))
    yates=(n1+n2)*max(0.,abs(a*d-b*c)-(n1+n2)/2)**2/(n1*n2*s*(b+d))
    return dict(fisher_two_sided=float(exact),fisher_one_sided_greater=float(upper),
                pearson_chi=float(chisq),pearson_two_sided=erfc(sqrt(float(chisq)/2)),
                yates_two_sided=erfc(sqrt(yates/2)))

def effect(r):
    name,a,b,c,d,po,lo,hi,pp=r
    p=fixed_probabilities(a,b,c,d)
    n1,n2=a+b,c+d
    adverse_rr=F(b,n1)/F(d,n2)
    rr_se=sqrt((1/b-1/n1)+(1/d-1/n2))
    rr_ci=[float(adverse_rr)*exp(sign*Z*rr_se) for sign in (-1,1)]
    out=dict(name=name,published_effect=po,published_ci=[lo,hi],published_p=pp,
          counts=[[a,b],[c,d]],risk_ratio_not_improved=float(adverse_rr),log_rr_wald_ci=rr_ci,
          usual_improvement_or=None if c==0 else float(F(a*d,b*c)),
          has_zero_or_denominator=c==0,ordinary_tests=p)
    if c:
        odds=float(F(a*d,b*c))
        odds_se=sqrt(1/a+1/b+1/c+1/d)
        out["ordinary_log_or_wald_ci"]=[odds*exp(sign*Z*odds_se) for sign in (-1,1)]
    else:
        assert round(float(adverse_rr),3)==po and [round(x,3) for x in rr_ci]==[lo,hi]
        out["continuity_half_cell_corrected_improvement_or"]=(a+.5)*(d+.5)/((b+.5)*(c+.5))
    return out

proof=[effect(r) for r in rows]
by={r["name"]:r for r in proof}
assert by["age"]["counts"]==by["second_binary_factor"]["counts"]
assert by["age"]["published_ci"]==by["second_binary_factor"]["published_ci"]
assert round(by["symptom_duration"]["ordinary_tests"]["fisher_two_sided"],3)==.049
assert round(by["baseline_als"]["ordinary_tests"]["pearson_two_sided"],3)==.029
assert round(by["published_group"]["ordinary_tests"]["fisher_two_sided"],3)==.020
assert round(by["t2_flag"]["ordinary_tests"]["fisher_two_sided"],3)==.425
assert by["score_high_vs_low_same_development_group"]["usual_improvement_or"] == 37.5
for name, v in [("published_group",.017),("symptom_duration",.037),("baseline_als",.035),("age",.020),("sex",.141)]:
    assert round(by[name]["ordinary_tests"]["fisher_one_sided_greater"],3)==v

ge_n, ge_ld=105,37
coexist, attributed=4,3
assert round(100*ge_ld/ge_n,1)==35.2
assert round(100*attributed/ge_ld,1)==8.1
assert round(100*coexist/ge_ld,1)==10.8

yang_n,yang_72_vs_base,yang_72_vs_12=86,58,48
assert [round(100*x/yang_n,1) for x in (yang_72_vs_base,yang_72_vs_12)]==[67.4,55.8]

out={
 "zhao_2019":{
   "total":41,"score_evaluation_n":30,"rows":proof,
   "published_abstract_group_comparison_p":.017,
   "published_abstract_symptom_duration_p":.037,
   "published_abstract_baseline_als_p":.035,
   "score_selection_role":"Cut points selected within the local study, then evaluated using the same 30-person score analysis."
 },
 "ge_2024":{
   "evaluable_n":ge_n,"ld_n":ge_ld,"ld_rate":ge_ld/ge_n,
   "relapse_coexist_in_ld_n":coexist,"relapse_coexist_in_ld_rate":coexist/ge_ld,
   "ld_attributed_to_relapse_n":attributed,"ld_attributed_to_relapse_rate":attributed/ge_ld,
   "overall_function_severity_p":{"univariate":.018,"multivariable":.042},
   "severity_groups":{"mild_n":42,"moderate_n":38,"severe_n":25}
 },
 "yang_2022_published_abstract":{
  "completed":yang_n,
  "year6_vs_baseline_improvement_n":yang_72_vs_base,
  "year6_vs_year1_deterioration_n":yang_72_vs_12,
  "year6_vs_year1_deterioration_rate":yang_72_vs_12/yang_n
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
