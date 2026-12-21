#!/usr/bin/env python3
"""R203 reproduction using only printed summary cells, Python standard library."""
from decimal import Decimal
import json
from math import erfc, exp, sqrt

# Yi et al. Table 3: beta, SE, column printed OR, chi2, P, CI endpoints.
YI = [
    ("ct_plus_rt", "2.19", "0.58", "1.85", "12.01", "0.001", "0.261", "0.662"),
    ("ipi", "-1.04", "0.85", "0.37", "1.59", "0.312", "0.174", "2.791"),
    ("hans", "0.46", "0.56", "0.45", "1.47", "0.347", "0.374", "1.034"),
    ("rituximab_indicator", "-1.07", "0.36", "1.37", "9.06", "0.001", "0.17", "0.79"),
    ("coexpression", "2.21", "0.59", "1.65", "11.08", "0.005", "2.71", "3.46"),
    ("ki67_label", "0.39", "0.67", "0.19", "0.29", "0.762", "0.348", "3.745"),
]

def text_interval(s):
    d=Decimal(s)
    half=Decimal("0.5")*Decimal(10)**d.as_tuple().exponent
    return [float(d-half),float(d+half)]

def gap(a,b):
    return max(a[0]-b[1],b[0]-a[1],0.0)

def one(row):
    name,bs,ss,qs,ws,ps,ls,hs=row
    b,se,q,w,p,lo,hi=map(float,row[1:])
    r_or=text_interval(qs)
    r_ci=[text_interval(ls)[0],text_interval(hs)[1]]
    r_beta=text_interval(bs)
    abs_b=sorted(map(abs,r_beta))
    r_se=text_interval(ss)
    r_exp=[exp(v) for v in r_beta]
    r_wald=[(abs_b[0]/r_se[1])**2,(abs_b[1]/r_se[0])**2]
    r_chi=text_interval(ws)
    return {
       "row":name, "published_beta":b, "published_se":se,
       "published_column_labeled_or":q, "published_chi2":w, "published_p":p,
       "published_ci":[lo,hi],
       "range_gap_reported_estimate_vs_reported_ci_after_rounding":gap(r_or,r_ci),
       "point_estimate_is_inside_ci_even_after_rounding":gap(r_or,r_ci)==0.0,
       "exp_beta_center":exp(b),"exp_beta_rounding_range":r_exp,
       "published_point_estimate_rounding_range":r_or,
       "exp_beta_and_published_estimate_rounding_intersect":gap(r_exp,r_or)==0.0,
       "single_parameter_wald_from_centers":(b/se)**2,
       "single_parameter_wald_rounding_range":r_wald,
       "published_chi2_rounding_range":r_chi,
       "single_parameter_wald_and_chi2_rounding_intersect":gap(r_wald,r_chi)==0.0,
    }

rows=[one(x) for x in YI]
assert [r["point_estimate_is_inside_ci_even_after_rounding"] for r in rows]==[False,True,True,False,False,False]
assert not any(r["exp_beta_and_published_estimate_rounding_intersect"] for r in rows)
assert [r["single_parameter_wald_and_chi2_rounding_intersect"] for r in rows]==[False,False,False,True,False,False]

# Ruijin, Table 1; columns reordered by analysis group but counts unchanged.
a,b,c,d=7,16,16,27
n1,n2=a+b,c+d
pcts=[100*a/n1,100*b/n1,100*c/n2,100*d/n2]
chi=(n1+n2)*(a*d-b*c)**2/(n1*n2*(a+c)*(b+d))
pct_text=[30.4,9.6,37.2,62.8]
assert [round(z,1)==x for z,x in zip(pcts,pct_text)]==[True,False,True,True]
assert round(chi,3)==0.303
assert round(erfc(sqrt(chi/2)),3)==0.582
print(json.dumps({
    "yi_2020_table3_rows":rows,
    "outside_count_even_rounded":sum(not r["point_estimate_is_inside_ci_even_after_rounding"] for r in rows),
    "exp_beta_nonmatch_count":sum(not r["exp_beta_and_published_estimate_rounding_intersect"] for r in rows),
    "conditional_wald_chi2_nonmatch_count":sum(not r["single_parameter_wald_and_chi2_rounding_intersect"] for r in rows),
    "ruijin_2024_table1_sex":{
      "counts_primary_male_female_secondary_male_female":[a,b,c,d],
      "recomputed_pcts":pcts,"as_printed":pct_text,
      "ordinary_pearson_chi2":chi,"ordinary_pearson_chi2_p_df1":erfc(sqrt(chi/2)),
    }
},sort_keys=True,indent=2))
