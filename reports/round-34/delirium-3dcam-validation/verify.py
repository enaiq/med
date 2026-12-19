#!/usr/bin/env python3
"""Reproduce public printed cell/metric checks with the Python standard library."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
import math
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
Z975 = NormalDist().inv_cdf(0.975)

def rounding(x, places=1):
    if isinstance(x, Fraction):
        x = Decimal(x.numerator) / Decimal(x.denominator)
    return Decimal(str(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)

def metric(num, n):
    p = num / n
    spread = Z975 * math.sqrt(p*(1-p)/n)
    return [float(rounding(100*x)) for x in (p,max(0,p-spread),min(1,p+spread))]

def props(c):
    tp,fn,fp,tn = c
    return [metric(tp,tp+fn),metric(tn,tn+fp)]

def refs(c):
    tp,fn,fp,tn = c
    return [tp+fn,fp+tn]

def add(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]

def subtract(a,b):
    return [x-y for x,y in zip(a,b,strict=True)]

def positive(c):
    return c[0]+c[2]

def same_rater_inferred_counts(reference, se_pct, sp_pct):
    p, q = reference
    tp = [k for k in range(p+1) if rounding(Fraction(100*k,p)) == rounding(se_pct)]
    tn = [k for k in range(q+1) if rounding(Fraction(100*k,q)) == rounding(sp_pct)]
    return [[x,p-x,q-y,y] for x in tp for y in tn]

def kappa_rows(c_a, c_b):
    assert sum(c_a)==sum(c_b)
    n,a,b = sum(c_a),positive(c_a),positive(c_b)
    chance_num=a*(n-b)+b*(n-a)
    rows=[]
    for yy in range(max(0,a+b-n),min(a,b)+1):
        yn,ny=a-yy,b-yy
        nn=n-yy-yn-ny
        k=Fraction(chance_num - n*(yn+ny), chance_num)
        rows.append((k,[yy,yn,ny,nn]))
    return rows

def rater(narrative_label,c_a,c_b,published,places=3):
    rows=kappa_rows(c_a,c_b)
    target=Fraction(str(published))
    matches=[(x,c) for x,c in rows if rounding(x,places)==rounding(published,places)]
    def pack(x,c):
        return {"k":round(float(x),12),"k_exact":str(x),"rater_pair_cells_yes_yes_yes_no_no_yes_no_no":c,"disagreements":c[1]+c[2]}
    ans={"label":narrative_label,"N":sum(c_a),"A_positive":positive(c_a),"B_positive":positive(c_b),"printed_k":published,
         "rounding_digits":places, "matching_pairs":[pack(x,c) for x,c in matches]}
    if not matches:
        lower=[(x,c) for x,c in rows if x<target]
        upper=[(x,c) for x,c in rows if x>target]
        ans["nearest_below"]=pack(*lower[-1]) if lower else None
        ans["nearest_above"]=pack(*upper[0]) if upper else None
    return ans

def audit(i):
    p,t2,t3,t4,cat=[i[k] for k in ("patients","table_2","table_3","table_4","cataract_2002")]
    a,b=t2["pooled_A"],t2["pooled_B"]
    ca,cb=t3["ICU_A"],t3["ICU_B"]
    wa,wb_print=t3["ward_A"],t3["ward_B_as_printed"]
    assert refs(a)==refs(b)==[39,608]
    assert t3["ICU_assessments_reported"]+t3["ward_assessments_reported"]==sum(a)==sum(b)
    assert sum(ca)==sum(cb)==t3["ICU_assessments_reported"]
    assert wb_print==cb and sum(wb_print)!=t3["ward_assessments_reported"]==sum(wa)
    assert add(ca,wa)==a
    assert sum(wb_print)==264 and refs(wb_print)==[23,241]
    wb=subtract(b,cb)
    assert sum(wb)==sum(wa)==383 and refs(wb)==refs(wa)==[16,367]
    assert same_rater_inferred_counts(refs(wa), t3["ward_B_sensitivity"][0], t3["ward_B_specificity"][0])==[wb]
    assert add(t3["normal_cognition_A"],t3["cognitive_impairment_A"])==a
    assert add(t3["normal_cognition_B"],t3["cognitive_impairment_B"])==b

    ci={}
    for key,c,table,prefix in (("pooled_role_A",a,t2,""),("pooled_role_B",b,t2,""),("ICU_A",ca,t3,"ICU_A"),("ICU_B",cb,t3,"ICU_B"),("ward_A",wa,t3,"ward_A"),("ward_B",wb,t3,"ward_B")):
        res=props(c)
        expected=[table[prefix+"_"+s] for s in ("sensitivity","specificity")] if prefix else [table[s+"_"+key[-1]] for s in ("sensitivity","specificity")]
        assert res==expected,(key,res,expected)
        ci[key]={"cells":c,"sensitivity_wald_95":[*res[0]],"specificity_wald_95":[*res[1]]}
    spec_range=[min(props(c)[1][0] for c in (ca,cb,wa,wb)),max(props(c)[1][0] for c in (ca,cb,wa,wb))]
    assert spec_range==[96.3,98.1] and spec_range[0]<t3["body_setting_specificity_range"][0]

    assessors={}
    for n,a0,b0,target in (("ICU",ca,cb,t3["ICU_rater_kappa"]),("ward",wa,wb,t3["ward_rater_kappa"]),("all_three_printed_places",a,b,t2["kappa_reported"]),("normal_cognition",t3["normal_cognition_A"],t3["normal_cognition_B"],t3["normal_cognition_kappa"]),("cognitive_impairment",t3["cognitive_impairment_A"],t3["cognitive_impairment_B"],t3["cognitive_impairment_kappa"]),("item6",t4["item6_A"],t4["item6_B"],t4["item6_kappa"]),("item7",t4["item7_A"],t4["item7_B"],t4["item7_kappa"])):
        assessors[n]=rater(n,a0,b0,target)
    assessors["all_two_printed_places"]=rater("all_two_printed_places",a,b,t2["kappa_reported"],2)
    for n in ("ICU","ward","normal_cognition","cognitive_impairment","item6","all_two_printed_places"):
        assert len(assessors[n]["matching_pairs"])==1,n
    for n in ("item7","all_three_printed_places"):
        assert assessors[n]["matching_pairs"]==[],n
    def cells(n):
        return assessors[n]["matching_pairs"][0]["rater_pair_cells_yes_yes_yes_no_no_yes_no_no"]
    joint=add(cells("ICU"),cells("ward"))
    assert joint==add(cells("normal_cognition"),cells("cognitive_impairment"))==cells("all_two_printed_places")

    cases=cat["cases_with_immediate_postoperative_delirium"]
    cataract_pct=100*cases/cat["evaluated"]
    assert float(rounding(cataract_pct))==cat["published_percent"]
    observed=refs(a)[0]
    return {"table_2_3_wald_prints_at_assessment_level":ci,"table_3_ward_B_as_printed":wb_print,
            "table_3_ward_B_reconstructed_by_subtraction_and_integer_enumeration":wb,
            "table_3_specificity_range_from_cells":spec_range,"body_printed_specificity_range":t3["body_setting_specificity_range"],
            "paired_kappa_enumeration":assessors,"pooled_rater_pairs_agreeing_across_both_stratifications":joint,
            "cognitive_impairment_B_7_of_7_Wald_percent":metric(7,7),"independent_binomial_exact_7_of_7_percent_interval":[round(100*0.025**(1/7),8),100],
            "patients_any_DSM5_delirium_percent":round(100*p["at_least_one_positive_episode_dsm5"]/p["enrolled"],8),
            "assessments_DSM5_delirium_percent":round(100*observed/sum(a),8),
            "extra_positive_assessments_beyond_one_per_positive_person":observed-p["at_least_one_positive_episode_dsm5"],
            "number_of_participants_with_three_assessments_from_counts_if_exactly_two_or_three":sum(a)-p["minimum_assessments_per_participant"]*p["enrolled"],
            "cataract_immediate_delirium_percent":round(cataract_pct,8)}

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--check",action="store_true")
    args=cli.parse_args()
    data=json.loads((HERE/"inputs.json").read_text())
    results=json.dumps(audit(data),ensure_ascii=False,sort_keys=True,indent=2)+"\n"
    if args.check:
        assert results==(HERE/"results.json").read_text()
        print("Reproduction matches results.json")
    else:
        print(results,end="")
