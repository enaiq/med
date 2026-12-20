"""Reproduce only published aggregate claims. Python 3 stdlib."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def r(x):
    return round(float(x), 9)


def numerators(q, n, unit=1000):
    # Round-to-nearest display interval, tolerating either midpoint handling.
    lower = -(-(2*q-1)*n // (2*unit))
    upper = (2*q+1)*n // (2*unit)
    return list(range(max(0,lower), min(n,upper)+1))


def all_n(qs, nmax):
    return [n for n in range(1,nmax+1) if all(numerators(q,n) for q in qs)]


def controls_checked(roc, caps):
    q1,q2=[[z[k] for z in roc] for k in ("se_milli","sp_milli")]
    return {str(cap):[all_n(q1,cap),all_n(q2,cap)] for cap in caps}


def ppv(e, s, p):
    return e*p / (e*p+(1-s)*(1-p))


def npv(e, s, p):
    return s*(1-p) / (s*(1-p)+(1-e)*p)


def for_npv_inverse(e, s, y):
    q=s*(1-y)
    return q/(q+(1-e)*y)


def band(q, units):
    a=F(2*q-1,2*units)
    b=F(2*q+1,2*units)
    return max(F(0),a),min(F(1),b)


def intersects(fn, e, s, p, printed, spread):
    lo,hi=band(printed,100)
    if spread:
        el,eh=band(e,1000)
        sl,sh=band(s,1000)
    else:
        el=eh=e
        sl=sh=s
    return fn(el,sl,p)<=hi and fn(eh,sh,p)>=lo


def shi_roc(a):
    n=a["published_group_n"]
    ts=a["table_2"]
    ms=a["mci_roc"]
    t_sol=controls_checked(ts,[n["dementia"],n["normal"]])
    a_sol=controls_checked(ms,[n["mci"],n["normal"]])
    assert t_sol["161"] == [[],[151]] and t_sol["249"][0] == [246]
    assert a_sol["134"] == [[],[123,133]] and a_sol["249"][0] == [246]
    es=[z["se_milli"] for z in ts]
    ss=[z["sp_milli"] for z in ts]
    assert all(x>=y for x,y in zip(es,es[1:]))
    assert all(x<=y for x,y in zip(ss,ss[1:]))
    ps=[F(x,100) for x in a["table_2_prior_percent"]]
    exact_pp=0
    exact_pn=0
    pp=0
    pn=0
    half=0
    half_exact=0
    prior_ranges_rounded=[]
    prior_ranges_exact=[]
    mismatches_exact_pp=[]
    mismatches_exact_half=[]
    for t in ts:
        e,s=t["se_milli"],t["sp_milli"]
        e_exact=F(numerators(e,246)[0],246)
        s_exact=F(numerators(s,151)[0],151)
        for p,qv,qn in zip(ps,t["ppv_centi"],t["npv_centi"]):
            pp+=intersects(ppv,e,s,p,qv,True)
            pn+=intersects(npv,e,s,p,qn,True)
            ep=intersects(ppv,e_exact,s_exact,p,qv,False)
            exact_pp+=ep
            if not ep:
                mismatches_exact_pp.append([t["cut"],round(100*float(p))])
            exact_pn+=intersects(npv,e_exact,s_exact,p,qn,False)
        printed=t["npv_centi"][0]
        assert len(set(t["npv_centi"])) == 1
        half+=intersects(npv,e,s,F(1,2),printed,True)
        check_e=intersects(npv,e_exact,s_exact,F(1,2),printed,False)
        half_exact+=check_e
        if not check_e:
            mismatches_exact_half.append(t["cut"])
        if e_exact < 1:
            yl,yh=band(printed,100)
            prior_ranges_exact.append((t["cut"],
                for_npv_inverse(e_exact,s_exact,yh),for_npv_inverse(e_exact,s_exact,yl)))
            el,eh=band(e,1000)
            sl,sh=band(s,1000)
            prior_ranges_rounded.append((t["cut"],
                for_npv_inverse(el,sl,yh),for_npv_inverse(eh,sh,yl)))
    exact_cut_lo,exact_lo=max((c,l) for c,l,h in prior_ranges_exact if l==max(z[1] for z in prior_ranges_exact))
    exact_cut_hi,exact_hi=max((c,h) for c,l,h in prior_ranges_exact if h==min(z[2] for z in prior_ranges_exact))
    range_rounded=[max(z[1] for z in prior_ranges_rounded),min(z[2] for z in prior_ranges_rounded)]
    assert [pp,pn,half,exact_pp,exact_pn,half_exact] == [48,4,12,45,4,11]
    assert exact_lo>exact_hi and range_rounded[0]<F(1,2)<range_rounded[1]
    key=next(t for t in ts if t["cut"]==15.5)
    key_e,key_s=F(key["se_milli"],1000),F(key["sp_milli"],1000)
    return {
        "table2_roles":{"tested_caps":t_sol,
                        "printed_se_strictly_decreasing_steps":sum(x>y for x,y in zip(es,es[1:])),
                        "printed_sp_strictly_increasing_steps":sum(x<y for x,y in zip(ss,ss[1:])),
                        "15_5_printed_se_normal_grid":[numerators(key["se_milli"],246)[0],246],
                        "15_5_printed_sp_dementia_grid":[numerators(key["sp_milli"],151)[0],151]},
        "mci_roles":{"tested_caps":a_sol,
                     "printed_se_246_numerators":[numerators(z["se_milli"],246)[0] for z in ms],
                     "printed_sp_133_numerators":[numerators(z["sp_milli"],133)[0] for z in ms]},
        "predictive_values":{"ppv_matches_of_48_allowing_rate_rounding":pp,
            "npv_matches_of_48_allowing_rate_rounding":pn,
            "npv_at_half_matches_of_12_allowing_rate_rounding":half,
            "npv_at_half_matches_of_12_using_exact_grid":half_exact,
            "npv_half_exact_grid_exception_cutoffs":mismatches_exact_half,
            "ppv_exact_grid_matches_of_48":exact_pp,
            "ppv_exact_grid_exception_cutoffs_and_prevalence_percent":mismatches_exact_pp,
            "exact_grid_common_prior_limits_conflict":[[exact_cut_lo,r(exact_lo)],[exact_cut_hi,r(exact_hi)]],
            "rounded_rate_common_prior_range_compatible":[r(x) for x in range_rounded],
            "15_5_published_role_npv_at_declared_prevalences":[r(npv(key_e,key_s,p)) for p in ps],
            "15_5_npv_using_inferred_clinical_direction_at_declared_prevalences":[r(npv(key_s,key_e,p)) for p in ps]}
    }


def shi_score(a):
    out={}
    for z in a["table_1_means_centi"]:
        tr=sum(z["trials"])
        v=[tr-z["total_learning"],
           z["total_score"]-(z["total_learning"]+z["recognition"]),
           z["total_score"]-(tr+z["recognition"])]
        # Respect independent +/- .005 per published two-decimal mean.
        out[z["name"]]={"trial_sum":r(F(tr,100)),"reported_learning":r(F(z["total_learning"],100)),
                        "total_score":r(F(z["total_score"],100)),
                        "centi_differences":v,
                        "same_case_possible_for_three_identities":[abs(w)<=x for w,x in zip(v,[2,1.5,2.5])]}
    assert all(v["same_case_possible_for_three_identities"][:2]==[False,False] for v in out.values())
    assert out["aMCI"]["same_case_possible_for_three_identities"][2]
    return out


def mean_int(q,n):
    # q is in hundredths. Test if an integer sum lies between its printed endpoints.
    return -(-(2*q-1)*n // 200) <= ((2*q+1)*n)//200


def t_range(row,n1,n2):
    title,u,a,v,b,t=row
    t_c=float(abs(u-v)/math.sqrt(a*a/n1+b*b/n2))
    t_lo=max(0,abs(u-v)-.01)/math.sqrt((a+.005)**2/n1+(b+.005)**2/n2)
    t_hi=(abs(u-v)+.01)/math.sqrt((a-.005)**2/n1+(b-.005)**2/n2)
    possible=t_lo<=abs(t)+.0005 and t_hi>=abs(t)-.0005
    return {"abs_t_center":r(t_c),"absolute_t_envelope":[r(t_lo),r(t_hi)],"printed_in_envelope":possible}


def jiang_calc(a):
    ad=a["table_8_roc"]["ad"]
    mc=a["table_8_roc"]["mci"]
    am=a["table_7_t_inputs"]
    assert a["clinic_AD_initial"]-a["clinic_AD_excluded"]==a["clinic_AD_methods_finite"]==42
    old_n=a["table_7_header"]
    new_n=[sum(x) for x in a["table_7_sex_mf"]]
    assert old_n==[42,42] and new_n==[43,43]
    t={row[0]:{"printed_t":row[-1],"with_42":t_range(row,*old_n),"with_43":t_range(row,*new_n)} for row in am}
    assert [x for x,o in t.items() if not o["with_42"]["printed_in_envelope"] and o["with_43"]["printed_in_envelope"]]==["age","total","short","long","rdi"]
    u,v=a["table_7_sex_mf"]
    x,y,z,w=(*u,*v)
    pearson=F((x+y+z+w)*(x*w-y*z)**2,(x+y)*(z+w)*(x+z)*(y+w))
    assert round(float(pearson),3)==a["table_7_printed_sex_chisq"]
    four_ad42=[[numerators(z,42) for z in row] for row in ad]
    four_ad43=[[numerators(z,43) for z in row] for row in ad]
    four_mci45=[[numerators(z,45) for z in row] for row in mc]
    assert all(not q for row in four_ad42 for q in row)
    assert all(len(q)==1 for row in four_ad43+four_mci45 for q in row)
    cap=a["clinic_AD_initial"]
    sol=[all_n([z[i] for z in ad],cap) for i in (0,1)]
    assert sol==[[43],[43]]
    auc=a["ad_cut16_5_auc"]
    assert auc["abstract"]==auc["table8"] and auc["discussion"]!=auc["table8"] and auc["rates_milli"]==ad[0]
    rt=a["retake"]
    values=sum(rt["direct_means_centi"],[])
    n_retake=[n for n in range(1,rt["n_invited"]+1) if all(mean_int(q,n) for q in values)]
    assert n_retake==[43]
    return {
        "table7":t,"table7_sex_row_pearson_chi_squared":r(pearson),
        "table6_mci_positive_control":t_range(a["table_6_control_total_recall"],*a["table_6_control_n"]),
        "table8_ad_n_candidates_up_to49_for_both_columns":sol,
        "table8_numerator_grid_ad42":four_ad42,
        "table8_numerator_grid_ad43":four_ad43,
        "table8_positive_control_mci45":four_mci45,
        "matching_ad_total_recall_auc_compare":auc,
        "retest_integer_mean_compatibility":{"up_to_44_common_n":n_retake,
            "with_38_matches_of_8":sum(mean_int(q,38) for q in values),
            "with_42_matches_of_8":sum(mean_int(q,42) for q in values),
            "printed_r_values_text_then_table":[rt["total_recall_r_body"],rt["total_recall_r_table"]]}
    }


def main():
    d=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    out={"shi_2012":shi_roc(d["shi"]),"shi_2012_score_sums":shi_score(d["shi"]),
         "jiang_2023":jiang_calc(d["jiang"]),
         "citation":d["citations"]}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
