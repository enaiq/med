#!/usr/bin/env python3
"""Offline verification of published gastric-cancer cohort aggregate counts."""
import json
from math import erfc, exp, sqrt

def chi2_pair(n1,k1,n2,k2):
    a,b,c,d=k1,n1-k1,k2,n2-k2
    n=n1+n2
    assert min(a,b,c,d)>=0
    phi=(a*d-b*c)/sqrt((a+b)*(c+d)*(a+c)*(b+d))
    x=n*phi**2
    y=n*max(abs(a*d-b*c)-n/2,0)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return {"positive_negative_cells":[[a,b],[c,d]],
            "phi":float(f"{phi:.12g}"),
            "pearson_chisquare":round(x,12),
            "pearson_p":float(f"{erfc(sqrt(x/2)):.12g}"),
            "yates_p":float(f"{erfc(sqrt(y/2)):.12g}")}

def chi2_three(a,b):
    assert len(a)==3 and len(b)==3
    n1=sum(a)
    n2=sum(b)
    n=n1+n2
    e1=[(x+y)*n1/n for x,y in zip(a,b)]
    e2=[(x+y)*n2/n for x,y in zip(a,b)]
    x=sum((z-e)**2/e for z,e in zip(a+b,e1+e2))
    return {"positive_category_cells":[a,b],"pearson_chisquare":round(x,12),
            "pearson_p":float(f"{exp(-x/2):.12g}")}

def wcjd_2011():
    n1=486
    V=137
    E=18
    pairs=[
      ("age",(267,219),(82,55),(12,6),(1.862,1.039),(.172,.308)),
      ("sex",(357,129),(104,33),(16,2),(.590,2.283),(.442,.131)),
      ("differentiation",(255,231),(74,63),(1,17),(.183,16.496),(.669,.000)),
      ("depth",(87,399),(23,114),(3,15),(.161,.019),(.688,.889)),
      ("Lauren",(255,231),(75,62),(2,16),(.396,12.820),(.529,.000)),
      ("TNM",(167,319),(37,100),(5,13),(4.576,.359),(.032,.549))]
    controls={}
    for label, ns, vs, es, reported_chi, reported_p in pairs:
        assert sum(ns)==n1 and sum(vs)==V and sum(es)==E
        pair=[chi2_pair(ns[0],k[0],ns[1],k[1]) for k in (vs,es)]
        assert tuple(round(q["pearson_chisquare"],3) for q in pair)==reported_chi
        assert tuple(round(q["pearson_p"],3) for q in pair)==reported_p
        controls[label]={"printed_chisquare":reported_chi,"printed_p_as_decimals":reported_p,
                         "recomputed_in_order_VEGF_then_EBV":pair}
    node_counts=[354,132]
    vegf=[28,109]
    ebv=[4,14]
    original=[chi2_pair(354,q[0],132,q[1]) for q in (vegf,ebv)]
    reversed_n=[chi2_pair(132,q[0],354,q[1]) for q in (vegf,ebv)]
    assert [round(q["pearson_chisquare"],3) for q in reversed_n]==[4.358,.230]
    assert [round(q["pearson_p"],3) for q in reversed_n]==[.037,.631]
    corr=[]
    for j in range(0,E+1):
        q=chi2_pair(E,j,n1-E,V-j)
        corr.append((j,q["phi"],q["pearson_p"]))
    assert [j for j,r,p in corr if round(r,3)==.119]==[10]
    assert [j for j,r,p in corr if round(r,3)==.088]==[]
    r_all=chi2_pair(E,E,n1-E,V-E)
    r_ten=chi2_pair(E,10,n1-E,V-10)
    r_rank_lower=sqrt(E/(n1-E))*(((n1-V+1)+(n1-V+E))/2-(n1+1)/2)/sqrt((n1**2-1)/12)
    assert r_rank_lower>.1195
    return {
        "n":n1,"reported_VEGF_positive":V,"reported_EBV_positive":E,
        "correct_counted_EBV_pct":round(100*E/n1,12),
        "lymph_nodes_table1":{
            "printed_group_margins_absent_present":node_counts,
            "printed_VEGF_positive_absent_present":vegf,"printed_EBV_positive_absent_present":ebv,
            "printed_chisquares_order_VEGF_EBV":[4.358,.230],"printed_p_order_VEGF_EBV":[.037,.631],
            "direct_use_of_printed_margins":original,"exchange_only_the_group_margins":reversed_n},
        "neighboring_12_reproduced_table1_controls":controls,
        "correlation":{
            "printed_zh_abstract_r_p":[.088,.001],"printed_en_abstract_and_section_2_4_r_p":[.119,.009],
            "binary_correlation_under_the_section_2_4_all_positive_sentence":r_all,
            "hypothetical_joint10_matches_printed_119_and_009_for_ordinary_binary_Pearson":r_ten,
            "count_of_possible_2x2_tables_fixed_margins":len(corr),
            "binary_positive_r_rounded_088_matches":sum(round(r,3)==.088 for _,r,_ in corr),
            "binary_r_for_joint9":corr[9][1],
            "asymptotic_Pearson_p_for_r_exactly_088_at_n486":float(f"{erfc(sqrt(n1*.088**2/2)):.12g}"),
            "rank_lower_bound_fixed_binary_EBV_and_same_monotone_VEGF_threshold":round(r_rank_lower,12)
        }}

def pku_2019():
    n,m=163,3078
    def t_abs(delta,s1,s2,pooled):
        if pooled:
            p=((n-1)*s1*s1+(m-1)*s2*s2)/(n+m-2)
            se=sqrt(p*(1/n+1/m))
        else:
            se=sqrt(s1*s1/n+s2*s2/m)
        return delta/se
    ages={}
    for kind,p in [("pooled",True),("Welch",False)]:
        ages[kind]={"at_printed_means_sds":round(t_abs(3.8,10.8,11.1,p),12),
                    "min_for_conventional_one_decimal_rounding":round(t_abs(3.7,10.85,11.15,p),12),
                    "max_for_conventional_one_decimal_rounding":round(t_abs(3.9,10.75,11.05,p),12)}
    sex=chi2_pair(n,137,m,2226)
    grade3=chi2_three([112,51,0],[1403,1581,94])
    node=chi2_pair(n,92,m,1996)
    vascular=chi2_pair(n,72,m,1618)
    assert n+m==3241 and round(sex["pearson_chisquare"],3)==10.783
    assert round(grade3["pearson_chisquare"],3)==35.086
    assert round(node["pearson_chisquare"],3)==4.772 and round(node["pearson_p"],3)==.029
    return {"cohort_counts":[n,m],"age_means":[55.9,59.7],"age_sds":[10.8,11.1],
            "age_printed_t_text_table":[4.190,16.959],"age_ordinary_t_rounding_ranges":ages,
            "sex_printed_ratio_positive":6.0,"sex_printed_ratio_negative":2.6,
            "sex_ratio_positive":round(137/26,12),"sex_ratio_negative":round(2226/852,12),
            "sex_table1_and_text":sex,"differentiation_3x2":grade3,
            "differentiation_collapsed_poor_vs_other":chi2_pair(n,112,m,1403),
            "narrative_differentiation_chisquare_p":[10.783,.001],
            "lymph_node_control":node,"vascular_invasion_narrative_printed_chisquare_p":[7.775,.005],
            "vascular_invasion_from_counts":vascular}

def gu_2026():
    m,n=137,548
    cea_p=[87,8,42]
    cea_n=[450,70,28]
    assert sum(cea_p)==m and sum(cea_n)==n
    cc=chi2_pair(sum(cea_p[:2]),cea_p[1],sum(cea_n[:2]),cea_n[1])
    full=chi2_three(cea_p,cea_n)
    missing=chi2_pair(m,cea_p[2],n,cea_n[2])
    p1,p0=cea_p[2]/m,cea_n[2]/n
    assert round(cc["pearson_p"],3)==.175
    assert sum((44,51,45,10))==150 and sum((121,23,6))==150
    assert 2538-(517+590+31)==1400 and 55+42+53==150 and 150-13==m and n==4*m
    return {"first_center_surgery_total":2538,"first_center_after_screening":1400,
            "first_center_pos":55,"other_centers_pos":[42,53],"unmatched_positives":150,
            "positives_excluded_before_matching":13,"matched_groups":[m,n],
            "table1_location_counts_order_upper_middle_lower_multithirds":[44,51,45,10],
            "printed_upper_pct":25.0,"computed_upper_pct":round(100*44/150,12),
            "table3_recurrence_absent_present_unknown":[121,23,6],"printed_recurrence_unknown_pct":4.9,
            "computed_recurrence_unknown_pct":round(100*6/150,12),
            "matched_CEA_order_at_most_5_above_5_missing":
                {"EBV_positive":cea_p,"EBV_negative":cea_n,"p_as_printed":.175,
                 "complete_case_Pearson":cc,"three_category_Pearson":full,"missing_only_Pearson":missing,
                 "missing_pcts":[round(100*p1,12),round(100*p0,12)],
                 "missing_SMD":round((p1-p0)/sqrt((p1*(1-p1)+p0*(1-p0))/2),12)}}

def main():
    audit={"He_WCJD_2011":wcjd_2011(),"Yang_PKU_2019":pku_2019(),
           "Gu_Ningbo_2026":gu_2026(),
           "Mei_2025_scope_control":{
             "total_tumors":20,"broad_positive_pattern":18,"regionally_differing_pattern":2,
             "radical_surgery_total":19,"early_advanced_subgroups":[5,14]}}
    print(json.dumps(audit,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False))

if __name__=="__main__":
    main()
