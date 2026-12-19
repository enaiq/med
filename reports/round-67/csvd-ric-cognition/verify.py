#!/usr/bin/env python3
"""R67: 公开汇总的同名检验、表内跨行、对称区间、注册样本。"""
from decimal import Decimal as D
from math import comb, erfc, sqrt
from pathlib import Path
import json
x=json.loads(Path(__file__).with_name("inputs.json").read_text())
l=x["liao2019"]

def test(a,b,n1,n2):
    n=n1+n2
    k=a+b
    ex=[n1*k/n,n1*(n-k)/n,n2*k/n,n2*(n-k)/n]
    vals=[a,n1-a,b,n2-b]
    q=sum((j-i)**2/i for j,i in zip(vals,ex))
    y=sum(max(0,abs(j-i)-.5)**2/i for j,i in zip(vals,ex))
    h=lambda i: comb(k,i)*comb(n-k,n1-i)
    p=sum(h(i) for i in range(max(0,n1+k-n),min(n1,k)+1) if h(i)<=h(a))/comb(n,n1)
    return {"Fisher_2s":p,"Pearson_chi2_p":erfc(sqrt(q/2)),"Yates_chi2_p":erfc(sqrt(y/2))}

def bound(s):
    d=D(s);e=D('.5')*D(10)**d.as_tuple().exponent
    return d-e,d+e

def overlap(p,q):
    return max(p[0],q[0])<=min(p[1],q[1])

out=[]
for v in l["categorical_baseline"]:
    pp=test(v["ric_count"],v["sham_count"],*l["n_analysed"])
    out.append({**v,**{k:round(a,9) for k,a in pp.items()},
                "matches_candidate_tests":[k for k,a in pp.items()
                 if bound(v["p_as_printed"])[0]<=D(a)<=bound(v["p_as_printed"])[1]]})
assert [g["ric_count"] for g in out if g["name"] in ["Hyperlipidemia","Lipid-reducing agents"]]==[5,5]
assert not next(g["matches_candidate_tests"] for g in out if g["name"]=="Lipid-reducing agents")
rescue_ITT={}
for z in out:
    if z["matches_candidate_tests"]: continue
    a,b=z["ric_count"],z["sham_count"]
    lost=[j-i for j,i in zip(l["n_randomized"],l["n_analysed"])]
    candidates=[]
    for aa in range(a,a+lost[0]+1):
        for bb in range(b,b+lost[1]+1):
            for k,v in test(aa,bb,*l["n_randomized"]).items():
                lo,hi=bound(z["p_as_printed"])
                if lo<=D(v)<=hi:
                    candidates.append({"n_yes":[aa,bb],"test":k,"p":round(v,10)})
    rescue_ITT[z["name"]]=candidates
tb1={q[0]:q[1:3] for q in l["baseline_table1"] if len(q)==4 and q[1]}
tb2={q[0]:[q[1],q[4]] for q in l["paired_table2"] if len(q)==7}
# Compare like with like after disambiguating table subheadings WBWM and NAWM.
def disambiguate(table,indices,size):
    row={}
    sect=""
    for t in table:
        if t[0] in ("NAWM","WBWM"):sect=t[0]
        if len(t)==size and all(t[i] for i in indices):
            k=t[0]
            if k.startswith(("FA","MD(")): k=sect+" "+k
            row[k]=[t[i] for i in indices]
    return row
A=disambiguate(l["baseline_table1"],[1,2],4)
B=disambiguate(l["paired_table2"],[1,4],7)
mismatch=[]
for k in A.keys() & B.keys():
    for i,j in enumerate(["RIC","control"]):
        a=A[k][i];b=B[k][i]
        if a!=b:mismatch.append({"measure":k,"arm":j,"table1":a,"table2":b})
cm=[{**q,"within_family_Bonferroni_sensitivity":round(min(float(q["p"])*len(l["cognitive_ANCOVA"]),1),6)} for q in l["cognitive_ANCOVA"]]
assert [q["measure"] for q in cm if float(q["p"])<.05]==["JLO"]
w=x["wang2017"]
ci=[]
for k,p,lo,hi,pv in w["effect_CI_cognition"]:
    ml,mh=bound(lo);ul,uh=bound(hi)
    mid=(ml+ul)/2,(mh+uh)/2
    ci.append({"outcome":k,"point":p,"CI":[lo,hi],"p_as_printed":pv,
        "midpoint_interval":list(map(float,mid)),"ordinary_symmetric_CI_compatible":overlap(bound(p),mid)})
assert [z["outcome"] for z in ci if not z["ordinary_symmetric_CI_compatible"]]==["MoCA visuospatial executive"]
sm={"TMT-A baseline":(131.88,19),"TMT-A post":(128.47,19),"TMT-B baseline":(244.61,19),
    "TMT-B post":(197.28,19),"JLO baseline":(17.50,19),"JLO post":(18.44,19)}
den={}
for k,(mean,n) in sm.items():
    a,b=bound(format(mean,".2f"))
    den[k]=[i for i in range(2,n+1) if D(i)*a <= (D(i)*a).to_integral_value(rounding="ROUND_CEILING") <= D(i)*b]
all_CIs=[]
for z in w["full_pdf_numeric_CI_rows"]:
    a,b=bound(z["lo"]);c,d=bound(z["hi"])
    mi=(a+c)/2,(b+d)/2
    good=overlap(mi,bound(z["effect"]))
    u,v=D(z["lo"]),D(z["hi"])
    near=0 if abs(u)<abs(v) else 1
    if near==0:u=-u
    else:v=-v
    flipped=sorted([u,v])
    all_CIs.append({**z,"midpoint_compatible":good,
        "if_near_zero_endpoint_were_flipped":[float(q) for q in flipped],
        "flip_midpoint_compatible":overlap(bound(z["effect"]),((u+v)/2-D(".0005"),(u+v)/2+D(".0005"))),
        "flip_crosses_zero":flipped[0]<0<flipped[1]})
H=x["he2020"]; nh=H["n_control"];na=H["n_active"]
he=[]
for z in H["clinical_table2"]:
    def pool(c,a):
        mc,sc=map(float,c);ma,sa=map(float,a)
        se=sqrt(((nh-1)*sc*sc+(na-1)*sa*sa)/(nh+na-2)*(1/nh+1/na))
        return (ma-mc)/se
    yz=z["control_time"];xz=z["active_time"]
    he.append({"measure":z["measure"],"control_and_active_change":[round(float(D(yz[1][0])-D(yz[0][0])),5),
                                                                   round(float(D(xz[1][0])-D(xz[0][0])),5)],
              "pooled_t_from_displayed_pre_and_post":list(map(lambda v:round(v,8),[pool(y,u) for y,u in zip(yz,xz)])),
              "P_as_printed_pre_and_post":z["P"],"t_as_printed_pre_and_post":z["t_value"]})
he_stroke=test(*H["new_strokes"],nh,na)
print(json.dumps({"he2020_cognitive_function_and_burden":he,"he2020_stroke_P_positive_control":he_stroke,
 "liao_baseline_categorical":out,"liao_rescue_nominal_42_with_2_and_3_participants_added":rescue_ITT,
 "wang_full_pdf_numeric_CIs_total":len(all_CIs),
 "wang_full_pdf_midpoint_crossings":[z for z in all_CIs if not z["midpoint_compatible"]],
 "liao_baseline_printed_differences":sorted(mismatch,key=lambda q:(q["measure"],q["arm"])),
 "liao_control_n_if_individual_values_integers_and_same_scale":den,
 "liao_8_cognitive_between_arm_ANCOVA":cm,
 "liao_registered_primary_and_randomized_analyzed_chain":{k:l[k] for k in ["registry_primary","registry_actual","n_randomized","n_analysed","n_abstract"]},
 "wang_cognitive_ci_ordinary_midpoint_checks":ci,
 "wang_and_mi_registry_link":{k:w[k] for k in ["both_trials_registration","registry_actual","original_randomized","original_analysed","mi_2016_n"]},
 "same_registry_samples_overlap_lower_bound_if_both_within_36":max(0,w["mi_2016_n"]+sum(w["original_analysed"])-w["original_randomized"]),
 "alhashimi_descriptive_evidence_rows":x["systematic_review_2024"]},ensure_ascii=False,indent=2))
