#!/usr/bin/env python3
"""Offline checks for published AVLT aggregates. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
import json
import math

def f(x):
    return F(str(x))

def prefer(x,d=10):
    return round(float(x),d)

def interval(x,d):
    h=F(1,2*10**d)
    return f(x)-h,f(x)+h

def between(x,src,d):
    lo,hi=interval(src,d)
    return lo<=f(x)<=hi

def count_options(pct,n,d=1):
    lo,hi=interval(pct,d)
    return list(range(max(0,math.ceil(n*lo/100)),min(n,math.floor(n*hi/100))+1))

def sided_t_p(t,df):
    # t=sqrt(df)*tan(theta); t-density*Jacobian is proportional to cos^(df-1).
    start=math.atan(t/math.sqrt(df))
    end=math.pi/2
    steps=8192
    h=(end-start)/steps
    def v(i):
        return math.cos(start+i*h)**(df-1)
    s=v(0)+v(steps)+sum((4 if i%2 else 2)*v(i) for i in range(1,steps))
    scale=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2)-math.log(math.pi)/2)
    return 2*scale*h*s/3

def pearson_same_n(a,b,n):
    return F(2*n*(a-b)**2,(a+b)*(2*n-a-b))

def mcn_exact(a,b,n):
    X=[]
    for common in range(max(0,a+b-n),min(a,b)+1):
        x,y=a-common,b-common
        d=x+y
        v=min(x,y)
        exact=min(F(1),F(2*sum(math.comb(d,k) for k in range(v+1)),2**d))
        X.append((d,exact))
    return X

def paired_score_p_bound(n,data_sr,data_lr):
    m1,s1=data_sr
    m2,s2=data_lr
    mean_lo=f(m1)-f(m2)-F(1,100)
    sd_hi=f(s1)+f(s2)+F(1,100)
    t=float(mean_lo/sd_hi)*math.sqrt(n)
    return [prefer(mean_lo),prefer(sd_hi),prefer(t),prefer(sided_t_p(t,n-1))]

def roc_rows(k):
    nc,amci,_=k["n"]
    rs=[]
    for name,row in zip(["SR","LR"],k["roc"]):
        cut,auc,alo,ahi,se,sp=row
        rs.append({"name":name,"diagnosis_positive_le":cut,"auc_point_and_CI":[auc,alo,ahi],
                  "sensitivity_specificity_printed_pct":[se,sp],
                  "ordinary_counts_from_labelled_denominators":[count_options(se,amci),count_options(sp,nc)],
                  "reverse_label_counts":[count_options(se,nc),count_options(sp,amci)]})
    def common(column,maximum):
        values=[y[column] for y in k["roc"]]
        return [j for j in range(1,maximum+1) if all(count_options(p,j) for p in values)]
    return {
      "rows":rs,
      "same_n_candidates_up_to_printed_total":{
        "as_labelled_case":common(4,amci),"as_labelled_control":common(5,nc),
        "reversed_case":common(5,amci),"reversed_control":common(4,nc)
      },
      "AUC_LR_minus_SR":prefer(f(k["roc"][1][1])-f(k["roc"][0][1])),
      "AUC_difference_two_sided_normal_p_from_printed_Z":prefer(math.erfc(k["auc_difference_z"]/math.sqrt(2)))
    }

def qmin(n,s):
    if not n:
        return 0 if s==0 else math.inf
    v,r=divmod(s,n)
    return (n-r)*v*v+r*(v+1)**2

def cross_table_70(d):
    r=d["rows"][2]
    n=r["n"][1]
    zopts=count_options(r["zero"][0],n)
    nopts=count_options(r["roc"][0][4],n)
    assert len(zopts)==len(nopts)==1
    z,printed_pos=zopts[0],nopts[0]
    k=r["roc"][0][0]
    limit=d["score_limits"][1]
    mean,sd=r["sr"][1]
    a,b=interval(mean,2)
    possible_sums=list(range(math.ceil(n*a),math.floor(n*b)+1))
    sd_upper=interval(sd,2)[1]
    upper_by_sum_only=(printed_pos-z)*k+(n-printed_pos)*limit
    capacities={}
    for denom_factor in [n-1,n]:
        n_ge=[]
        margins=[]
        for n_pos in range(z,n+1):
            low=n_pos-z
            high=n-n_pos
            best=None
            for S in possible_sums:
                valid_small_sums=range(max(low,S-limit*high),min(k*low,S-(k+1)*high)+1)
                q_cap=math.floor(denom_factor*sd_upper**2+F(S*S,n))
                for low_sum in valid_small_sums:
                    lower=qmin(low,low_sum)+qmin(high,S-low_sum)
                    gap=lower-q_cap
                    best=gap if best is None else min(best,gap)
            if best is not None and best<=0:
                n_ge.append(n_pos)
            if n_pos in [291,292,313,314]:
                margins.append([n_pos,best])
        capacities[str(denom_factor)]={"necessary_upper_low_score_cases":max(n_ge),
                                       "necessary_inequality_min_gap_select_n":margins}
    cap=capacities[str(n)]["necessary_upper_low_score_cases"]
    possible_denoms=[i for i in range(1,n+1) if any(v<=cap for v in count_options(r["roc"][0][4],i))]
    assert possible_sums==[451,452,453] and z==156 and printed_pos==314 and upper_by_sum_only==448
    assert capacities[str(n-1)]["necessary_upper_low_score_cases"]==cap==291 and max(possible_denoms)==298
    return {"n_full":n,"zeros":z,"printed_Se_count_if_same_full_n":printed_pos,
            "possible_total_score_sums":possible_sums,"max_total_from_cutoff_and_zero_count_only":upper_by_sum_only,
            "necessary_second_moment_cap":capacities,
            "upper_Sensitivity_if_same_full_n_pct":prefer(F(100*cap,n)),
            "largest_standard_ROC_subset_n_compatible_with_count_cap":max(possible_denoms),
            "minimum_removed_relative_to_table2_n":n-max(possible_denoms)}

def verify_zhao(d):
    roc={}; zeros={}; pd={}
    for k in d["rows"]:
        a=k["age"]
        _,n,_=k["n"]
        sr,lr,c,p=k["zero"]
        (a0,), (b0,)=count_options(sr,n),count_options(lr,n)
        X=pearson_same_n(a0,b0,n)
        P=math.erfc(math.sqrt(float(X)/2))
        pairs=mcn_exact(a0,b0,n)
        zeros[a]={"n_same":n,"zero_SR_LR":[a0,b0],"independent_Pearson_chi_p":[prefer(X),prefer(P)],
                  "printed_chisq_and_p_both_match_independent_Pearson":between(X,c,3) and between(P,p,3),
                  "paired_McNemar_exact_p_range_given_margins":[prefer(min(v for _,v in pairs)),prefer(max(v for _,v in pairs))],
                  "paired_discordance_range":[min(x for x,_ in pairs),max(x for x,_ in pairs)],
                  "paired_exact_p_candidates_matching_printed_p":[b for b,v in pairs if between(v,p,3)]}
        assert zeros[a]["printed_chisq_and_p_both_match_independent_Pearson"]
        pd[a]=paired_score_p_bound(n,k["sr"][1],k["lr"][1])
        roc[a]=roc_rows(k)
    direct=sum(bool(z) for age in roc.values() for row in age["rows"] for z in row["ordinary_counts_from_labelled_denominators"])
    opp=sum(bool(z) for age in roc.values() for row in age["rows"] for z in row["reverse_label_counts"])
    assert direct==4 and opp==11
    assert max(r[3] for r in pd.values())<.5
    assert pd["70–79"][3]<.05
    n,mu,sd=d["age_50_59_mild_AD"]
    reciprocal = [sum(r["n"][i] for r in d["rows"]) for i in range(3)]
    assert reciprocal==d["n_by_group"] and sum(reciprocal)==d["n_total"]
    return {"counts_closure":reciprocal,"ROC_complete_n_ordinary_rates":direct,"ROC_complete_n_reverse_rates":opp,
            "ROC_rate_compatible":roc,"zero_score_contingency":zeros,"paired_difference_conservative_bound_mean_sd_t_p":pd,
            "moment_ceiling_70_79":cross_table_70(d),
            "age_50_59_AD_printed_versus_sample_sd_cap_10_years":[sd,prefer(5*math.sqrt(n/(n-1)))]}

def d_cohen(mu_s, n1, n2, options):
    (a,s),(b,t)=[mu_s[k] for k in options]
    def g(x,y,u,v):
        return (x-y)/math.sqrt(((n1-1)*u*u+(n2-1)*v*v)/(n1+n2-2))
    x=g(a,b,s,t)
    lo=g(a-.05,b+.05,s+.05,t+.05)
    hi=g(a+.05,b-.05,s-.05,t-.05)
    return [prefer(v) for v in [x,lo,hi]]

def verify_references(a):
    years=a["linked_domestic_Guo2014"]
    assert years["n_in_order_aMCI_AD_NC"]==[a["n_by_group"][1],a["n_by_group"][2],a["n_by_group"][0]]
    assert years["recall_times_minutes"]==a["short_minutes"]+[a["long_minutes"]] and years["aMCI_short_long_r"]==a["printed_correlation"]
    return {"same_printed_three_group_n_minutes_and_correlation":"Guo 2014 p.61 [6] and Zhao 2012",
            "comparison_describes_same_linked_report_not_an_independent_sample":True}

j=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
d=j["Zhao2012"]
v=j["Jin2019_domestic_WHO_UCLA"]
NC,Am,AD=v["n_by_group"]
data=[d_cohen(v["delayed"],NC,Am,[0,1]),d_cohen(v["delayed"],NC,AD,[0,2]),d_cohen(v["cue"],Am,AD,[1,2])]
j11={"pooled_d_point_and_wider_rounding_band":data,"printed_d_in_band":[lo-.05<=d<=hi+.05 for d,(_,lo,hi) in zip(v["printed_selected_cohen_d"],data)]}
assert all(j11["printed_d_in_band"])
out={"huashan_2012":verify_zhao(d),"publication_restatement":verify_references(d),
     "domestic_2016_other_design":j["Li2016_domestic"],"domestic_WHO_UCLA_2019_positive_control":j11}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
