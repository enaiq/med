#!/usr/bin/env python3
"""Reproduce the HDS-R publication checks from public aggregates, entirely offline."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def number(x):
    return round(float(x), 8)


def closed(x):
    h=F(1,2*10**len(x.partition(".")[2]))
    v=F(x)
    return (v-h,v+h)


def overlap(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1])


def possible_numerators(n,printed,scale=1):
    a,b=closed(printed)
    return list(range(max(0,math.ceil(a*n/scale)),min(n,math.floor(b*n/scale))+1))


def standard_error(s1,s0,n1,n0,pooled):
    if pooled:
        v=((n1-1)*s1*s1+(n0-1)*s0*s0)/(n1+n0-2)
        return math.sqrt(v*(F(1,n1)+F(1,n0)))
    return math.sqrt(s1*s1/n1+s0*s0/n0)


def t_box(row,n1,n0,pooled=False):
    a1,b1=closed(row["mean1"])
    a0,b0=closed(row["mean0"])
    c1,d1=closed(row["sd1"])
    c0,d0=closed(row["sd0"])
    return ((a0-b1)/standard_error(d1,d0,n1,n0,pooled),
            (b0-a1)/standard_error(c1,c0,n1,n0,pooled))


def df_x(x,n1,n0):
    return (1+x)**2/(x*x/(n1-1)+F(1,n0-1))


def df_box(row,n1,n0):
    a,b=closed(row["sd1"])
    c,d=closed(row["sd0"])
    mn=(a/d)**2*F(n0,n1)
    mx=(b/c)**2*F(n0,n1)
    critical=F(n1-1,n0-1)
    candidates=[mn,mx]
    if mn<=critical<=mx:
        candidates.append(critical)
    values=[df_x(x,n1,n0) for x in candidates]
    return min(values),max(values)


def legacy(data):
    n1,n0=data["n1"],data["n0"]
    result=[]
    for r in data["rows"]:
        b=closed(r["reported_abs_t"])
        var=F(r["mean0"])-F(r["mean1"])
        t=t_box(r,n1,n0)
        p=t_box(r,n1,n0,True)
        raw_p=var/standard_error(F(r["sd1"]),F(r["sd0"]),n1,n0,True)
        raw_w=var/standard_error(F(r["sd1"]),F(r["sd0"]),n1,n0,False)
        max_dm=closed(r["mean0"])[1]-closed(r["mean1"])[0]
        min_sd=min(closed(r["sd0"])[0],closed(r["sd1"])[0])
        upper=max_dm*math.sqrt(F(n1+n0,4))/min_sd
        result.append({
            "tool":r["name"],
            "welch_central":number(raw_w),"pooled_central":number(raw_p),
            "welch_box":list(map(number,t)),"pooled_box":list(map(number,p)),
            "ordinary_welch_matches_printed":overlap(t,b),
            "ordinary_pooled_matches_printed":overlap(p,b),
            "both_methods_upper_bound_over_any_split_up_to_total":number(upper),
        })
    assert [x["ordinary_welch_matches_printed"] for x in result]==[False,False,False]
    assert [x["ordinary_pooled_matches_printed"] for x in result]==[False,False,True]
    assert result[1]["both_methods_upper_bound_over_any_split_up_to_total"] < 12.565
    return result


def taiwan(a):
    assert a["recruited"]-a["excluded"]==a["n1"]+a["n0"]
    assert sum(a["other_fin_diagnosis_counts"])==a["n0"]
    t_reconstructed=t_box(a,a["n1"],a["n0"])
    df_reconstructed=df_box(a,a["n1"],a["n0"])
    n1,n0=a["n1"],a["n0"]
    t_mid=(F(a["mean0"])-F(a["mean1"]))/standard_error(F(a["sd1"]),F(a["sd0"]),n1,n0,False)
    x=(F(a["sd1"])/F(a["sd0"]))**2*F(n0,n1)
    df_mid=df_x(x,n1,n0)
    target_t=closed(a["published_abs_t"])
    target_df=closed(a["published_df"])
    n_total=0
    hits={"ordinary_welch_t_only_criterion_count":0,"satterthwaite_df_only_criterion_count":0,"both_count":0}
    for n in range(2,a["recruited"]-1):
        for m in range(2,a["recruited"]-n+1):
            n_total+=1
            b1=overlap(t_box(a,n,m),target_t)
            b2=overlap(df_box(a,n,m),target_df)
            hits["ordinary_welch_t_only_criterion_count"]+=b1
            hits["satterthwaite_df_only_criterion_count"]+=b2
            hits["both_count"]+=b1 and b2
    pos=possible_numerators(n1,a["sens"])
    neg=possible_numerators(n0,a["spec"])
    assert pos==[37] and not neg and not hits["both_count"] and n_total==2211
    return {
        "complete_groups":[n1,n0],
        "welch_central":number(t_mid),"satterthwaite_central":number(df_mid),
        "welch_box":list(map(number,t_reconstructed)),"satterthwaite_box":list(map(number,df_reconstructed)),
        "candidate_sample_splits_le_69":n_total,"envelope_results":hits,
        "sensitivity_matching_numerators":pos,"specificity_matching_numerators":neg,
        "specificity_neighbors":[[k,n0,number(F(k,n0))] for k in (21,22)],
    }


def transport(a):
    n1,n0,n2=a["n_mci"],a["n_control"],a["n_dementia"]
    slots=[("mci_sens",n1),("mci_spec",n0),("dementia_sens",n2),("dementia_spec",n0+n1)]
    outcome={k:[n,possible_numerators(n,a[k],100)] for k,n in slots}
    assert [p for n,p in outcome.values()]==[[73],[34],[81],[114]]
    return outcome


def main():
    data=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    out={
        "imai_1994":legacy(data["legacy"]),
        "chen_2014":taiwan(data["delirium"]),
        "domestic_transport_conditional_integer_pairs":transport(data["transport"]),
    }
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
