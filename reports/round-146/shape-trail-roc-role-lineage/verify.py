"""Offline re-fit of published aggregate strata and forest points."""
import itertools
import json
import math
from pathlib import Path
from collections import defaultdict
from statistics import NormalDist


def outnum(x):
    return round(x,9)


def count_for(q,n):
    # q is observed per mille, allowing either closed rounding endpoint.
    lo = -(-(2*q-1)*n // 2000)
    hi = (2*q+1)*n // 2000
    return list(range(max(0,lo), min(n,hi)+1))


def independent_round(q,n):
    # Round each rate*group_n to nearest integer, choosing upward at a tie.
    return (2*q*n+1000)//2000


def within(x,q):
    return abs(x-q/1000) <= .0005+1e-12


def cp_cdf(p,k,n):
    if k<0:
        return 0.0
    if k>=n:
        return 1.0
    lc=math.lgamma(n+1)
    lp=math.log(p)
    lm=math.log1p(-p)
    return math.fsum(math.exp(lc-math.lgamma(j+1)-math.lgamma(n-j+1)+j*lp+(n-j)*lm)
                     for j in range(k+1))


def cp_quantile(k,n,prob):
    lower,upper=0.,1.
    for _ in range(52):
        p=(lower+upper)/2
        if cp_cdf(p,k,n)>prob:
            lower=p
        else:
            upper=p
    return (lower+upper)/2


def cp(k,n):
    return [0 if k==0 else cp_quantile(k-1,n,.975),1 if k==n else cp_quantile(k,n,.025)]


def forest(s,u):
    matches=[]
    declared_n_matches=0
    total_comparisons=0
    for x, y in zip(s,u["forest_rows"]):
        assert x["id"]==y["stratum"]
        nc,_,ad=x["n_nc_mci_ad"]
        n=(ad,nc)
        for label in ("A","B"):
            for metric, q, size, target in zip(("sensitivity","specificity"),x["table2_roc_milli"][label],n,y[label]):
                hit=independent_round(q,size)
                miss=independent_round(1000-q,size)
                nn=hit+miss
                estimated=[hit/nn,*cp(hit,nn)]
                assert all(within(z,w) for z,w in zip(estimated,target))
                declared_n_matches+= nn==size
                total_comparisons+=3
                matches.append({"stratum":x["id"],"component":label,"forest_role":metric,
                                "source_header_n":size,"inferred_n_from_independent_rounding":nn,
                                "positive_counts":hit,
                                "rates_and_cp_bounds":[outnum(z) for z in estimated],
                                "printed_point_cp95_milli":target})
    assert total_comparisons==48 and declared_n_matches==15
    # Uniqueness of the anomalous row using only its three forest values and broad cap.
    key=u["forest_rows"][-1]["A"][0]
    fit=[]
    for n in range(2,422):
        for k in count_for(key[0],n):
            if all(within(z,w) for z,w in zip(cp(k,n),key[1:])):
                fit.append([k,n])
    assert fit==[[111,126]]
    return {"matched_point_and_interval_cells":total_comparisons,
            "cells_with_header_and_reconstructed_n_in_agreement_of_16":declared_n_matches,
            "forest_rows":matches,"stratum4_A_sensitivity_compatible_numerator_n_up_to_421":fit,
            "pooled_printed_milli":u["pooled_forest_milli"]}


def stt_a(strata):
    empirical=[]
    s_case=s_normal=n_case=n_normal=0
    for d in strata:
        nn,_,nd=d["n_nc_mci_ad"]
        a,b=d["table2_roc_milli"]["A"]
        cn,cd=count_for(a,nn),count_for(b,nd)
        assert not count_for(a,nd) and len(cn)==len(cd)==1
        empirical.append({"stratum":d["id"],"published_se_milli_and_normal_fraction":[a,cn[0],nn],
                          "published_sp_milli_and_ad_fraction":[b,cd[0],nd],"published_se_on_ad":[]})
        s_case+=cd[0]
        s_normal+=cn[0]
        n_case+=nd
        n_normal+=nn
    return {"by_stratum":empirical,"case_oriented_aggregate":[[s_case,n_case],[s_normal,n_normal]],
            "case_oriented_aggregate_pct":[outnum(100*s_case/n_case),outnum(100*s_normal/n_normal)]}


def ssbetween(n,v):
    N=sum(n)
    return sum(n[j]*n[k]*(v[j]-v[k])**2 for j in range(3) for k in range(j+1,3))/N


def f_box(n,row):
    # Ordering of the three published means is preserved throughout +/- .05.
    # Minimum of convex SSB fixes the extremes inward and clips the middle
    # to the weighted average of the two extremes. Max is at a cube vertex.
    m,s=row["means"],row["sds"]
    assert len(n)==3 and all(a>=2 for a in n) and m[0]+.05 < m[1]-.05 < m[1]+.05 < m[2]-.05
    l,h=m[0]+.05,m[2]-.05
    mid=min(m[1]+.05,max(m[1]-.05,(n[0]*l+n[2]*h)/(n[0]+n[2])))
    b0=ssbetween(n,(l,mid,h))
    b1=ssbetween(n,m)
    b2=max(ssbetween(n,[x+.05*d for x,d in zip(m,dds)]) for dds in itertools.product((-1,1),repeat=3))
    return [(sum(n)-3)*b/(2*sum((ni-1)*(si+shift)**2 for ni,si in zip(n,s)))
            for b,shift in zip((b0,b1,b2),(.05,0,-.05))]


def f_overlaps(f,row):
    d=0.5*10**(-row["f_precision"])
    return f[0]<=row["f"]+d and f[2]>=row["f"]-d


def half_group(a,b,cap):
    db=defaultdict(list)
    for (x,kx),(y,ky) in itertools.product(a,b):
        c=tuple(i+j for i,j in zip(x,y))
        if all(j<=w for j,w in zip(c,cap)):
            db[c].append((kx[0]+ky[0],kx[1]+ky[1]))
    return db


def solve_b(strata,cap,switched):
    records=[]
    for d in strata:
        nn=d["n_nc_mci_ad"]
        qs=d["table2_roc_milli"]["B"]
        q_nc,q_ad=qs if switched else qs[::-1]
        options=[range(min(n-2,h)+1) for n,h in zip(nn,cap)]
        a=[(s,count_for(q_nc,nn[0]-s)) for s in options[0]]
        b=[(s,count_for(q_ad,nn[2]-s)) for s in options[2]]
        a=[(s,c[0]) for s,c in a if c]
        b=[(s,c[0]) for s,c in b if c]
        fopts=[]
        fit=[]
        for (x,kx),y,(z,kz) in itertools.product(a,options[1],b):
            box=f_box([n-l for n,l in zip(nn,(x,y,z))],d["table1_B"])
            fopts.append(box)
            if f_overlaps(box,d["table1_B"]):
                fit.append(((x,y,z),(kx,kz)))
        records.append((d["id"],len(a),len(b),fit,fopts))
    left=half_group(records[0][3],records[1][3],cap)
    right=half_group(records[2][3],records[3][3],cap)
    candidates=set()
    ct=0
    for k,L in left.items():
        R=right.get(tuple(v-s for v,s in zip(cap,k)),[])
        for a,b in itertools.product(L,R):
            ct+=1
            candidates.add((a[0]+b[0],a[1]+b[1]))
    return {"local_F_and_ROC_options":[{"stratum":id,"normal_ROC_options":s1,"ad_ROC_options":s2,
            "joint_F_and_ROC_options":len(fit)} for id,s1,s2,fit,fopts in records],
            "cross_stratum_allocations":ct,"normal_and_ad_aggregate_numerators":sorted(candidates)}


def stt_b(s):
    d=s["strata"]
    a=solve_b(d,s["stt_b_noncompletion"],False)
    b=solve_b(d,s["stt_b_noncompletion"],True)
    assert a["cross_stratum_allocations"]==0
    assert b["cross_stratum_allocations"]==6330
    assert b["normal_and_ad_aggregate_numerators"]==[(1002,206)]
    nc,_,ad=[n-k for n,k in zip(s["study_n"],s["stt_b_noncompletion"])]
    return {"published_labels_used_as_clinical_roles":a,"roles_exchanged":b,
            "case_oriented_aggregate_by_compatible_allocations":[[206,ad],[1002,nc]],
            "case_oriented_aggregate_pct":[outnum(100*206/ad),outnum(100*1002/nc)]}


def auc_comparison(d):
    A,B=d["a"],d["b"]
    hw=NormalDist().inv_cdf(.975)
    sdA=(d["a_ci"][1]-d["a_ci"][0]+1)/(2000*hw)
    sdB=(d["b_ci"][1]-d["b_ci"][0]+1)/(2000*hw)
    # generous rounding for all four CI endpoints and both AUCs
    mind=max(0,abs(B-A)-1)/1000
    z=mind/(sdA+sdB)
    assert z > d["comparison_z"]+.005
    return {"max_se_a":outnum(sdA),"max_se_b":outnum(sdB),"min_abs_auc_diff":outnum(mind),
            "min_abs_z":outnum(z),"printed_z":d["comparison_z"],
            "max_ordinary_two_sided_p_at_min_z":outnum(2*(1-NormalDist().cdf(z)))}


def main():
    d=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    z=d["zhao"]
    strata=z["strata"]
    out={
        "zhao_STT_A":stt_a(strata),"zhao_STT_B":stt_b(z),
        "zhao_ordinary_group1_AUC_z_bound":auc_comparison(z["stratum1_auc"]),
        "yu_STT_forest":forest(strata,d["yu"]),
        "zhao_table1_STT_A_positive_control":[
            {"stratum":x["id"],"printed_F":x["table1_A"]["f"],
             "F_box":list(map(outnum,f_box(x["n_nc_mci_ad"],x["table1_A"]))),
             "rounding_has_overlap":f_overlaps(f_box(x["n_nc_mci_ad"],x["table1_A"]),x["table1_A"])}
             for x in strata],
        "cohort_scope":{"combined_strata_n":[sum(x["n_nc_mci_ad"][j] for x in strata) for j in range(3)],
                         "reported_B_failures_first":sum(z["stt_b_noncompletion"]),
                         "reported_B_failures_later":z["stt_b_noncompletion_second_text"],
                         "one_minute_subset_n":sum(z["stt_b_first_minute_groups"])}
    }
    assert all(x["rounding_has_overlap"] for x in out["zhao_table1_STT_A_positive_control"])
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
