#!/usr/bin/env python3
"""Offline reproduction from original public aggregate cells; Python standard library."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import sys


def rounded(x, q, places, scale=1):
    return abs(F(x)*scale-F(q)) <= F(1,2*10**places)


def choices(n, q, places=3, scale=1):
    center = F(q)*n/scale
    radius = F(n,2*scale*10**places)
    return list(range(max(0,math.ceil(center-radius)),min(n,math.floor(center+radius))+1))


def metrics(c):
    tp,fp,fn,tn=c
    return dict(zip(("sensitivity","specificity","accuracy","PPV","NPV"),
                    (F(tp,tp+fn),F(tn,fp+tn),F(tp+tn,sum(c)),F(tp,tp+fp),F(tn,tn+fn))))


def cp(k,n):
    """Two-sided 95% Clopper-Pearson; bisection of exact binomial tail."""
    # n is small (<=239); inner sum is the binomial CDF with exact coefficients.
    def solve(level, last):
        lo,hi=0.,1.
        coeff=[math.comb(n,j) for j in range(last+1)]
        for _ in range(65):
            x=(lo+hi)/2
            cdf=math.fsum(b*x**j*(1-x)**(n-j) for j,b in enumerate(coeff))
            if cdf>level: lo=x
            else: hi=x
        return (lo+hi)/2
    return [0. if k==0 else solve(.975,k-1),1. if k==n else solve(.025,k)]


def matches_ci(ci,printed,places=1,scale=100):
    return all(rounded(x,y,places,scale) for x,y in zip(ci,printed))


def he(a):
    bn=a["setd_table_1_benign_by_source"];mn=a["setd_table_1_malignant_by_source"]
    result={}
    for block in ("validation","external_test"):
        m,b=(mn[1],bn[1]) if block=="validation" else (sum(mn[2:]),sum(bn[2:]))
        rows=[]
        for name,tp,npos,tn,nneg,shown,low,high,auc in a[block]:
            assert (m,b)==(npos,nneg)
            actual=F(tp+tn,m+b)
            bins=choices(m+b,shown)
            rows.append({"model":name,"correct_count":tp+tn,"n":m+b,
                         "exact_accuracy":actual,"shown_accuracy":shown,
                         "matches_at_3dp":rounded(actual,shown,3),
                         "compatible_correct_count_from_ACC":bins,
                         "shown_ACC_interval":[low,high],
                         "exact_CI_from_actual_counts":cp(tp+tn,m+b),
                         "exact_CI_from_shown_accuracy_numerator":[cp(k,m+b) for k in bins]})
            if name=="Bosniak 2019":
                rows[-1]["binary_auc"]=(F(tp,m)+F(tn,b))/2
                assert rounded(rows[-1]["binary_auc"],auc,3)
        result[block]=rows
    result["accuracy_mismatch_n"]=sum(not d["matches_at_3dp"] for block in result.values() for d in block)
    assert result["accuracy_mismatch_n"]==8
    total_seg=sum(a["segmentation_totals_training_validation_external_sources"][2:])
    result["external_SETD_ACC_0p988_on_segmentation_n"] = choices(total_seg,"0.988")
    y=a["yuan_2026_comparator"]; out={}
    for b,n_key in (("validation","validation_n_malignant_benign"),("external_test","external_n_malignant_benign")):
        np,nn=y[n_key]
        rows=[]
        for name,se,sp,acc in y[b]:
            tp,=choices(np,se)
            tn,=choices(nn,sp)
            got=F(tp+tn,np+nn)
            assert rounded(got,acc,3)
            rows.append({"model":name,"TP":tp,"TN":tn,"n":np+nn,"pooled_accuracy":got})
        out[b]=rows
    result["yuan_2026_count_check"]=out
    return result


def ren(a):
    cut=a["positive_from_index"]
    out={}
    for g in a["rows"]:
        mt=g["pathology_malignant_grade_n"];bt=g["pathology_benign_grade_n"]
        assert sum(mt)+sum(bt)==a["pathology_n"]
        assert sum(g["full_grade_n"])==a["n_lesions"]
        assert sum(mt)==a["ref_malignant_total"]
        assert sum(bt)+a["followup_label_benign_n"]==a["ref_benign_total"]
        tp,fn=sum(mt[cut:]),sum(mt[:cut])
        npositive=sum(g["full_grade_n"][cut:])
        fp=npositive-tp
        c=[tp,fp,fn,a["ref_benign_total"]-fp]
        path=[tp,sum(bt[cut:]),fn,sum(bt[:cut])]
        shown=g["published_TP_FP_FN_TN"]
        pe=F((c[0]+c[1])*(c[0]+c[2])+(c[2]+c[3])*(c[1]+c[3]),sum(c)**2)
        out[g["method"]]={"pathology_only_cells_TP_FP_FN_TN":path,
                         "grade_count_reconstructed_cells_TP_FP_FN_TN":c,
                         "published_cells_TP_FP_FN_TN":shown,
                         "grade_positive_N":npositive,"published_positive_N":sum(shown[:2]),
                         "whole_reconstructed_metrics":metrics(c),"pathology_only_metrics":metrics(path),
                         "followup_aggregate_negative_under_rule":a["followup_label_benign_n"]-(fp-path[1]),
                         "whole_reconstructed_kappa":(metrics(c)["accuracy"]-pe)/(1-pe)}
    assert out["Ruijin CEUS"]["grade_positive_N"]==55
    return out


def almalki(a):
    p,b=a["analysis_malignant"],a["analysis_benign"]
    groups=[]
    for g in a["groups"]:
        tp,=choices(p,g["rates"][0],places=1,scale=100)
        tn,=choices(b,g["rates"][1],places=1,scale=100)
        assert rounded(F(tp+tn,p+b),g["rates"][2],1,100)
        ci=[cp(k,n) for k,n in ((tp,p),(tn,b),(tp+tn,p+b))]
        ok=[matches_ci(x,y) for x,y in zip(ci,g["intervals"])]
        assert ok==[True,True,False]
        groups.append({"method":g["method"],"n":p+b,"cells_TP_FP_FN_TN":[tp,b-tn,p-tp,tn],
                       "correct":tp+tn,"exact_CP_intervals_sensitivity_specificity_accuracy":ci,
                       "printed_CI_same_order":g["intervals"],"CI_match_in_printed_order":ok})
    for i in range(2):
        assert matches_ci(groups[i]["exact_CP_intervals_sensitivity_specificity_accuracy"][-1],
                          groups[1-i]["printed_CI_same_order"][-1])
    return groups


def part(n,k):
    if k==0:
        if n==0: yield ()
    else:
        for i in range(n+1):
            for p in part(n-i,k-1):
                yield (i,)+p


def bounded(n,caps):
    if len(caps)==0:
        if n==0: yield ()
    else:
        for i in range(max(0,n-sum(caps[1:])),min(n,caps[0])+1):
            for p in bounded(n-i,caps[1:]):
                yield (i,)+p


def flow(c,n,candidate,i=0):
    if i==n:
        if not any(c): yield ()
    else:
        for r in candidate(i,c):
            if all(x<=y for x,y in zip(r,c)):
                for tail in flow([y-x for x,y in zip(r,c)],n,candidate,i+1):
                    yield (r,)+tail


def paired_exact(a,b):
    if a==b: return 1.
    tot=a+b
    return min(1.,2*sum(math.comb(tot,k) for k in range(min(a,b)+1))/2**tot)


def cross(z,i):
    n=len(z)
    return (sum(z[r][c] for r in range(i,n) for c in range(i)),
            sum(z[r][c] for r in range(i) for c in range(i,n)))


def auc(m,b):
    return F(sum(x*(2*sum(b[:i])+b[i]) for i,x in enumerate(m)),2*sum(m)*sum(b))


def placements(other,positive,cut=None):
    if cut is None:
        return [((sum(other[:i]) if positive else sum(other[i+1:]))+other[i]/2)/sum(other)
                for i in range(len(other))]
    if positive:
        return [(sum(other[:cut])/sum(other)+int(i>=cut))/2 for i in range(len(other))]
    return [(sum(other[cut:])/sum(other)+int(i<cut))/2 for i in range(len(other))]


def paired_delong(zpos,zneg,oldm,newm,oldb,newb,cut=None):
    """DeLong's paired two-sample placement covariance from grade cross-counts."""
    ds=[];vs=[]
    for old,new,matrix,positive in ((oldb,newb,zpos,True),(oldm,newm,zneg,False)):
        x=placements(old,positive,cut)
        y=placements(new,positive,cut)
        n=sum(map(sum,matrix))
        e=[(y[j]-x[i],num) for i,row in enumerate(matrix) for j,num in enumerate(row)]
        avg=math.fsum(d*c for d,c in e)/n
        v=math.fsum(c*(d-avg)**2 for d,c in e)/(n*(n-1))
        ds.append(avg);vs.append(v)
    assert abs(ds[0]-ds[1]) < 1e-12
    return math.erfc(abs(ds[0])/math.sqrt(2*sum(vs)))


def chen(a):
    rn,cn=a["source_n"],a["dest_n"]
    rm,cm=a["source_malignant"],a["dest_malignant"]
    rb,cb=([n-m for n,m in zip(ns,ms)] for ns,ms in ((rn,rm),(cn,cm)))
    d,e,u=(a[x] for x in ("source_row_downgraded","source_row_unchanged","source_row_upgraded"))
    cut=a["positive_from_index"];size=len(rn)
    assert [sum(r) for r in zip(d,e,u)]==rn
    feasible_all=feasible_labeled=0
    p_ranges={"pair_sensitivity":[],"pair_specificity":[],"pair_accuracy":[],
              "delong_full_grade":[],"delong_binary":[]}
    def options(i,limits):
        for l in part(d[i],i):
            for v in part(u[i],size-i-1):
                yield l+(e[i],)+v
    for joint in flow(cn,size,options):
        feasible_all+=1
        def p_options(i,limits):
            return bounded(rm[i],[min(x,y) for x,y in zip(joint[i],limits)])
        for m in flow(cm,size,p_options):
            feasible_labeled+=1
            b=tuple(tuple(x-y for x,y in zip(j,k)) for j,k in zip(joint,m))
            mp,mq=cross(m,cut);bp,bq=cross(b,cut)
            p_ranges["pair_sensitivity"].append(paired_exact(mp,mq))
            p_ranges["pair_specificity"].append(paired_exact(bp,bq))
            p_ranges["pair_accuracy"].append(paired_exact(mp+bq,mq+bp))
            p_ranges["delong_full_grade"].append(paired_delong(m,b,rm,cm,rb,cb))
            p_ranges["delong_binary"].append(paired_delong(m,b,rm,cm,rb,cb,cut))
    assert (feasible_all,feasible_labeled)==(379,8266)
    out={"possible_full_grade_transition_tables":feasible_all,
         "possible_pathology_stratified_tables":feasible_labeled,
         "ordinary_paired_P_ranges":{k:[min(v),max(v)] for k,v in p_ranges.items()},
         "delong_full_grade_N_P_at_least_0p05":sum(p>=.05 for p in p_ranges["delong_full_grade"]),
         "full_grade_AUC_by_method":[auc(rm,rb),auc(cm,cb)],
         "full_grade_AUC_delta":auc(cm,cb)-auc(rm,rb)}
    tables=[]
    for ms,bs,g,h in ((rm,rb,a["full"][0],a["restricted"][0]),(cm,cb,a["full"][1],a["restricted"][1])):
        cells=[sum(ms[cut:]),sum(bs[cut:]),sum(ms[:cut]),sum(bs[:cut])]
        remain=[cells[0],cells[1],cells[2],cells[3]-a["removed_cyst_n"]]
        for c,line in ((cells,g),(remain,h)):
            mr=metrics(c)
            ba=(mr["sensitivity"]+mr["specificity"])/2
            assert rounded(ba,line["auc"],3)
            comps=[rounded(mr[k],v,2,100) for k,v in zip(a["table_3_rates_order"],line["percent"])]
            assert all(comps)
            tables.append({"group":line["group"],"cohort_n":sum(c),"cells_TP_FP_FN_TN":c,
                           "binary_AUC":ba,"table_3_metrics":mr,"all_five_target_metrics_match":all(comps)})
    out["binary_table_3_results"]=tables
    out["full_binary_AUC_delta"]=tables[2]["binary_AUC"]-tables[0]["binary_AUC"]
    return out


def clean(x):
    if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean(y) for y in x]
    if isinstance(x,(F,float)): return float(format(float(x),".13g"))
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stdin",action="store_true")
    arg=p.parse_args()
    data=json.load(sys.stdin) if arg.stdin else json.loads((Path(__file__).resolve().parent/"aggregate-inputs.json").read_text(encoding="utf-8"))
    made={k:f(data[k]) for k,f in [("he_2024",he),("ren_2021",ren),("almalki_2023",almalki),("chen_2025",chen)]}
    print(json.dumps(clean(made),indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False))


if __name__=="__main__":
    main()
