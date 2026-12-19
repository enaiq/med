#!/usr/bin/env python3
"""Recreate CAA diagnostic matrices and follow-up margins from published aggregates."""
import itertools,json,math,sys
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/"inputs.json").read_text())
def bins(s):
    x=F(s); k=10**(len(s.split(".")[-1]) if "." in s else 0)
    return x-F(1,2*k),x+F(1,2*k)
def matches(s,n):
    a,b=bins(s)
    return [k for k in range(n+1) if a<=F(100*k,n)<b]
def val(tp,fn,tn,fp):
    sens,tpv=F(tp,tp+fn),F(tn,tn+fp)
    return dict(tp=tp,fn=fn,tn=tn,fp=fp,reference_pos=tp+fn,reference_neg=tn+fp,index_positive=tp+fp,
                sensitivity_pct=float(100*sens),specificity_pct=float(100*tpv),
                ppv_pct=float(F(100*tp,tp+fp)),npv_pct=float(F(100*tn,tn+fn)),
                lr_plus=float(sens/(1-tpv)) if tpv<1 else None,lr_minus=float((1-sens)/tpv) if tpv>0 else None,
                auc_if_only_a_binary_flag=float((sens+tpv)/2))
def matrices(n,pct_s,pct_t,fixed=None):
    out=[]
    for m in ([fixed] if fixed else range(1,n)):
      for p in matches(pct_s,m):
        for t in matches(pct_t,n-m):
          if not (p+n-m-t and t+m-p): continue
          out.append(val(p,m-p,t,n-m-t))
    return out
def binomial_cdf(k,n,p):
    return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1))
def cp(k,n):
    def root(j,target):
        lo=0.; hi=1.
        for _ in range(65):
            m=(lo+hi)/2
            if binomial_cdf(j,n,m)>target: lo=m
            else: hi=m
        return (lo+hi)/2
    return [0. if k==0 else 100*root(k-1,.975),100. if k==n else 100*root(k,.025)]
def wald2(a,n,b,m):
    z=math.log(a*(m-b)/((n-a)*b)); s=math.sqrt(1/a+1/(n-a)+1/b+1/(m-b))
    return dict(or_value=math.exp(z),ci=[math.exp(z-1.95996398454*s),math.exp(z+1.95996398454*s)],
                p_wald=math.erfc(abs(z)/s/math.sqrt(2)))
def pearson2(a,n,b,m):
    prop=(a+b)/(n+m)
    z=(a/n-b/m)/math.sqrt(prop*(1-prop)*(1/n+1/m))
    return math.erfc(abs(z)/math.sqrt(2))
def fsr(a,n,b,m):
    t=a+b
    aa={k:math.comb(n,k)*math.comb(m,t-k) for k in range(max(0,t-m),min(n,t)+1)}
    return float(F(sum(v for v in aa.values() if v<=aa[a]),sum(aa.values())))
def tier_auc(t,f):
    num=sum(t[i]*f[j]*(2 if i>j else 1 if i==j else 0) for i in range(3) for j in range(3))
    return F(num,2*sum(t)*sum(f))
def tri_sanity(a,b):
    # Under both printed points interpreted as the same HIGH-only cutoff, A and B unlock every high cell.
    assert a["index_positive"]==b["index_positive"]
    high=[a["tp"],b["tp"]-a["tp"],b["fp"]]
    totals=[a["reference_pos"],b["reference_pos"]-a["reference_pos"],b["reference_neg"]]
    left=[x-y for x,y in zip(totals,high)]
    ret={"same_cutoff_high_cells":high,"reference_class_totals":totals,"acceptable_both_ordinal_auc":[]}
    br=D["china2025"]; lim=[bins(br[z]["auc"]) for z in ("roc_a","roc_b")]
    for inc in itertools.product(*(range(t+1) for t in left)):
      low=[a-b for a,b in zip(left,inc)]
      s=[list(t) for t in zip(low,inc,high)]
      a1=tier_auc(s[0],[x+y for x,y in zip(s[1],s[2])])
      b1=tier_auc([x+y for x,y in zip(s[0],s[1])],s[2])
      if all(x<=r<y for r,(x,y) in zip([a1,b1],lim)): ret["acceptable_both_ordinal_auc"].append([s,float(a1),float(b1)])
    return ret
def china():
    q=D["china2025"]; lo,hi=q["ct_low"],q["ct_mid_high"]
    assert lo["sah"]==lo["flp"]==0 and lo["n"]+hi["n"]==q["all_ct"]
    hy=hi["sah"]+hi["flp"]-hi["n"]
    grades={"low":lo["n"],"medium":hi["n"]-hy,"high":hy}
    assert q["swi_subset"]==q["swi_probable"]+q["swi_possible_or_no"]
    z=[]
    for k in ["roc_a","roc_b"]:
        d=q[k]; fix=q["swi_probable"] if k=="roc_a" else None
        sol=matrices(q["swi_subset"],d["sensitivity"],d["specificity"],fixed=fix)
        assert len(sol)==1,sol
        s=sol[0]; s["threshold"]=d["threshold"]; s["se_exact_ci"]=cp(s["tp"],s["reference_pos"]); s["sp_exact_ci"]=cp(s["tn"],s["reference_neg"])
        z.append(s)
    out={"full_ct_grades":grades,"full_midgrade_sah_only":hi["sah"]-hy,
         "full_midgrade_flp_only":hi["flp"]-hy,
         "subset_both_reported_points":z,
         "high_subset_excess":z[0]["index_positive"]-hy,
         "max_sens_pct_if_4_fp_same_index_rule_and_members":float(F(100*(hy-z[0]["fp"]),z[0]["reference_pos"])),
         "trinary_cutoff_diagnostic":tri_sanity(*z)}
    paths={}
    for g,rr in q["followup_90d_score_0_to_6_percent"].items():
      ss=[]
      for n in range(1,grades[g]+1):
        for counts in itertools.product(*(matches(p,n) for p in rr)):
          if sum(counts)==n: ss.append(dict(n=n,cells=list(counts),unfavorable=sum(counts[4:])))
      assert len(ss)==1,ss
      paths[g]=ss[0]
    h,m,l=[(paths[k]["unfavorable"],paths[k]["n"]) for k in ["high","medium","low"]]
    out["followup90d"]=dict(groups=paths,high_printed_47_26_possible_at_any_n_le_21=[(k,n) for n in range(1,grades["high"]+1) for k in matches("47.26",n)],
        high_vs_low_fisher=fsr(*h,*l),high_vs_medium_fisher=fsr(*h,*m),high_vs_low_or=wald2(*h,*l),
        high_vs_other_groups_or=wald2(*h,m[0]+l[0],m[1]+l[1]))
    r=q["table1_hypertension_nonprobable"]
    out["hypertension_cell"]=dict(recalculated_pct=float(F(100*r["count"],r["n"])),
        admissible_effective_n_at_most_printed=[n for n in range(r["count"],r["n"]+1) if r["count"] in matches(r["published"],n)],
        pearson_from_counts=pearson2(r["count"],r["n"],r["other_count"],r["other_n"]))
    return out
def boston():
    z=D["boston2022"]; out={}
    for k,n in [("printed_derived_probable_v2",159),("printed_autopsy_v1_probable",150),("printed_autopsy_v2_probable",150),
         ("printed_autopsy_v2_possible_or_probable",150),("printed_autopsy_ich_v2_probable",75),("printed_autopsy_non_ich_v2_probable",75)]:
        fixed=z["printed_derived_positive_denominator"] if n==159 else 110 if n==150 else None
        sols=matrices(n,*z[k],fixed=fixed)
        assert len(sols)==1,(k,sols)
        a=sols[0]
        a["se_exact_ci"]=cp(a["tp"],a["reference_pos"])
        a["sp_exact_ci"]=cp(a["tn"],a["reference_neg"])
        out[k]=a
    t="printed_autopsy_v2_probable"
    assert all(out["printed_autopsy_ich_v2_probable"][x]+out["printed_autopsy_non_ich_v2_probable"][x]==out[t][x] for x in ("tp","tn","fp","fn"))
    return out
def main():
    x=dict(china2025=china(),boston2022=boston())
    txt=json.dumps(x,ensure_ascii=False,indent=2)+"\n"
    if "--check" in sys.argv:
        assert (HERE/"results.json").read_text()==txt
        print("OK: diagnostic matrices, subset bound, original follow-up and pathological-reference intervals")
    else: print(txt,end="")
if __name__=="__main__": main()
