#!/usr/bin/env python3
"""Independent arithmetic for PSP ordinal study flow, operating points and ocular tables."""
import itertools, json, math, sys
from fractions import Fraction as Q
from pathlib import Path
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/"inputs.json").read_text())
def halfbits(x):
    d=len(x.split('.')[-1]) if '.' in x else 0
    q=Q(x); h=Q(1,2*10**d)
    return q-h,q+h
def pctnum(k,n): return Q(100*k,n)
def sround(r,places=1):
    z=r*10**places+Q(1,2)
    return f"{(z.numerator//z.denominator)/10**places:.{places}f}"
def possibles(s,n): 
    a,b=halfbits(s)
    return [k for k in range(n+1) if a<=pctnum(k,n)<b]
def p2(a,n,b,m):
    # Choose the conditional Fisher outcomes by probability ordering.
    t=a+b
    coef={i: math.comb(n,i)*math.comb(m,t-i) for i in range(max(0,t-m),min(n,t)+1)}
    p=Q(sum(v for v in coef.values() if v<=coef[a]),sum(coef.values()))
    prop=Q(t,n+m)
    v=prop*(1-prop)*(Q(1,n)+Q(1,m))
    diff=abs(Q(a,n)-Q(b,m))
    cc=max(Q(0),diff-(Q(1,n)+Q(1,m))/2)
    return dict(fisher_two_sided=float(p),pearson=math.erfc(float(diff)/math.sqrt(2*float(v))),
                pearson_yates=math.erfc(float(cc)/math.sqrt(2*float(v))))
def interval_overlap(a,b): return max(a[0],b[0])<=min(a[1],b[1])
def pooled(rows, ns, pop_sd=False):
    N=sum(ns)
    rec={}
    for title,raw in rows.items():
      un, rr=raw[0],raw[1:]; means,sd=zip(*rr)
      m=[halfbits(x) for x in means]; s=[halfbits(x) for x in sd]
      lo,hi=[sum(n*bb[k] for n,bb in zip(ns,m))/N for k in (0,1)]
      a,b=[sum((n-1+int(pop_sd))*bb[k]**2 for n,bb in zip(ns,s)) for k in (0,1)]
      for i,j in itertools.combinations(range(len(ns)),2):
        c,d=m[i][0]-m[j][1],m[i][1]-m[j][0]
        t0=Q(0) if c<=0<=d else min(c*c,d*d)
        t1=max(c*c,d*d)
        a+=Q(ns[i]*ns[j],N)*t0; b+=Q(ns[i]*ns[j],N)*t1
      sdl,sdh=math.sqrt(float(a/(N-1+int(pop_sd)))),math.sqrt(float(b/(N-1+int(pop_sd))))
      rec[title]=dict(published=un,weighted_point_from_printed_labels=float(sum(n*Q(v) for n,v in zip(ns,means))/N),
                conservative_mean_intervals=[float(lo),float(hi)],sample_sd_intervals=[sdl,sdh],
                mean_possible_if_complete=interval_overlap((lo,hi),halfbits(un[0])),
                sample_sd_possible_if_complete=interval_overlap((sdl,sdh),[float(q) for q in halfbits(un[1])]),
                exact_moment_duplicates_with_groups=[i+1 for i,x in enumerate(rr) if x==un])
    return rec
def bound_tail(n,dist,sd,sd_df):
    # If k scores on opposite side from the sample mean, then SS >= kn/(n-k) * dist^2.
    ss=sd_df*sd**2
    rat=n*ss/(ss+n*dist**2)
    return [float(rat),rat.numerator//rat.denominator]
def figure():
    w=D["wen"]; p=w["plot_coordinates"]; lx,rx,by,ty=p["x0_x1_y0_y1"]
    res={}
    for title in ("MTPR","3rdV"):
      q=p[title]; x,y=q["pixel"]; tol=q["axis_tolerance_pixels"]
      pfp,ptp=Q(x-lx,rx-lx),Q(by-y,by-ty); n1,n0=w["table4_n"]
      f=[k for k in range(n0+1) if abs(Q(k,n0)-pfp)<=Q(tol,rx-lx)]
      t=[k for k in range(n1+1) if abs(Q(k,n1)-ptp)<=Q(tol,by-ty)]
      assert len(f)==len(t)==1
      fp,tp=f[0],t[0]; tn=n0-fp
      res[title]={"fp":fp,"tp":tp,"tn":tn,"fn":n1-tp,"sensitivity_pct":float(pctnum(tp,n1)),"specificity_pct":float(pctnum(tn,n0))}
    a,b=w["table4_rows"]["Third ventricle width (mm)"]["moments"]
    mpa_min=halfbits(a[0])[0]; mpb_max=halfbits(b[0])[1]
    sdap, sdbp=halfbits(a[1])[1],halfbits(b[1])[1]
    c=halfbits(p["3rdV"]["text_cutoff"])
    n1,n0=w["table4_n"]
    res["third_ventricle_as_printed_mm_low_tail_psp"]=[bound_tail(n1,mpa_min-c[1],sdap,v) for v in (n1-1,n1)]
    res["third_ventricle_even_if_rescaled_to_cm_upper_tail_pd"]=[bound_tail(n0,10*c[0]-mpb_max,sdbp,v) for v in (n0-1,n0)]
    return res
def anova(m,s,n):
    N=sum(n); mu=sum(v*k for v,k in zip(m,n))/N
    return (sum(k*(v-mu)**2 for k,v in zip(n,m))/(len(n)-1))/(sum((k-1)*sd**2 for sd,k in zip(s,n))/(N-len(n)))
def pumch():
    d=D["pumch"]; n=d["n"]; negative=sum(n[1:])
    definite=[]; an=[]
    for control in range(1,negative+1):
      cs=[possibles(x,control) for x in d["specificity_pct"]]
      if all(cs): definite.append([control,cs])
    for m,s,p in d["omnibus_f"]:
      score=anova(list(map(Q,m)),list(map(Q,s)),n)
      mm=tuple(halfbits(x) for x in m); ss=tuple(halfbits(x) for x in s); ways=[]
      # SSB is monotonic along each coordinate on these boxes, since the side of its group mean to the pooled mean is fixed.
      for i,a in enumerate(mm):
        other=[j for j in range(len(n)) if j!=i]; nc=sum(n[j] for j in other)
        b=[sum(n[j]*mm[j][t] for j in other)/nc for t in (0,1)]
        assert b[0]>=a[1] or a[0]>=b[1]
      for cells in itertools.product(*mm,*ss): ways.append(anova(cells[:3],cells[3:],n))
      an.append(dict(published=p,computed_point=float(score),reachable_rounded_range=[float(min(ways)),float(max(ways))],
         within_rounding=interval_overlap((min(ways),max(ways)),halfbits(p))))
    return dict(admissible_shared_control_n=definite,positive_counts=[possibles(p,n[0]) for p in d["sensitivity_pct"]],original_group_anova_control=an)
def ling():
    d=D["ling"]
    res={}
    for k,((a,na),(b,nb),p) in d["outcomes"].items():
        res[k]=dict(first_pct=float(pctnum(a,na)),second_pct=float(pctnum(b,nb)),published_p=p,**p2(a,na,b,nb))
    z=[i for i in range(14,d["n"][1]+1) if 14 in possibles(d["vertical_abnormal_table_pd_label"][1],i)]
    return dict(outcomes=res,sole_possible_n_for_14_as_50_0=z,
       child_24_exceeds_table_any_abnormal_count=24>14,
       head_shake_pd_subtypes_sum=sum(d["head_shake_pd_types_text"]),
       tested_VORS_PSP_positive_fraction=1.0,
       total_PSP_VORS_outcome_missing=d["n"][0]-7,
       group_positive_fraction_if_unobserved_unknown_bounded=[7/d["n"][0],1.0])
def ali():
    d=D["ali2019"]
    n,m=d["n_positive"],d["n_negative"]
    a,b=d["mds_probable_possible_suggestive_tp"],d["mds_probable_possible_suggestive_fp"]
    return dict(overall_sens_numerators=[possibles(a,n) for a in d["published_pct"][:2]],
                probable_only_spec_numerators=[possibles(a,m) for a in d["published_pct"][2:]],
                mds_probable_only=[sround(pctnum(a[0],n)),sround(pctnum(m-b[0],m))],
                mds_at_least_suggestive=[sround(pctnum(sum(a),n)),sround(pctnum(m-sum(b),m))])

def missingness():
    w=D["wen"]; maxima=w["table3_n"][1:]; ret={}
    for label in ("Pons area (mm2)","Midbrain area (mm2)"):
        z=w["table3_rows"][label]
        reported=Q(z[0][0]); vals=[Q(x[0]) for x in z[1:]]
        configs=[]
        for ns in itertools.product(*(range(2,k+1) for k in maxima)):
          mu=sum(s*n for s,n in zip(vals,ns))/sum(ns)
          if abs(mu-reported)>Q(1,100): continue
          a,b=[pooled({label:z},ns,pop)[label] for pop in (False,True)]
          configs.append(dict(n=list(ns),total=sum(ns),sample_sd_overlap=a["sample_sd_possible_if_complete"],
                population_sd_overlap=b["sample_sd_possible_if_complete"],sample_sd_interval=a["sample_sd_intervals"],
                population_sd_interval=b["sample_sd_intervals"]))
        ret[label]=dict(mean_possible_configurations=len(configs),largest_total_if_matching_mean=max(c["total"] for c in configs),
            sample_sd_joint=[c for c in configs if c["sample_sd_overlap"]],population_sd_joint=[c for c in configs if c["population_sd_overlap"]],
            configurations_matching_mean_only=configs)
    return ret

def main():
    w=D["wen"]
    p=pooled(w["table3_rows"],w["table3_n"][1:])
    result=dict(xiangya_figure3=figure(),xiangya_table3_complete_data_moment_checks=p,xiangya_area_missingness_sensitivity=missingness(),
                ling2025=ling(),pumch2018=pumch(),independent_ali_pathology=ali())
    out=json.dumps(result,indent=2,ensure_ascii=False)+"\n"
    if "--check" in sys.argv:
        assert (HERE/"results.json").read_text()==out
        print("OK: ROC grid, tail bounds, aggregate moments, eye-movement rows, denominator inversion and controls")
    else: print(out,end="")
if __name__=="__main__": main()
