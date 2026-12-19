#!/usr/bin/env python3
"""Reproduce integer moment constraints and medication transition checks with stdlib."""
import itertools, json, sys
from fractions import Fraction as F
from math import ceil, comb, sqrt
from pathlib import Path
HERE = Path(__file__).resolve().parent
D = json.loads((HERE / "inputs.json").read_text())
def rnd(lo, x, hi):
    return lo <= x < hi
def bin_bounds(s, truncate=False):
    m = F(s)
    u = F(1, 10 ** len(str(s).split('.')[-1]))
    return (m, m+u) if truncate else (m-u/2, m+u/2)
def rounded_percent(k,n,digits=1):
    fac=10**digits
    x=F(100*k*fac,n)+F(1,2)
    return f"{(x.numerator//x.denominator)/fac:.{digits}f}"
def candidates_for_pct(target,n):
    a,b = bin_bounds(target)
    return [k for k in range(n+1) if rnd(a,F(k*100,n),b)]
def moments(n, mu, sd, truncate=False, pop=False):
    ml,mh=bin_bounds(mu,truncate)
    sl,sh=bin_bounds(sd,truncate)
    den=n if pop else n-1
    out={}
    for s in range(ceil(ml*n),ceil(mh*n)):
        qlo, qhi=F(s*s,n)+den*sl**2,F(s*s,n)+den*sh**2
        out[s]=[q for q in range(ceil(qlo),ceil(qhi)) if (q-s)%2==0]
    return out
def shen_case(n,n_total,truncate,pop):
    d=D["shen"]
    t=moments(n_total,*d["overall"],truncate,pop)
    m=[{k:moments(k,*g,truncate,pop) for k in range(2,n-3)} for g in d["groups"]]
    sols=[]; near_dist=None; nearest=[]; qcount=0; first=None
    for a in range(2,n-3):
      for b in range(2,n-a-1):
        c=n-a-b
        for x,y,z in itertools.product(m[0][a],m[1][b],m[2][c]):
          s=x+y+z
          row=([a,b,c],[x,y,z])
          dist=min(abs(s-u) for u in t)
          if near_dist is None or dist<near_dist: near_dist=dist; nearest=[]
          if dist==near_dist: nearest.append(row)
          if s not in t: continue
          sols.append(row)
          for q1,q2,q3 in itertools.product(m[0][a][x],m[1][b][y],m[2][c][z]):
            if q1+q2+q3 in t[s]:
                qcount+=1
                if first is None: first=dict(group_n=row[0],group_sum=row[1],group_sum_squares=[q1,q2,q3])
    return dict(n_groups=n,n_overall=n_total,rounding="truncate" if truncate else "nearest",sd_divisor="n" if pop else "n-1",
        allowed_overall_sums=list(t), available_mean_partitions=sols,
        closest_total_score_distance=near_dist, closest_mean_partitions=nearest,
        allowed_first_second_moment_configurations=qcount, first_moment_witness=first)
def support_witness(n,s,q,low=1,high=30):
    # Solve candidate four-point count designs exactly. Synthetic, no clinical records.
    for a,b,c,d in itertools.combinations(range(low,high+1),4):
      w=(b-a)*(c-a)*(c-b)
      for nd in range(n+1):
        nr,sr,qr=n-nd,s-d*nd,q-d*d*nd
        x=sr-a*nr; y=qr-a*a*nr
        dc=(b-a)*(y-(a+b)*x)
        db=(c-a)*((a+c)*x-y)
        if dc%w or db%w: continue
        nc,nb=dc//w,db//w
        na=nr-nc-nb
        if min(na,nb,nc)>=0:
          out={j:k for j,k in zip((a,b,c,d),(na,nb,nc,nd)) if k}
          assert sum(out.values())==n and sum(j*k for j,k in out.items())==s and sum(j*j*k for j,k in out.items())==q
          return out
    return None
def shen():
    d=D["shen"]
    tests=[shen_case(n,nt,tr,pop) for n,nt in [(170,170),(169,169),(168,168),(168,170),(169,170)] for tr,pop in itertools.product((False,True),repeat=2)]
    this=next(x for x in tests if x["n_groups"]==168 and x["n_overall"]==168 and x["rounding"]=="nearest" and x["sd_divisor"]=="n")
    w=this["first_moment_witness"]
    synthetic=[support_witness(n,s,q) for n,s,q in zip(w["group_n"],w["group_sum"],w["group_sum_squares"])]
    assert all(synthetic)
    groups_positive=[candidates_for_pct(p,n) for n,p in zip(d["counts"],d["positive_pct"])]
    assert groups_positive==[[168],[80]]
    item_pos=[candidates_for_pct(p,d["counts"][0]) for p in d["item_pct"]]
    # Fisher probability-ordering two-sided check, fixed marginals.
    n,m=d["counts"]; k,j=d["positive"]; totals=k+j
    vals=[comb(n,i)*comb(m,totals-i) for i in range(max(0,totals-m),min(n,totals)+1)]
    observed=comb(n,k)*comb(m,j)
    p=F(sum(v for v in vals if v<=observed),comb(n+m,totals))
    return dict(moment_tests=tests,synthetic_n168_population_sd_support=synthetic,
       diagnosed_count_witnesses=groups_positive,item_count_witnesses_n170=item_pos, prevalence_fisher_p=float(p))
def ou():
    d=D["ou"]; nn=d["visit_n"]; drugs=d["medications"]
    missing1=[]; missing2=[]; missing3=[]; s1s2=[]; intervals=[]
    for t,n in enumerate(nn):
      for i,nm in enumerate(drugs):
        k,p=d["s1"][t][i]; zp=rounded_percent(k,n)
        if zp!=p: missing1.append([t,nm,k,n,p,zp])
        cell=d["s2_counts"][t][i]
        s1s2.append([t,nm,k,sum(cell)])
        for g,ng in enumerate(d["s2_sex_n"][t]):
          pp=d["s2_pcts"][t][i][g]; zz=rounded_percent(cell[g],ng)
          if pp!=zz: missing2.append([t,nm,g,cell[g],ng,pp,zz])
    for t,n in enumerate(nn[1:]):
      cc, pp, sizes=d["s3_counts"][t],d["s3_pct"][t],d["s3_group_n"][t]
      assert sum(sizes)==n
      left_status=[sum(sizes[g] for g in (2,3)),sum(sizes[g] for g in (0,1))]
      right_status=[sum(sizes[g] for g in (1,3)),sum(sizes[g] for g in (0,2))]
      assert right_status==d["s2_sex_n"][t+1]
      data=[]
      for i,nm in enumerate(drugs):
        for g,ng in enumerate(sizes):
          assert sum(cc[g][i])==ng
          for h,k in enumerate(cc[g][i]):
            zp=rounded_percent(k,ng)
            if zp!=f"{pp[g][i][h]:.1f}": missing3.append([t,g+1,nm,["--","-+","+-","++"][h],k,ng,pp[g][i][h],zp])
        marg=lambda gs, hs:[sum(cc[g][i][h] for g in axis for h in hs) for axis in gs]
        f=marg(((2,3),(0,1)),(2,3)); e=marg(((1,3),(0,2)),(1,3))
        f2=d["s2_counts"][t][i]; e2=d["s2_counts"][t+1][i]
        loss=[d["s2_sex_n"][t][g]-left_status[g] for g in (0,1)]
        possible=[[max(0,f2[g]-loss[g]),min(f2[g],left_status[g])] for g in (0,1)]
        outside=[max(0,possible[g][0]-f[g],f[g]-possible[g][1]) for g in (0,1)]
        data.append(dict(drug=nm,start_s3=f,start_s2=f2,start_s2_bounds_after_attrition=possible,start_distance_to_bounds=outside,end_s3=e,end_s2=e2,end_difference=[e[g]-e2[g] for g in (0,1)]))
      minimal_fields=sum(abs(delta) for row in data for delta in row["end_difference"])
      minimal_patients=sum(max(abs(row["end_difference"][g]) for row in data) for g in (0,1))
      intervals.append(dict(end_visit=t+1,n=n,start_s3_status=left_status,end_s3_status=right_status,
         lost_by_start_status=[d["s2_sex_n"][t][g]-left_status[g] for g in (0,1)], medications=data,
         field_disagreements_at_least_if_same_visit_and_set=minimal_fields,
         patient_disagreements_at_least_if_same_visit_and_set=minimal_patients))
    assert all(z[2]==z[3] for z in s1s2)
    control={}
    for t,rc in zip([1,3],d["t1_total_row"]):
        a,b=bin_bounds(d["s1_nmss_mean"][0]); c,e=bin_bounds(d["s1_nmss_mean"][t])
        lb,ub=100*(1-b/c),100*(1-a/e)
        control[str(t)]=dict(model_bounds=[float(lb),float(ub)],reported_percent=rc,reported_inside=lb<F(rc)<ub)
    return dict(s1_percent_disagreements=missing1,s2_percent_disagreements=missing2,s3_percent_disagreements=missing3,
                s1_s2_count_agreements=s1s2,intervals=intervals,nmss_total_relative_change_rounding_check=control)
def mds():
    d=D["mds"]
    return dict(initial_english_domain_alpha_average=float(sum(map(F,d["original_alphas"]))/len(d["original_alphas"])),
        initial_english_psychosis_domain_alpha=d["original_alphas"][3],initial_english_nmf_alpha=d["original_nmf_alpha"],
        language_description_order=[d["garon_epub"],d["frontiers_epub"]])
def main():
    r={"shen":shen(),"ou":ou(),"mds":mds()}
    output=json.dumps(r,ensure_ascii=False,indent=2)+"\n"
    if "--check" in sys.argv:
        assert (HERE/"results.json").read_text()==output, "results.json differs"
        print("OK: moments, counts, rounding, transitions, source statistics")
    else:
        print(output,end="")
if __name__=="__main__": main()
