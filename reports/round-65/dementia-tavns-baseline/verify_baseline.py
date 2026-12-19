#!/usr/bin/env python3
"""对 Xu 2026 表2的基线向量复算，含 P1 健康对照独立正对照。"""
import argparse
import json
import math
from itertools import product
from pathlib import Path
from xml.etree import ElementTree as ET

p=argparse.ArgumentParser()
p.add_argument("--source-xml",type=Path)
args=p.parse_args()

def t_abs_p(t,df):
    u=abs(t)/math.sqrt(df+t*t)
    n=1000
    h=u/n
    f=lambda i:(1-(i*h)**2)**(df/2-1)
    total=f(0)+f(n)+math.fsum((4 if i%2 else 2)*f(i) for i in range(1,n))
    c=2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(math.pi)
    return 1-c*h*total/3

def welch(n1,n2,m1,s1,m2,s2):
    a=s1*s1/n1
    b=s2*s2/n2
    t=abs(m1-m2)/math.sqrt(a+b)
    df=(a+b)**2/(a*a/(n1-1)+b*b/(n2-1))
    return t,df,t_abs_p(t,df)

def stat(nums,n):
    # 每个量值的末位四舍五入给各个方向都最有利的0.005区间。
    z=[float(a) for a in nums]
    t,df,pair=welch(*n,*z)
    candidates=[welch(*n,*q)[2]/2 for q in product(*[[m-.005,m+.005] for m in z])]
    n1,n2=n
    lo1,lo2=z[1]-.005,z[3]-.005
    se_w=math.sqrt(lo1**2/n1+lo2**2/n2)
    se_p=math.sqrt(((n1-1)*lo1**2+(n2-1)*lo2**2)/(n1+n2-2)*(1/n1+1/n2))
    largest_t=(abs(z[0]-z[2])+.01)/min(se_w,se_p)
    return {"statistic":t,"Welch_df":df,"Welch_p_two_sided":pair,
            "Welch_p_one_sided_smaller":pair/2,"one_tail_corner_range":[min(candidates),max(candidates)],
            "universal_two_tail_floor_if_t_test":math.erfc(largest_t/math.sqrt(2))}

def fisher(a,b):
    n=sum(a)+sum(b); m=a[0]+b[0]; k=sum(a)
    h=lambda i:math.comb(m,i)*math.comb(n-m,k-i)
    return sum(h(i) for i in range(max(0,k+m-n),min(k,m)+1) if h(i)<=h(a[0]))/math.comb(n,k)

def pearson(a,b):
    rs=[sum(a),sum(b)];cs=[a[i]+b[i] for i in range(2)];n=sum(rs)
    q=0
    for i,A in enumerate([a,b]):
        for j,e in enumerate(cs):
            expect=rs[i]*e/n
            q+=(A[j]-expect)**2/expect
    return {"chi_square":q,"p_two_sided":math.erfc(math.sqrt(q/2))}

home=Path(__file__).resolve().parent
x=json.loads((home/"inputs.json").read_text())
a=x["active_n"];b=x["sham_n"];h=x["healthy_n"]
sex=x["sex"]
assert max(abs(i-.059) for i in [pearson([19,33],[11,17])["chi_square"]])<.0005
q1=[]
for name,rr in x["P1"].items():
    v=stat(rr[:4],[a,b]);p0=float(rr[-1])
    p_min,p_max=v["one_tail_corner_range"]
    v.update({"measure":name,"published_p":p0,
              "one_tail_compatible_at_both_print_precisions":max(p_min,p0-.0005)<=min(p_max,p0+.0005),
              "two_tail_impossible_under_displayed_means_SDs":v["universal_two_tail_floor_if_t_test"]>p0+.0005})
    q1.append(v)
assert len(q1)==12 and all(v["two_tail_impossible_under_displayed_means_SDs"] for v in q1)
def pooled(ns,ms,ss):
    n=sum(ns);m=sum(i*j for i,j in zip(ns,ms))/n
    s=math.sqrt(sum((i-1)*q*q+i*(j-m)**2 for i,j,q in zip(ns,ms,ss))/(n-1))
    return m,s
q2=[]
for name,t in x["P2_continuous"].items():
    z=list(map(float,x["P1"][name][:4]));m,s=pooled([a,b],[z[0],z[2]],[z[1],z[3]])
    mh,sh,p0=map(float,t)
    tt,df,pa=welch(a+b,h,m,s,mh,sh)
    dif=[]
    for aa,sa,bb,sb,cc,sc in product(*[(v-.005,v+.005) for v in [*z,mh,sh]]):
        ma,ss=pooled([a,b],[aa,bb],[sa,sb])
        dif.append(welch(a+b,h,ma,ss,cc,sc)[2]/2)
    lo,hi=min(dif),max(dif)
    q2.append({"measure":name,"pooled_mci_mean_sd":[m,s],"published_p":p0,
               "Welch_p_two_sided":pa,"Welch_p_one_sided_smaller":pa/2,
               "one_tail_corner_range":[lo,hi],
               "one_tail_compatible_at_both_print_precisions":max(lo,p0-.0005)<=min(hi,p0+.0005)})
p1s=pearson(sex["active"],sex["sham"])
p2s=pearson([sum(v) for v in zip(sex["active"],sex["sham"])],sex["healthy"])
p1s["fisher_p_two_sided"]=fisher(sex["active"],sex["sham"])
p2s["fisher_p_two_sided"]=fisher([sum(v) for v in zip(sex["active"],sex["sham"])],sex["healthy"])
assert round(p2s["chi_square"],3)==float(sex["as_printed_P2"])
# 贴附可选官方甲本比对，避免把这些字段从网页解析错位。
if args.source_xml:
    s=lambda e:" ".join("".join(e.itertext()).split())
    tree=ET.parse(args.source_xml)
    rows={s(r[0]):[s(q) for q in r] for r in tree.findall('.//table-wrap[@id="tab2"]//tr') if len(r)>1}
    for name,v in x["P1"].items():
        rr=rows[name]
        assert rr[1].split(" ± ")+rr[3].split(" ± ")+[rr[6]]==v
    for name,v in x["P2_continuous"].items():
        rr=rows[name]
        assert rr[5].split(" ± ")+[rr[7]]==v
    yy=rows["Sex(M/F)"]
    assert [yy[i] for i in (1,3,5,6,7)]==["12/17","7/16","11/17",sex["as_printed_P1"],sex["as_printed_P2"]]
out={"mci_arm_n":[a,b],"healthy_n":h,"P1_continuous":q1,"P2_continuous":q2,
     "P1_sex_separate_check":{**p1s,"printed_column_P1":sex["as_printed_P1"]},
     "P2_sex":{**p2s,"printed_column_P2":sex["as_printed_P2"]}}
print(json.dumps(out,ensure_ascii=False,indent=2))
