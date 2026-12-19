#!/usr/bin/env python3
"""Audit the literal JAMA eTable39: paired sequence summary vs claimed tail choice."""
from pathlib import Path
import argparse,json,math,re,subprocess

p=argparse.ArgumentParser()
p.add_argument("--pdf",type=Path)
args=p.parse_args()

def pdf_cells(text):
    b=text[text.rindex("eTable 39. Results for behavioral outcomes obtained"):
           text.index("         fMRI memory task results")]
    lines=b.splitlines()
    started=re.compile(r"^(.*?)\s*(Difference in absolute\s+changes|Sum of absolute changes)\s+V-S\s+([-.\d]+)\s+([.\d]+)\s*$")
    sd=re.compile(r"\(n = 30\)\s+\(([.\d]+)\)")
    stat2=re.compile(r"\bS-V\s+([-.\d]+)\s*$")
    out=[]
    name=""
    for i,l in enumerate(lines):
        m=started.match(l)
        if not m: continue
        title,typ,v,pv=m.groups()
        if title.strip():
            name=title.strip()
            if name=="LB":
                name+=" "+lines[i+1].split()[0]
        sv=next(j for j in range(i+1,min(i+9,len(lines))) if stat2.search(lines[j]))
        assert sv>i and sd.search(lines[sv+1])
        va=sd.search(lines[i+1])
        sa=sd.search(lines[sv+1])
        assert va and sa
        out.append({"measure":name,"contrast":"cycle_difference" if typ.startswith("Difference") else "cycle_sum",
                    "V_S":[v,va[1]],"S_V":[stat2.search(lines[sv])[1],sa[1]],"p":pv})
    return out

def st_tprob(t,df):
    u=t/math.sqrt(df+t*t)
    n=1024
    h=u/n
    f=lambda i:(1-(i*h)**2)**(df/2-1)
    tot=f(0)+f(n)+sum((2 if i%2==0 else 4)*f(i) for i in range(1,n))
    factor=2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(math.pi)
    return 1-factor*h*tot/3

def limits(v):
    f=float(v)
    gap=.5*10**(-len(v.split(".")[-1]))
    return f-gap,f+gap

def comp(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def fit(q):
    aa,sa,bb,sb=map(limits,q["V_S"]+q["S_V"])
    signed=(aa[0]-bb[1],aa[1]-bb[0])
    min_effect=min(abs(t) for t in signed) if signed[0]*signed[1]>0 else 0
    max_effect=max(abs(t) for t in signed)
    se1=math.sqrt((sa[0]**2+sb[0]**2)/30)
    se2=math.sqrt((sa[1]**2+sb[1]**2)/30)
    t1=min_effect/se2
    t2=max_effect/se1
    # For these two equal sample sizes t is shared by pooled and Welch.
    # To over-admit tails allow any df in [29,58].
    tails=(st_tprob(t2,58),st_tprob(t1,29))
    left=(tails[0]/2,tails[1]/2)
    right=(1-tails[1]/2,1-tails[0]/2)
    pr=limits(q["p"])
    m1,s1=map(float,q["V_S"])
    m2,s2=map(float,q["S_V"])
    center=abs(m1-m2)/math.sqrt((s1*s1+s2*s2)/30)
    df=58
    return {**q,"two_tail_center_at_df58":st_tprob(center,df),
            "two_tail_envelope":tails,"reduced_tail_envelope":left,"other_tail_envelope":right,
            "two_tail_compatible":comp(tails,pr),
            "at_least_one_tail_compatible":comp(left,pr) or comp(right,pr)}

if __name__=="__main__":
    home=Path(__file__).resolve().parent
    orig=json.loads((home/"inputs.json").read_text())["rows"]
    if args.pdf:
        t=subprocess.check_output(["pdftotext","-layout",str(args.pdf),"-"]).decode()
        assert pdf_cells(t)==orig
    r=[fit(q) for q in orig]
    summary={}
    for g in ("cycle_difference","cycle_sum"):
        subset=[q for q in r if q["contrast"]==g]
        summary[g]={"rows":len(subset),"two_tail_compatible":sum(q["two_tail_compatible"] for q in subset),
                    "no_one_tail_compatible":sum(not q["at_least_one_tail_compatible"] for q in subset),
                    "incompatible_with_two_tail":[q["measure"] for q in subset if not q["two_tail_compatible"]],
                    "one_tail_compatible":[q["measure"] for q in subset if q["at_least_one_tail_compatible"]]}
    print(json.dumps({"n_by_randomization_sequence":[30,30],"summary":summary,"rows":r},ensure_ascii=False,indent=2))
