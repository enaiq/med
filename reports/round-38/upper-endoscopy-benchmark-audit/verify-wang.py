import argparse, hashlib, json, math, statistics as st, subprocess, unicodedata
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from urllib.request import Request, urlopen
import fitz

ORIGINAL="https://zhxhnjzz.ijournals.cn/zhxhnjzz/article/pdf/NJ210020"
N_POS,N_NEG=38,62
GRADES=("senior","middle","junior_A","junior_B")
K3=(702,758,620,605)

def rnd(x,d):
    v=F(x)*10**d
    return (2*v.numerator+v.denominator)//(2*v.denominator)

def exact(b,c):
    n=b+c
    return min(F(1),F(2*sum(math.comb(n,j) for j in range(min(b,c)+1)),2**n))
def mcn(b,c):
    return max(abs(b-c)-1,0)**2/(b+c) if b+c else 0
def print_tests(b,c):
    return {"discordant_gain_loss":[b,c],"chi2_corrected":float(mcn(b,c)),"exact_p":float(exact(b,c))}

def chart(doc):
    p=doc[15]
    out={}
    for k,xl,xh,yt,yb,n in [
        ("accuracy",90,215,439.44,534.67,100),
        ("sensitivity",337,461,439.44,534.67,38),
        ("specificity",90,215,583.37,678.60,62),
    ]:
        rects=[x["rect"] for x in p.get_drawings()]
        axes=[x for x in rects if x.width<.1 and abs(x.x0-xl)<1 and abs(x.y0-yt)<.08 and abs(x.y1-yb)<.08]
        assert len(axes)==1
        ax=axes[0]
        raw=sorted([x for x in rects
             if 9.5<x.width<10.5 and xl+4<x.x0<xh and abs(x.y1-yb)<.08 and x.height>50],key=lambda x:x.x0)
        assert len(raw)==8
        ys=[n*x.height/ax.height for x in raw]
        counts=list(map(round,ys)); residual=max(abs(a-b) for a,b in zip(ys,counts))
        assert residual<.27,(k,ys)
        out[k]={"counts":counts,"maximum_bar_rounding_residual_in_counts":residual}
    assert [a+b for a,b in zip(out["sensitivity"]["counts"],out["specificity"]["counts"])]==out["accuracy"]["counts"]
    return out

def kappa(s0,s1,disc):
    pe=F(s0*s1+(100-s0)*(100-s1),10000)
    return (F(100-disc,100)-pe)/(1-pe)

def moments(ms):
    return [[round(float(100*st.mean(v)),2),round(100*st.pstdev(v),2)] for v in ms]

def perm(weights):
    ways={0:1}
    for w in weights:
        new=Counter()
        for k,c in ways.items():
            new[k+abs(w)]+=c; new[k-abs(w)]+=c
        ways=new
    return F(sum(v for k,v in ways.items() if abs(k)>=abs(sum(weights))),2**len(weights))

def synth(tp,tn,all_d,pos_d,align):
    def block(N, m, Ds):
        rows=[]; offset=0
        for (a,b),d in zip(m,Ds,strict=True):
            gain=(d+b-a)//2; loss=d-gain
            if align: pos=list(range(gain)); neg=list(range(N-loss,N))
            else:
                pos=list(range(offset,offset+gain));offset+=gain
                neg=list(range(offset,offset+loss));offset+=loss
            assert set(pos).isdisjoint(neg)
            still=[i for i in range(N) if i not in pos and i not in neg]
            both=still[:a-loss]
            old=set(both+neg); new=set(both+pos)
            assert len(old)==a and len(new)==b and len(old^new)==d
            rows.append([int(i in new)-int(i in old) for i in range(N)])
        return [sum(q) for q in zip(*rows,strict=True)]
    pos=block(N_POS,tp,pos_d); neg=block(N_NEG,tn,[a-b for a,b in zip(all_d,pos_d)])
    active=[x for x in pos+neg if x]
    active_pos=[x for x in pos if x]
    return {"case_net_change_histogram":dict(sorted(Counter(pos+neg).items())),
            "case_net_change_sum":sum(active),"case_accuracy_sign_flip_exact_p":float(perm(active)),
            "cancer_case_net_change_histogram":dict(sorted(Counter(pos).items())),
            "cancer_case_sensitivity_sign_flip_exact_p":float(perm(active_pos))}

def main(source):
    doc=fitz.open(stream=source,filetype="pdf")
    g=chart(doc)
    tx=subprocess.check_output(["pdftotext","-f","15","-l","16","-raw","-","-"],input=source).decode()
    txt="".join(unicodedata.normalize("NFKC",tx).replace("􀆰",".").split())
    for pattern in ("91.62%(1410/1539)", "91.93%(444/483)", "91.48%(966/1056)",
                    "χ2=1.350,P=0.302", "χ2=1.953,P=","χ2=9.896,P=0.002",
                    "χ2=7.579,P=0.004","χ2=5.818,P=","χ2=4.000,P=0.039",
                    "0.180)", "0.012)", "Kappa=0.702","Kappa=0.758","Kappa=0.620","Kappa=0.605"):
        assert pattern in txt,pattern
    raw=g["sensitivity"]["counts"]; tp=list(zip(raw[::2],raw[1::2]))
    raw=g["specificity"]["counts"]; tn=list(zip(raw[::2],raw[1::2]))
    group=[]
    for j in [0,1]:
        l=[(F(t[j]+n[j],100),F(t[j],38),F(n[j],62),F(t[j],t[j]+62-n[j]),F(n[j],n[j]+38-t[j])) for t,n in zip(tp,tn)]
        group.append(moments(list(zip(*l))))
    assert group==[[[81.0,4.3],[71.05,9.67],[87.1,10.88],[80.38,11.69],[83.49,3.33]],
                   [[86.5,2.06],[84.87,11.07],[87.5,4.47],[81.21,3.87],[91.07,5.85]]],group
    Ds=[]; details=[]
    for i,(t,n,k) in enumerate(zip(tp,tn,K3)):
        s=[t[j]+62-n[j] for j in (0,1)]
        d=[x for x in range(abs(s[0]-s[1]),min(sum(s),200-sum(s))+1,2) if rnd(kappa(*s,x),3)==k]
        assert len(d)==1
        e=d[0];Ds.append(e);delta=t[1]+n[1]-t[0]-n[0]
        b=(e+delta)//2;c=e-b
        details.append({"reader":GRADES[i],"correct_cancer":t,"correct_other":n,"positive_calls":s,
                        "reconstructed_kappa":float(kappa(*s,e)),**print_tests(b,c)})
    t_opts=[]
    for t,n,d in zip(tp,tn,Ds):
        t0,t1=t; n0,n1=n
        t_opts.append([dt for dt in range(abs(t1-t0),min(t0+t1,76-t0-t1)+1,2)
                       if abs(n1-n0)<=d-dt<=min(n0+n1,124-n0-n1) and (d-dt-abs(n1-n0))%2==0])
    lower=[]
    for dd in product(*t_opts):
        t_b=[(d+b-a)//2 for d,(a,b) in zip(dd,tp)]
        t_c=[d-b for d,b in zip(dd,t_b)]
        n_b=[(d-e+b-a)//2 for d,e,(a,b) in zip(Ds,dd,tn)]
        n_c=[d-e-b for d,e,b in zip(Ds,dd,n_b)]
        # Use independently reported per-reader McNemar tests as constraints.
        if rnd(mcn(n_b[2],n_c[2]),3)!=5818 or rnd(exact(n_b[2],n_c[2]),3)!=12: continue
        if rnd(mcn(t_b[1],t_c[1]),3)!=4000 or rnd(exact(t_b[1],t_c[1]),3)!=39: continue
        bb,cc=F(sum(t_b),4),F(sum(t_c),4)
        if rnd(mcn(bb,cc),3)==1953 and rnd(exact(rnd(bb,0),rnd(cc,0)),3)==180:
            lower.append([dd,list(zip(t_b,t_c)),list(zip(n_b,n_c))])
    assert len(lower)==3, lower
    assert [rnd(details[2]["chi2_corrected"],3),rnd(details[2]["exact_p"],3)]==[7579,4]
    ac=[sum(x["discordant_gain_loss"][j] for x in details) for j in (0,1)]
    se=[sum(z[j] for z in lower[0][1]) for j in (0,1)]
    group_st=[]
    for iss,(b,c) in zip(("accuracy","sensitivity"),(ac,se)):
        qb,qc=F(b,4),F(c,4)
        rb,rc=rnd(qb,0),rnd(qc,0)
        group_st.append({"metric":iss,"four_reader_paired_gain_loss":[b,c],
                         "per_reader_average_gain_loss":[float(qb),float(qc)],
                         "continuous_corrected_stat_on_fractional_cells":float(mcn(qb,qc)),
                         "exact_mcnemar_on_rounded_average_cells":float(exact(rb,rc)),
                         "pooled_read_exact_p_if_artificially_independent":float(exact(b,c))})
    assert [rnd(z["continuous_corrected_stat_on_fractional_cells"],3) for z in group_st]==[1350,1953]
    assert [rnd(z["exact_mcnemar_on_rounded_average_cells"],3) for z in group_st]==[302,180]
    a,b,c,d=37,1,27,11
    chis=F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))
    pchi=math.erfc(math.sqrt(float(chis)/2))
    assert rnd(chis,3)==9896 and rnd(pchi,3)==2
    paired_bands=[]
    for t in tp:
        u=37-t[0]
        paired_bands.append([float(exact(u,0)),float(exact(u+1,1))])
    scenario=[synth(tp,tn,Ds,lower[1][0],align) for align in (False,True)]
    return {"source":{"bytes":len(source),"sha256":hashlib.sha256(source).hexdigest()},
            "figure2_p786_vector":g,"paper_static_image_metrics_percent":[100*1410/1539,100*444/483,100*966/1056],
            "paper_table1_physicians_population_sd_confirmed":group,"reader_contingencies":details,
            "conditional_sensitivity_pairs_matching_printed_group_recipe":lower,
            "group_printed_statistic_reproduction":group_st,
            "ai_vs_mean_reader_sensitivity_independent_pearson":{"table":[[a,b],[c,d]],"statistic":float(chis),"p":pchi},
            "ai_vs_individual_reader_sensitivity_exact_pairwise_p_possible_endpoints":paired_bands,
            "two_feasible_shared_case_layouts_with_same_margins":scenario}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source-dir",type=Path);a=p.parse_args()
    b=(a.source_dir/"wang.pdf").read_bytes() if a.source_dir else urlopen(Request(ORIGINAL,headers={"User-Agent":"Mozilla/5.0"}),timeout=90).read()
    print(json.dumps(main(b),ensure_ascii=False,indent=2,sort_keys=True))
