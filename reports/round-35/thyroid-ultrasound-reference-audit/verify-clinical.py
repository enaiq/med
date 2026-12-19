#!/usr/bin/env python3
"""External thyroid ultrasound audit. All clinical quantities are aggregate table values."""
import argparse,hashlib,itertools,json,math,re
from pathlib import Path
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException
from lxml import html
from scipy.stats import t,chi2,f,chi2_contingency,beta,norm,binomtest
PDF="https://chaosheng.cma-cmc.com.cn/CN/PDF/10.3877/cma.j.issn.1672-6448.2024.03.009"
HTML="https://chaosheng.cma-cmc.com.cn/EN/abstract/article/1672-6448/33400"
DOI="https://doi.org/10.3877/cma.j.issn.1672-6448.2024.03.009"
T2_CONT={
    "age":{"mean":[48.,44.8],"sd":[13.5,11.7],"printed_t":14.031,"printed_p":"<.001"},
    "max_diameter":{"mean":[22.1,24.7],"sd":[18.8,16.4],"printed_t":5.165,"printed_p":".023"},
}
T2_CAT={"female":[686,167,.154,.694],"solid":[439,114,1.191,.275],"hypoechoic":[384,98,.556,.456],
        "punctate_calcification":[285,63,.498,.480],"irregular":[171,38,.221,.639],
        "unclear_boundary":[244,42,5.388,.020],"taller_than_wide":[281,62,.510,.475],"malignant":[375,100,1.605,.205]}
COL=["sensitivity","specificity","ppv","npv","accuracy"]
PAPER={
    "AI":[[89.0,82.9,95.1],[88.1,82.0,94.2],[87.3,80.8,93.7],[89.7,84.0,95.5],[88.5,88.4,88.6]],
    "junior":[[82.0,74.5,89.5],[82.6,75.4,89.7],[81.2,73.6,88.8],[83.3,76.3,90.4],[82.3,82.2,82.4]],
    "senior":[[90.0,84.1,95.9],[96.3,92.8,99.9],[95.7,91.7,99.8],[91.3,86.2,96.5],[93.3,93.2,93.4]],
}
T3_STAT=dict(zip(COL,[[3.360,.186],[10.675,.005],[9.742,.008],[3.755,.153],[12.086,.002]]))
UNCORRZ=norm.ppf(.975)
def get(url):
    with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0","Accept":"*/*"}),timeout=35) as f:
        return url,f.url,f.read()
def sig(v):
    u,s,b=v
    out={"url":u,"resolved_url":s,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    if b.lstrip().startswith(b"<"):
        dom=html.fromstring(b)
        out["html_titles"]=dom.xpath("//title/text()")
    return out
def th(gm,gs,n,welch):
    a,b=n; s1,s2=gs; m1,m2=gm
    if welch:
        x=s1**2/a;y=s2**2/b
        se=math.sqrt(x+y);df=(x+y)**2/(x*x/(a-1)+y*y/(b-1))
    else:
        df=a+b-2
        se=math.sqrt(((a-1)*s1*s1+(b-1)*s2*s2)/df*(1/a+1/b))
    stat=(m1-m2)/se
    return stat,float(2*t.sf(abs(stat),df)),df
def con_summary(k,d,n):
    gm=d["mean"]; gs=d["sd"]
    ranges={}
    for key,w in [("welch",True),("pooled",False)]:
        t0,p0,df=th(gm,gs,n,w)
        c=[th(z[:2],z[2:],n,w) for z in itertools.product(*[(a-.05,a+.05) for a in gm+gs])]
        ranges[key]={"signed_t":t0,"p_two_sided":p0,"df":df,"abs_t_range_if_all_reported_values_rounded_to_tenths":
                     [min(abs(x[0]) for x in c),max(abs(x[0]) for x in c)],
                     "p_range_on_rounding_box_corners":[min(x[1] for x in c),max(x[1] for x in c)]}
    v=d["printed_t"]
    return {"transcription":d,"reconstruction":ranges,"if_printed_as_t_df1079":float(2*t.sf(v,sum(n)-2)),
            "if_printed_as_F1_df1079":float(f.sf(v,1,sum(n)-2)),"if_printed_as_chi_squared_df1":float(chi2.sf(v,1))}
def cis(a,n):
    p=a/n;s=math.sqrt(p*(1-p)/n)
    lo=float(beta.ppf(.025,a,n-a+1)) if a>0 else 0
    hi=float(beta.ppf(.975,a+1,n-a)) if a<n else 1
    z=UNCORRZ
    center=(p+z*z/(2*n))/(1+z*z/n)
    r=(z/(1+z*z/n))*math.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return dict(wald=[100*(p-z*s),100*(p+z*s)],wilson=[100*(center-r),100*(center+r)],exact=[100*lo,100*hi])
def metrics(tp,tn,P,N):
    return [(tp,P),(tn,N),(tp,tp+N-tn),(tn,tn+P-tp),(tp+tn,P+N)]
def approximately(s,t):return bool(abs(s-t)<.050000000001)
def match(rows,P,N):
    return [(tp,tn) for tp in range(P+1) for tn in range(N+1)
        if all(n>0 and approximately(100*k/n,r[0]) for (k,n),r in zip(metrics(tp,tn,P,N),rows))]
def mcn_bounds(n,a,b):
    vals=[]
    for yesboth in range(max(0,a+b-n),min(a,b)+1):
        x,y=a-yesboth,b-yesboth
        p=1. if x+y==0 else float(binomtest(x,x+y,.5).pvalue)
        vals.append((x+y,p))
    return {"discordant_total_range":[min(x[0] for x in vals),max(x[0] for x in vals)],
            "exact_two_sided_mcnemar_p_range":[min(x[1] for x in vals),max(x[1] for x in vals)]}
def table3():
    P=100;N=109
    counts={g:match(r,P,N) for g,r in PAPER.items()}
    assert all(len(t)==1 for t in counts.values())
    mm={g:metrics(r[0][0],r[0][1],P,N) for g,r in counts.items()}
    ci_tab={}
    for j,c in enumerate(COL):
        ci_tab[c]={}
        for g in mm:
            k,n=mm[g][j]
            v=cis(k,n);w=PAPER[g][j][1:]
            ci_tab[c][g]={"numerator":k,"denominator":n,"reported_percent_row":PAPER[g][j],
                         "binomial_95_CI_percent":v,"wald_matches_report_to_one_decimal":
                         [approximately(a,b) for a,b in zip(v["wald"],w)],
                         "reported_interval_width_percent":w[1]-w[0]}
        chisq,p,df,_=chi2_contingency([[m[j][0],m[j][1]-m[j][0]] for m in mm.values()],correction=False)
        ci_tab[c]["Pearson_independent_rows"]={"chi_square":float(chisq),"p":float(p),"df":int(df),
                                              "printed_stat_and_p":T3_STAT[c]}
    return {"counts_columns_true_positive_and_true_negative":counts,"metrics":ci_tab,
            "paired_exact_bounds_given_marginals":{
               g:{c:mcn_bounds(mm["AI"][j][1],mm["AI"][j][0],mm[g][j][0]) for j,c in [(0,"sensitivity"),(1,"specificity"),(4,"accuracy")]}
               for g in ("junior","senior")}}
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--pdf",type=Path,help="the original published thyroid PDF at the frozen digest")
    ap.add_argument("--offline",action="store_true",help="recalculate the manually transcribed tables without fetching evolving source websites")
    arg=ap.parse_args()
    src={}
    if not arg.offline:
        with ThreadPoolExecutor(max_workers=3) as pool:
            future={k:pool.submit(get,v) for k,v in {"html":HTML,"public_DOI_resolution":DOI}.items()}
            if not arg.pdf: future["pdf"]=pool.submit(get,PDF)
            for k,j in future.items():
                try: src[k]=sig(j.result())
                except (OSError,HTTPException) as err:src[k]={"error":str(err)}
    if arg.pdf:src["pdf"]=sig((PDF,PDF,arg.pdf.read_bytes()))
    n=[872,209]
    cat={}
    for g,(a,b,pc,pp) in T2_CAT.items():
        q,p,d,_=chi2_contingency([[a,n[0]-a],[b,n[1]-b]],correction=False)
        cat[g]={"counts":[a,b],"printed_chi2":pc,"printed_p":pp,"reconstructed_chi2":float(q),"p":float(p)}
    out={"source_snapshots":src,
         "table2":{"record_group_denominators":n,"continuous":{k:con_summary(k,d,n) for k,d in T2_CONT.items()},
                   "categorical_control":cat},
         "table3":table3(),
         "internal_image_table_arithmetic":{"validation_counts":{"TP":706,"FN":94,"TN":606,"FP":194,
                    "accuracy":(706+606)/1600},
                    "internal_test_counts":{"TP":724,"FN":76,"TN":700,"FP":100,"accuracy":(724+700)/1600},
                    "split_success_counts":{"validation":1580,"internal_test":1582,"external":205}}}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
if __name__=="__main__":main()
