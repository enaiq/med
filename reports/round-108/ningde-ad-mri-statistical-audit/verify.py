#!/usr/bin/env python3
"""Replay published aggregate values in three CJMRI papers, without patient records.
Default offline. --online or --source-dir verifies original bytes and ROC raster.
Requires scipy; for original-source mode additionally pdftotext, numpy and Pillow.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as R
import hashlib
import io
from itertools import product
import json
from math import sqrt
from pathlib import Path
import re
import subprocess
import urllib.request
from scipy.stats import chi2_contingency, f, kruskal

N = {"qiu":[15,29,24],"shi":[21,22,16],"xing":[15,23,22]}
# Each cell: mean, printed sample SD; final two entries: printed F, P.
T = {
 "qiu": {
   "age":([64.40,64.83,70.63],[6.68,10.57,8.53],"3.298","0.043"),
   "education":([5.60,6.69,1.79],[4.98,5.90,3.16],"6.910","0.002"),
   "weight":([62.53,64.79,56.33],[8.41,9.12,9.69],"5.749","0.005"),
 },
 "shi":{
   "age":([59.43,63.23,69.25],[7.17,1.79,2.12],"6.86","0.002"),
   "education":([6.19,4.64,2.81],[4.70,4.49,4.31],"2.54","0.088"),
   "mmse":([28.19,23.68,16.50],[1.72,2.31,4.73],"64.87","<0.001"),
 },
 "xing":{
   "age":([64.40,66.61,70.82],[6.68,12.00,8.65],"2.147","0.126"),
   "weight":([62.53,65.83,55.41],[8.41,9.06,9.53],"2.223","0.118"),
   "education":([5.60,6.83,1.95],[4.98,6.01,3.26],"5.882","0.005"),
   "mmse":([29.73,26.74,13.18],[0.59,2.12,4.29],"80.555","<0.001"),
 },
}
CATS={
 "qiu":{"sex":([[5,10],[20,9],[10,14]],9.804,.007),
        "hypertension":([[9,6],[10,19],[16,8]],5.845,.052),
        "diabetes":([[2,13],[7,22],[7,17]],1.230,.582)},
 "shi":{"sex":([[7,14],[14,8],[6,10]],2.65,.101),
        "hypertension":([[15,6],[15,7],[6,10]],5.15,.076),
        "diabetes":([[20,1],[20,2],[12,4]],3.54,.171)},
 "xing":{"sex":([[5,10],[10,13],[7,15]],.754,.686),
        "hypertension":([[9,6],[15,8],[8,14]],4.118,.128),
        "diabetes":([[13,2],[18,5],[16,6]],1.021,.600)},
}
ROC = [
 ["R-DG-CA4","AD_NC","0.802","100.0","52.4"],
 ["L-DG-CA4","AD_NC","0.905","87.5","85.7"],
 ["R-CA1-3","AD_NC","0.878","100.0","62.0"],
 ["L-CA1-3","AD_NC","0.940","81.3","95.2"],
 ["L-Sub","AD_NC","0.754","56.3","90.5"],
 ["R-PHC","AD_NC","0.787","87.5","57.1"],
 ["L-PHC","AD_NC","0.738","68.8","76.2"],
 ["L-ERC","AD_NC","0.769","68.8","81.0"],
 ["R-DG-CA4","AD_MCI","0.879","75.0","90.9"],
 ["L-DG-CA4","AD_MCI","0.807","81.3","77.3"],
 ["R-CA1-3","AD_MCI","0.811","40.9","59.1"],
 ["L-CA1-3","AD_MCI","0.734","87.5","54.5"],
 ["R-PHC","AD_MCI","0.807","87.5","72.7"],
 ["L-CA1","MCI_NC","0.714","68.2","76.2"],
]
# Frozen geometry summarized only for three checked RGB contrast thresholds.
FIG4 = {28:{"blue_bad":{"nearest":[811,144],"distance":78.443,"band_y":[22,50]},
            "yellow_control":{"nearest":[858,61],"distance":.419,"band_y":[60,145]}},
        38:{"blue_bad":{"nearest":[811,144],"distance":78.443,"band_y":[23,49]},
            "yellow_control":{"nearest":[858,61],"distance":.419,"band_y":[60,144]}},
        48:{"blue_bad":{"nearest":[811,144],"distance":78.443,"band_y":[24,49]},
            "yellow_control":{"nearest":[858,61],"distance":.419,"band_y":[60,144]}}}

def f_numeric(n,m,s):
    a=sum(n); b=sum(x*y for x,y in zip(n,m))/a
    ssb=sum(k*(x-b)**2 for k,x in zip(n,m))
    ssw=sum((k-1)*x*x for k,x in zip(n,s))
    t=(ssb/2)/(ssw/(a-3))
    return {"F":t,"p":float(f.sf(t,2,a-3))}

def f_interval(n,m,s,mm=0.005,sd=0.005,scale=(1.,1.,1.)):
    # SS_between = sum_{i<j}(ni*nj/N)*(mi-mj)^2.
    # Separately bounding each pair gives an enclosing box, not necessarily sharp.
    a=sum(n)
    bp=[(n[i]*n[j]/a,abs(m[i]-m[j])) for i in range(3) for j in range(i+1,3)]
    low=sum(k*max(0,x-2*mm)**2 for k,x in bp)
    high=sum(k*(x+2*mm)**2 for k,x in bp)
    wl=sum((k-1)*((x-sd)*v)**2 for k,x,v in zip(n,s,scale))
    wh=sum((k-1)*((x+sd)*v)**2 for k,x,v in zip(n,s,scale))
    return [low*(a-3)/(2*wh),high*(a-3)/(2*wl)]

def f_welch(n,m,s):
    w=[a/(b*b) for a,b in zip(n,s)]
    W=sum(w);x=sum(j*t for j,t in zip(w,m))/W
    a=sum((1-t/W)**2/(j-1) for t,j in zip(w,n))
    v=sum(t*(j-x)**2 for t,j in zip(w,m))/2/(1+a/4)
    df=8/(3*a)
    return {"F":v,"df_denominator":df,"p":float(f.sf(v,2,df))}

def rounded_integer_moments(n,m0,s0,limit=30):
    m,s=R(str(m0)),R(str(s0));half=R(1,200)
    out=[]
    for S in range(n*limit+1):
        if not n*(m-half)<=S<n*(m+half):
            continue
        x=R(S*S,n)
        l=x+(n-1)*(s-half)**2
        h=x+(n-1)*(s+half)**2
        for Q in range(l.__ceil__(),min(h.__ceil__(),n*limit*limit+1)):
            if (Q-S)%2==0:
                out.append((S,Q))
    return out

def f_from_moments(n,a):
    N=sum(n);s=sum(S for S,Q in a)
    v=sum(R(S*S,k) for k,(S,Q) in zip(n,a))
    x=R(s*s,N)
    RSS=sum(Q for S,Q in a)-v
    F=(v-x)*(N-3)/(2*RSS)
    return {"F":float(F),"F_exact_fraction":str(F),"p":float(f.sf(float(F),2,N-3))}

def percent_candidates(n,x):
    p=D(x)
    return [k for k in range(n+1) if (D(100*k)/n).quantize(D(".1"),rounding=ROUND_HALF_UP)==p]

def roc_limits(sen,spe,q=R(1,2000)):
    y=R(sen)/100;sp=R(spe)/100
    # All nondecreasing ROC graphs through a point with these rounded rates.
    return [float(max(0,y-q)*max(0,sp-q)),
            float(1-max(0,1-sp-q)*max(0,1-y-q))]

def rounds_interval(p,fig):
    f0=float(fig)
    z=len(fig.split('.')[-1])
    delta=.5*10**(-z)
    return p[0] < f0+delta and p[1] >= f0-delta

def replay():
    all_f={}
    for paper,rows in T.items():
        all_f[paper]={}
        for v,(m,s,printed,p) in rows.items():
            inter=f_interval(N[paper],m,s)
            all_f[paper][v]={"printed_F":printed,"printed_p":p,"ordinary":f_numeric(N[paper],m,s),
                             "ordinary_F_rounding_box":inter,"printed_F_intersects_box":rounds_interval(inter,printed),
                             "welch":f_welch(N[paper],m,s)}
    all_cat={}
    for p,rows in CATS.items():
        all_cat[p]={}
        for k,(t,pri,pv) in rows.items():
            cc=chi2_contingency(t,correction=False)
            all_cat[p][k]={"printed_stat":pri,"printed_p":pv,"counts_in_article_order":t,
                           "pearson_chi2":float(cc.statistic),"pearson_p":float(cc.pvalue)}
    m,s,p,_=T['shi']['age']
    sem=[]
    for signs in product((False,True),repeat=3):
        size=[sqrt(n) if e else 1. for n,e in zip(N["shi"],signs)]
        F=f_numeric(N["shi"],m,[a*b for a,b in zip(s,size)])
        it=f_interval(N["shi"],m,s,scale=size)
        sem.append({"reported_cells_interpreted_as_SEM":signs,**F,"F_rounding_box":it,
                    "printed_F_intersects_box":rounds_interval(it,p)})
    assert [r["reported_cells_interpreted_as_SEM"] for r in sem if r["printed_F_intersects_box"]]==[(False,True,True)]

    m,s,_,_=T["xing"]["mmse"]
    slots=[rounded_integer_moments(n,m0,s0) for n,m0,s0 in zip(N["xing"],m,s)]
    assert list(map(len,slots))==[1,1,1]
    mom=f_from_moments(N["xing"],[it[0] for it in slots])
    m,s,_,_=T["xing"]["weight"]
    Fmin,Fmax=2.2225,2.2235
    Pmin,Pmax=.1175,.1185
    possible_total=[n for n in range(6,61) if f.sf(Fmax,2,n-3)<Pmax and f.sf(Fmin,2,n-3)>=Pmin]
    n_box=[(ns,f_interval(ns,m,s)) for ns in product(*(range(2,n+1) for n in N["xing"])) if sum(ns) in possible_total]
    bound=min(it[0] for ns,it in n_box)
    assert possible_total==list(range(55,61)) and bound>6.5
    mmse_alt=f_interval([15,22,23],T["xing"]["mmse"][0],T["xing"]["mmse"][1])

    rk=[{"paper":"shi","variable":"visuospatial","method":"Kruskal-Wallis","n":59,"printed":58.94,"upper_H":58},
        {"paper":"xing","variable":"calculation","method":"Kruskal-Wallis","n":60,"printed":72.043,"upper_H":59}]
    rk_ctrl=[]
    for ns in [N["shi"],N["xing"]]:
        d=kruskal(*[[k]*n for k,n in enumerate(ns)]).statistic
        assert abs(d-(sum(ns)-1))<1e-9
        rk_ctrl.append([ns,float(d)])
    curves=[]
    for row in ROC:
        loc,pair,auc,a,b=row
        pos,neg={"AD_NC":[16,21],"AD_MCI":[16,22],"MCI_NC":[22,21]}[pair]
        lo,hi=roc_limits(a,b)
        aa=float(auc)
        curves.append(dict(region=loc,pair=pair,auc=aa,sensitivity_pct=a,specificity_pct=b,
                 ordered_participants=[pos,neg],TP_integer_on_positive_n=percent_candidates(pos,a),
                 TN_integer_on_negative_n=percent_candidates(neg,b),
                 auc_bounds_including_rounding=[lo,hi],
                 rounded_auc_compatible=(lo<aa+.0005 and hi>=aa-.0005)))
    assert [r["region"] for r in curves if not r["rounded_auc_compatible"]]==["R-CA1-3"]
    assert percent_candidates(22,"40.9")==[9]

    a,x=N["qiu"],N["xing"]
    sex_a=CATS["qiu"]["sex"][0]; sex_x=CATS["xing"]["sex"][0]
    caps=[sum(min(v,w) for v,w in zip(j,k)) for j,k in zip(sex_a,sex_x)]
    return {
      "group_order":["NC","MCI","AD"],
      "reported_table1_n":N,
      "xing_english_abstract_ordered_n":[15,22,23],
      "scope_mri_screen":{"cross_paper_identity":"sample identity unavailable in public summary",
          "shared_ethics":"20200901",
          "qiu_window":"2020-06 to 2021-12","shi_window":"2022-03 to 2022-12","xing_window":"2020-11 to 2023-11",
          "qiu_xing_NC_exact_yes_no_or_mean_sd":{
              "sex":[5,10],"age":[64.40,6.68],"education":[5.60,4.98],"weight":[62.53,8.41],"hypertension":[9,6]},
          "qiu_xing_NC_printed_diabetes_yes_no":[[2,13],[13,2]],
          "qiu_xing_fixed_sex_and_diagnosis_upper_overlap_by_group":caps,
          "xing_patients_requiring_origin_outside_qiu_case_group_under_same_sex_diagnosis_and_nesting_assumptions":sum(x[1:])-sum(caps[1:]),
          "C_model_AUC_Case_AD_versus_NC_MCI":.961,"C_model_AUC_Case_AD_MCI_versus_NC":.997,
          "C_model_AUC_Case_MCI_versus_NC":.965},
      "table1_anova":all_f,"table1_pearson_cat":all_cat,
      "shi_age_examining_SDs_or_SEMs":sem,
      "xing_MMSE_moments":{"candidates_sum_and_sum_squares":slots,"replay":mom,
                           "F_rounding_box_if_using_english_abstract_MCI_AD_n":mmse_alt},
      "xing_weight_joint_check":{"size_candidates_from_F_and_p_rounding":possible_total,
                                 "applicable_split_count":len(n_box),"lower_F_over_all_rounding_boxes":bound},
      "rank_test":{"rows":rk,"maximum_attained_by_synthetic_separated_ranks":rk_ctrl},
      "shi_roc4":{"rows":curves,"curves_monotonic_assumption":True,
                  "graph_axes_xmin_xmax_ybottom_ytop":[731,1011,349,20],
                  "T4_R_CA13_FPR_at_published_SPE":.409,"T4_R_CA13_TPR_at_published_SEN":.409,
                  "T4_L_CA13_FPR_at_published_SPE":.455,"T4_L_CA13_TPR_at_published_SEN":.875,
                  "figure_4B_color_distance":FIG4},
      "annotations":{"xing_correlation_method_Spearman_table3_header_Pearson":True,
                     "shi_MCI_NC_table4_L_CA1_fig4C_L_CA13":True},
    }

def src(r,folder):
    b=(folder/r["filename"]).read_bytes() if folder is not None else None
    if b is None:
        for i in range(2):
            try:
                request=urllib.request.Request(r["url"],headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'})
                with urllib.request.urlopen(request,timeout=18) as rr:
                    b=rr.read()
                break
            except OSError:
                if i: raise
    assert len(b)==r["size"] and hashlib.sha256(b).hexdigest()==r["sha256"],r["filename"]
    return r["key"],b

def verify_graph(b):
    import numpy as np
    from PIL import Image
    m=np.asarray(Image.open(io.BytesIO(b)).convert("RGB")).astype(int)
    assert list(m.shape)==[446,1791,3]
    R,G,B=m.transpose(2,0,1)
    x0,x1,y0,y1=731,1011,349,20
    out={}
    for d in (28,38,48):
        vals={}
        for lbl,c,xr,yr in [
          ("blue_bad",(B-R>=d)&(B-G>=d+8)&(abs(R-G)<=23)&(R<190),.409,.409),
          ("yellow_control",(R-B>=d)&(G-B>=d)&(abs(R-G)<=32)&(R>150),.455,.875),
        ]:
            y,x=np.where(c)
            ok=(x>x0+3)&(x<x1-3)&(y>=y1)&(y<y0)
            y,x=y[ok],x[ok]
            X=x0+(x1-x0)*xr;Y=y0-(y0-y1)*yr
            dd=np.hypot(x-X,y-Y);j=int(np.argmin(dd))
            cut=abs(x-X)<=4
            vals[lbl]={"nearest":[int(x[j]),int(y[j])],"distance":round(float(dd[j]),3),
                       "band_y":[int(min(y[cut])),int(max(y[cut]))]}
        out[d]=vals
    assert out==FIG4

def pdft(data,k):
    q=subprocess.run(["pdftotext","-layout","-","-"],input=data,capture_output=True,check=True).stdout.decode()
    return re.sub(r"\s+","",q)

def check_sources(entries,folder):
    with ThreadPoolExecutor(max_workers=4) as ex:
        ds=dict(ex.map(lambda x:src(x,folder),entries))
    s={k:pdft(d,k) for k,d in ds.items() if k!="shi_roc4"}
    required={
      "qiu":["20200901","2020年6月至2021年12月","64.40±6.68","5.60±4.98","62.53±8.41","2/13"],
      "shi":["20200901","2022年3月至2022年","59.43±7.17","63.23±1.79","69.25±2.12","58.94","6.86","40.9","59.1","0.811","Kruskal-Wallis"],
      "xing":["20200901","2020年11月至2023年11月","22例","23例","23intheADgroup,22","62.53±8.41","65.83±9.06","55.41±9.53","2.223","0.118","80.555","72.043","Kruskal-Wallis","Spearman","Pearson","10.12015/issn.1674-8034.2023.12.002"] }
    for k,l in required.items():
        for q in l:
            assert q in s[k],(k,q)
    verify_graph(ds["shi_roc4"])

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--online',action='store_true')
    ap.add_argument('--source-dir',type=Path)
    ap.add_argument('--manifest',type=Path,default=Path(__file__).with_name('sources.json'))
    a=ap.parse_args()
    if a.online or a.source_dir:
        check_sources(json.loads(a.manifest.read_text(encoding="utf-8"))["sources"],a.source_dir)
    print(json.dumps(replay(),ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":main()
