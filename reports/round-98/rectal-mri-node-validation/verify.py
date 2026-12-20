#!/usr/bin/env python3
# Reproduce from published aggregate cells; --online rechecks the two journal files.
import argparse
import hashlib
import io
import json
import math
import re
import subprocess
from fractions import Fraction as Q
from urllib.request import urlopen

ROOT="https://www.med-sci.cn/cgzcx/article/cjmri-202510/"
PDF=ROOT+"1674-8034-16-10-010s.pdf"
FIG=ROOT+"images/1674-8034-16-10-010-F005.png"
PDF_SHA="ce21fe2b9b1ae2d7cd4f2cf3bc8f3f937a0ac5b339c2fe9dc7ed710e191ee55a"
FIG_SHA="5c723059a42c1a1ab694112936a233736feae17fde4ca139415c9f501bae4a35"
TABLE="""LR T2WI+MbV 0.787 0.743 0.833 73.24 48.00 86.96 0.633 0.586 0.667 65.33 53.33 73.33
LR T2WI+DbV 0.822 0.791 0.845 78.87 52.38 90.00 0.700 0.645 0.763 64.00 46.67 93.33
LR DWI+MbV 0.776 0.734 0.816 77.46 34.78 97.92 0.700 0.623 0.755 73.78 73.33 66.67
LR DWI+DbV 0.743 0.708 0.787 78.87 33.33 98.00 0.667 0.623 0.716 72.44 93.33 40.00
LR T2WI+DWI+MbV 0.882 0.836 0.906 81.37 86.27 76.47 0.833 0.800 0.882 73.78 73.33 80.00
LR T2WI+DWI+DbV 0.920 0.889 0.942 84.31 83.33 85.19 0.800 0.745 0.836 70.22 66.67 80.00
SVM T2WI+MbV 0.833 0.782 0.884 87.32 57.14 87.82 0.733 0.657 0.809 60.00 40.00 80.00
SVM T2WI+DbV 0.903 0.865 0.941 77.46 33.33 92.88 0.600 0.559 0.641 63.33 56.67 80.23
SVM DWI+MbV 0.870 0.823 0.917 78.87 48.15 97.73 0.667 0.612 0.722 63.56 73.33 60.00
SVM DWI+DbV 0.871 0.804 0.938 77.46 33.33 92.34 0.632 0.576 0.688 52.89 46.67 86.67
SVM T2WI+DWI+MbV 0.898 0.833 0.963 87.32 65.22 77.92 0.712 0.642 0.782 74.22 53.33 86.67
SVM T2WI+DWI+DbV 0.917 0.842 0.992 81.69 50.91 80.23 0.700 0.633 0.767 79.56 40.00 82.90
KNN T2WI+MbV 0.790 0.734 0.846 70.42 33.33 86.00 0.667 0.592 0.742 66.67 53.33 81.32
KNN T2WI+DbV 0.836 0.789 0.883 73.24 42.31 91.11 0.733 0.679 0.787 69.78 53.27 93.33
KNN DWI+MbV 0.793 0.741 0.845 74.65 40.00 88.24 0.767 0.693 0.841 74.00 73.33 80.00
KNN DWI+DbV 0.840 0.761 0.919 77.46 50.00 89.80 0.767 0.677 0.857 74.00 80.00 73.33
KNN T2WI+DWI+MbV 0.821 0.755 0.887 76.06 45.00 73.33 0.713 0.625 0.801 67.33 80.00 66.63
KNN T2WI+DWI+DbV 0.746 0.671 0.821 70.42 36.00 89.13 0.700 0.612 0.788 70.00 60.00 82.00
RF T2WI+MbV 0.825 0.753 0.897 75.00 52.17 75.00 0.567 0.513 0.621 67.11 33.33 80.00
RF T2WI+DbV 0.803 0.747 0.859 77.46 40.00 97.83 0.600 0.536 0.664 72.89 26.67 93.33
RF DWI+MbV 0.852 0.776 0.928 80.28 41.67 91.82 0.592 0.517 0.667 62.67 60.00 60.00
RF DWI+DbV 0.780 0.703 0.857 78.87 48.57 82.60 0.567 0.511 0.623 56.89 43.33 66.67
RF T2WI+DWI+MbV 0.865 0.791 0.939 88.73 55.00 79.17 0.602 0.528 0.676 71.11 46.67 73.33
RF T2WI+DWI+DbV 0.867 0.782 0.952 83.10 50.00 97.96 0.633 0.542 0.724 66.67 26.67 100.0
CART T2WI+MbV 0.666 0.590 0.730 63.38 47.83 84.78 0.533 0.476 0.590 59.33 33.33 73.33
CART T2WI+DbV 0.683 0.622 0.744 70.42 34.78 87.50 0.567 0.503 0.631 68.22 26.67 86.67
CART DWI+MbV 0.625 0.551 0.599 71.83 31.76 90.74 0.600 0.523 0.677 56.89 30.00 90.48
CART DWI+DbV 0.602 0.536 0.668 70.42 35.00 96.08 0.500 0.423 0.577 48.67 23.33 86.67
CART T2WI+DWI+MbV 0.722 0.658 0.786 70.45 60.12 70.83 0.581 0.517 0.645 53.11 26.67 86.67
CART T2WI+DWI+DbV 0.673 0.623 0.713 70.42 34.76 88.00 0.567 0.512 0.622 62.44 33.39 80.00"""
ROWS=[x.split() for x in TABLE.splitlines()]
STAGE1_DICE=[
    ["T2WI","nnU-Net v2","0.886","0.112"],
    ["T2WI","3D U-Net","0.548","0.743"],
    ["T2WI","3D V-Net","0.616","0.101"],
    ["DWI","nnU-Net v2","0.906","0.065"],
    ["DWI","3D U-Net","0.583","0.187"],
    ["DWI","3D V-Net","0.433","0.166"],
]
# panel, y_start/end, first/last bar-center x, zero-height row, printed model AUC
PANELS=[
    ("5C",50,402,1689.5,2021.5,223,"0.833"),
    ("6C",550,941,1702.5,2039.0,702,"0.800"),
]
TOL=[0,1,2,3,4,5,6,8,10]
PUBLISHED_V1_LEVELS=[["3D U-Net","training",116,"0.599","0.893","0.320","0.291"],["3D U-Net","validation",102,"0.592","0.949","0.346","0.294"],["3D U-Net","test",64,"0.548","0.743","0.583","0.187"],["3D V-Net","training",116,"0.720","0.134","0.399","0.195"],["3D V-Net","validation",102,"0.665","0.127","0.378","0.213"],["3D V-Net","test",64,"0.616","0.101","0.433","0.166"],["nnU-Net v2","training",116,"0.841","0.135","0.896","0.121"],["nnU-Net v2","validation",102,"0.849","0.129","0.918","0.075"],["nnU-Net v2","test",64,"0.886","0.112","0.906","0.065"]]
PREPRINT_SUPP_SHA="ae23a355936226b7cd1ca933b1b547e0e1910fbe637819d13132607cffeb264e"
PREPRINT_METRICS=[["0.787","73.24","48.00","86.96","0.633","65.33","53.33","73.33"],["0.822","78.87","52.38","90.00","0.700","64.00","46.67","93.33"],["0.776","77.46","34.78","97.92","0.700","73.78","73.33","66.67"],["0.743","78.87","33.33","98.00","0.667","72.44","93.33","40.00"],["0.882","81.37","86.27","76.47","0.833","73.78","73.33","80.00"],["0.920","84.31","83.33","85.19","0.800","70.22","66.67","80.00"],["0.833","87.32","57.14","100.00","0.733","60.00","40.00","80.00"],["0.903","77.46","33.33","100.00","0.600","63.33","56.67","80.00"],["0.870","78.87","48.15","97.73","0.667","63.56","73.33","60.00"],["0.871","77.46","33.33","100.00","0.667","52.89","46.67","86.67"],["0.898","87.32","65.22","97.92","0.700","74.22","53.33","86.67"],["0.917","81.69","40.91","100.00","0.700","79.56","40.00","100.00"],["0.790","70.42","33.33","86.00","0.667","66.67","53.33","80.00"],["0.836","73.24","42.31","91.11","0.733","69.78","53.33","93.33"],["0.793","74.65","40.00","88.24","0.767","74.00","73.33","80.00"],["0.840","77.46","50.00","89.80","0.767","74.00","80.00","73.33"],["0.821","76.06","15.00","100.00","0.700","67.33","40.00","100.00"],["0.746","70.42","36.00","89.13","0.700","70.00","60.00","80.00"],["0.825","84.51","52.17","100.00","0.567","67.11","33.33","80.00"],["0.803","77.46","40.00","97.83","0.600","72.89","26.67","93.33"],["0.852","80.28","41.67","100.00","0.600","62.67","60.00","60.00"],["0.780","78.87","28.57","100.00","0.567","56.89","13.33","100.00"],["0.865","88.73","65.22","100.00","0.600","71.11","46.67","73.33"],["0.867","83.10","50.00","97.96","0.633","66.67","26.67","100.00"],["0.666","63.38","24.00","84.78","0.533","59.33","33.33","73.33"],["0.683","70.42","34.78","87.50","0.567","68.22","26.67","86.67"],["0.602","71.83","11.76","90.74","0.600","56.89","20.00","100.00"],["0.602","70.42","5.00","96.08","0.500","48.67","13.33","86.67"],["0.722","80.28","17.65","100.00","0.567","53.11","26.67","86.67"],["0.673","70.42","4.76","98.00","0.567","62.44","13.33","100.00"]]
# Offline figure evidence consists only of group totals and aggregate pair counts.
# For each tolerance: [smallest guaranteed wins, greatest possible wins].
PANEL_SNAPSHOT={
    "5C":{"negative_red":17,"positive_blue":13,"x_order_wins":169,"largest_endpoint_difference_across_nine_methods_px":1,
          "wins_bounds":[[168,171],[167,172],[166,175],[164,177],[164,179],[162,181],[161,182],[157,183],[156,186]]},
    "6C":{"negative_red":18,"positive_blue":12,"x_order_wins":167,"largest_endpoint_difference_across_nine_methods_px":3,
          "wins_bounds":[[167,168],[165,168],[163,169],[161,170],[159,170],[158,173],[158,173],[155,176],[152,178]]},
}

def exact_text(url, sha):
    with urlopen(url,timeout=40) as response:
        b=response.read()
    assert hashlib.sha256(b).hexdigest()==sha, url
    return b

def precision(token):
    return len(token.partition(".")[2])

def fl(val):
    return float(val)

def match(token,val):
    d=Q(1,2*10**precision(token))
    t=Q(token)
    return t-d <= val < t+d

def grid(token,n,scale=100):
    t=Q(token)*n/scale
    b=t.numerator//t.denominator
    return [j for j in (b,b+1) if 0<=j<=n and match(token,Q(scale*j,n))]

def grid_cache(tokens,n_max):
    return {v:{n:grid(v,n) for n in range(1,n_max+1)} for v in set(tokens)}

def fit(acc,se,sp,p,n,cache):
    return [[tp,n-tn,p-tp,tn] for tp in cache[se][p] for tn in cache[sp][n]
            if match(acc,Q(100*(tp+tn),p+n))]

def or_normal_p(z):
    return math.erfc(abs(z)/math.sqrt(2))

def pearson(a,b,c,d):
    x=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return [x,or_normal_p(math.sqrt(x))]

def test_sd_limits(mu_token, sd_token, n=64):
    mu_half=Q(1,2*10**precision(mu_token))
    lo,hi=Q(mu_token)-mu_half,Q(mu_token)+mu_half
    mu_best=min(hi,max(lo,Q(1,2)))
    coarse=math.sqrt(float(Q(n,n-1)*mu_best*(1-mu_best)))
    # At a fixed sum, convexity gives at most one non-boundary data value.
    # Check the rounding interval endpoints and any feasible k/n boundaries.
    choices=[lo,hi]+[Q(i,n) for i in range(n+1) if lo<=Q(i,n)<=hi]
    def smax2(mu):
        s=n*mu
        k=s.numerator//s.denominator
        return (k+(s-k)**2-s*s/n)/(n-1)
    sharp=math.sqrt(float(max(map(smax2,choices))))
    min_sd=float(Q(sd_token)-Q(1,2*10**precision(sd_token)))
    return {"sample_n":n,"coarse_sd_upper":coarse,"sharp_sd_upper":sharp,
            "printed_sd_min_after_rounding":min_sd,"compatible_by_upper_bound_only":min_sd<=sharp}

def has_convex_gap(acc,se,sp):
    def bounds(t):
        tol=Q(1,2*10**precision(t)); return Q(t)-tol,Q(t)+tol
    a,s,p=map(bounds,[acc,se,sp])
    return a[1]<min(s[0],p[0]) or a[0]>max(s[1],p[1])

def image_panels(raw):
    from PIL import Image
    im=Image.open(io.BytesIO(raw)).convert("RGB")
    assert im.size==(2079,1028)
    out={}
    for name,yi,yj,x0,x29,baseline,_ in PANELS:
        def sample(h,t):
            bars=[]
            for i in range(30):
                x=round(x0+(x29-x0)*i/29)
                colors={"R":[],"B":[]}
                for y in range(yi,yj):
                    for j in range(x-h,x+h+1):
                        r,g,b=im.getpixel((j,y))
                        if r>100 and r>t*g and r>t*b: colors["R"].append(y)
                        if b>48 and b>t*r and b>1.03*g: colors["B"].append(y)
                ordered=sorted(colors.items(),key=lambda kv:len(kv[1]),reverse=True)
                c,yy=ordered[0]
                assert len(yy)>max(0,1.5*len(ordered[1][1])), (name,h,t)
                endpoint=max(yy,key=lambda y:(abs(y-baseline),-y))
                bars.append((c,endpoint))
            return bars
        base=sample(2,1.28)
        variants=[sample(h,t) for h in (1,2,3) for t in (1.12,1.28,1.5)]
        assert all([c for c,_ in v]==[c for c,_ in base] for v in variants)
        rows=[]
        for variation in variants:
            red=[j for c,j in variation if c=="R"]
            blue=[j for c,j in variation if c=="B"]
            rows.append([
                [sum(y-z>2*e for y in red for z in blue),
                 len(red)*len(blue)-sum(z-y>2*e for y in red for z in blue)] for e in TOL])
        out[name]={
            "negative_red":sum(c=="R" for c,j in base),
            "positive_blue":sum(c=="B" for c,j in base),
            "x_order_wins":sum(c=="R" and d=="B" for i,(c,_) in enumerate(base) for d,_ in base[i+1:]),
            "largest_endpoint_difference_across_nine_methods_px":max(abs(y-z) for v in variants for (_,y),(_,z) in zip(base,v)),
            "wins_bounds":[[min(v[i][0] for v in rows),max(v[i][1] for v in rows)] for i in range(len(TOL))],
        }
    return out

def parse_published_table(tex):
    out=[]
    group=None
    for line in tex.splitlines():
        m=re.match(r"^\s*(?:(LR|SVM|KNN|RF|CART)\s+)?((?:T2WI\+DWI|T2WI|DWI)\+(?:MbV|DbV))\s+(.+)$",line)
        if not m: continue
        group=m.group(1) or group
        seq=m.group(2)
        vals=re.findall(r"\d+\.\d+",m.group(3))
        if len(vals)==12:
            out.append([group,seq,*vals])
    return out

def online():
    raw=exact_text(PDF,PDF_SHA)
    def text_pages(a,b):
        return subprocess.run(["pdftotext","-f",str(a),"-l",str(b),"-layout","-","-"],
            input=raw,stdout=subprocess.PIPE,check=True).stdout.decode("utf-8")
    assert parse_published_table(text_pages(5,5))==ROWS
    other=text_pages(2,4)
    assert all(re.search(r"\bn\s*=\s*"+s+r"\b",other) for s in ("116","102","64","30"))
    assert re.search(r"0\.548\s*±\s*0\.743",other)
    assert re.search(r"\bN[+＋]\s+49\s+\(48\.0\)\s+13\s+\(43\.3\)",other)
    assert re.search(r"\bN[-−]\s+53\s+\(52\.0\)\s+17\s+\(56\.7\)",other)
    assert image_panels(exact_text(FIG,FIG_SHA))==PANEL_SNAPSHOT

def supplement_check(path):
    from pathlib import Path
    from zipfile import ZipFile
    from xml.etree import ElementTree as E
    data=Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest()==PREPRINT_SUPP_SHA
    with ZipFile(io.BytesIO(data)) as z:
        root=E.fromstring(z.read("word/document.xml"))
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    def txt(e):
        return "".join(n.text or "" for n in e.iter(w+"t")).strip()
    def table(t):
        return [[txt(c) for c in r.findall(w+"tc")] for r in t.findall(w+"tr")]
    tabs=list(root.iter(w+"tbl"))
    assert len(tabs)==8
    assert any("mean with standard deviation" in txt(p) for p in root.iter(w+"p"))
    v=[(row[5],row[7]) for row in table(tabs[2])[1:]]
    assert v==[(f"{a} ± {b}",f"{c} ± {d}") for _,_,_,a,b,c,d in PUBLISHED_V1_LEVELS]
    x=[]
    for i in (4,5,6,7):
        t=table(tabs[i])
        for k in range(1,7):
            a,b=t[k],t[k+6]
            x.append([v.replace(",",".") for v in (a[3],a[4],a[6],a[5],b[3],b[4],b[6],b[5])])
    assert x==PREPRINT_METRICS[6:]

pa=argparse.ArgumentParser()
pa.add_argument("--online",action="store_true")
pa.add_argument("--preprint-supplement",help="local copy of the named public aggregate supplement")
args=pa.parse_args()
if args.preprint_supplement:
    supplement_check(args.preprint_supplement)
if args.online:
    online()

tok=[r[k] for r in ROWS for k in (5,6,7,11,12,13)]
cache=grid_cache(tok,102)
computed={}
for name,pa0,na0,ix in [("training",49,53,5),("validation",13,17,11)]:
    allfit=[]
    fits_any=[]
    triads=[]
    total=pa0+na0
    for r in ROWS:
        label=r[0]+" "+r[1]
        a,s,p=r[ix:ix+3]
        select=fit(a,s,p,pa0,na0,cache)
        if select: allfit.append(label)
        viable=[]
        for pos in range(1,total):
            for neg in range(1,total+1-pos):
                for counts in fit(a,s,p,pos,neg,cache):
                    viable.append({"n":pos+neg,"N+":pos,"N-":neg,"TP_FP_FN_TN":counts})
        if viable: fits_any.append({"model":label,"candidates":viable})
        point={"model":label,"printed_accuracy_sensitivity_specificity_pct":[a,s,p],
            "acc_numerator_given_printed_total":cache[a][total],
            "sensitivity_numerator_given_printed_N_plus":cache[s][pa0],
            "specificity_numerator_given_printed_N_minus":cache[p][na0],
            "accuracy_outside_the_convex_hull_of_sensitivity_specificity":has_convex_gap(a,s,p)}
        if name=="validation":
            point["half_credit_AUC_numerators_if_Nplus13_and_Nminus17"]=grid(r[8],2*pa0*na0,1)
            point["numerator_when_accuracy_grid_denominator_is_450"]=grid(a,450)
        triads.append(point)
    computed[name]={
        "printed_Nplus":pa0,"printed_Nminus":na0,"triads":triads,
        "fit_printed_counts":allfit,"fits_some_pool_at_or_below_printed_total":fits_any,
        "marginal_individual_metric_grid_counts":{field:sum(bool(p[field]) for p in triads) for field in
            ("acc_numerator_given_printed_total","sensitivity_numerator_given_printed_N_plus","specificity_numerator_given_printed_N_minus")},
        "convex_gap_models":[x["model"] for x in triads if x["accuracy_outside_the_convex_hull_of_sensitivity_specificity"]],
    }
assert not computed["training"]["fit_printed_counts"] and not computed["validation"]["fit_printed_counts"]
all_val_den=[t for t in range(1,1001) if all(grid(r[11],t) for r in ROWS)]
assert all_val_den==[450,900]
lrs=[]
for r in ROWS[:6]:
    se,sp=r[12:14]
    tp=grid(se,15)[0]
    tn=grid(sp,15)[0]
    lrs.append({"model":r[1],"integer_candidates_under_forced_balancing":{"TP":tp,"FP":15-tn,"FN":15-tp,"TN":tn},
                "expected_accuracy_pct_if_15_15":float(Q(100*(tp+tn),30)),"printed_accuracy_pct":r[11],
                "half_credit_AUC_numerators_if_13_17":grid(r[8],442,1)})
assert not any(match(x["printed_accuracy_pct"],Q(x["expected_accuracy_pct_if_15_15"]).limit_denominator()) for x in lrs)

dice=[]
for modal,model,mu,sd in STAGE1_DICE:
    dice.append({"modality":modal,"model":model,"printed_mean":mu,"printed_plus_minus":sd,
                 **test_sd_limits(mu,sd)})
assert [x["model"] for x in dice if not x["compatible_by_upper_bound_only"]]==["3D U-Net"]
assert not test_sd_limits("0.548","0.743",2)["compatible_by_upper_bound_only"]
assert abs(test_sd_limits("0.5","0.70710678",2)["sharp_sd_upper"]-math.sqrt(.5))<1e-12

fig_panels={}
for name,*_,auc in PANELS:
    x=PANEL_SNAPSHOT[name]
    n=x["negative_red"]*x["positive_blue"]
    fig_panels[name]={
        **x,"cross_class_pairs":n,"auc_by_x_order_ignoring_ties":float(Q(x["x_order_wins"],n)),
        "printed_validation_auc_same_model_label":auc,
        "auc_interval_by_endpoint_uncertainty_px":[{"tolerance_px_per_bar":e,"lower":a/n,"upper":b/n} for e,(a,b) in zip(TOL,x["wins_bounds"])],
    }
assert fig_panels["5C"]["auc_interval_by_endpoint_uncertainty_px"][7]["upper"]<.8325
assert fig_panels["6C"]["auc_interval_by_endpoint_uncertainty_px"][4]["upper"]<.7995
assert fig_panels["5C"]["cross_class_pairs"]==221 and fig_panels["6C"]["cross_class_pairs"]==216

pre_dice=[]
for model,phase,n,a,b,c,d in PUBLISHED_V1_LEVELS:
    for modal,mu,sd in [("T2WI",a,b),("DWI",c,d)]:
        pre_dice.append({"model":model,"phase":phase,"modality":modal,
            "printed_mean":mu,"printed_SD":sd,**test_sd_limits(mu,sd,n)})
assert [(v["phase"],v["model"],v["modality"]) for v in pre_dice if not v["compatible_by_upper_bound_only"]]==[
    ("training","3D U-Net","T2WI"),("validation","3D U-Net","T2WI"),("test","3D U-Net","T2WI")]
v1diff=[]
fields=["train_auc","train_acc","train_sens","train_spec","validation_auc","validation_acc","validation_sens","validation_spec"]
for row,old in zip(ROWS,PREPRINT_METRICS):
    new=[row[2],*row[5:8],row[8],*row[11:14]]
    for k,a,b in zip(fields,old,new):
        if Q(a)!=Q(b):
            v1diff.append({"model":row[0]+" "+row[1],"field":k,"preprint":a,"journal":b})
assert all(z["field"]!="validation_acc" for z in v1diff)
controls={}
for k,a,b,c,d,reference in [
        ("sex",64,38,18,12,["0.074","0.785"]),
        ("pT",41,61,10,20,["0.461","0.497"]),
        ("pN",49,53,13,17,["0.206","0.650"])]:
    x,p=pearson(a,b,c,d)
    assert match(reference[0],Q(x)) and match(reference[1],Q(p))
    controls[k]={"Pearson_chi2":x,"p":p,"printed":reference}
outside=[]
for r in ROWS:
    for ix,set_name in [(2,"training"),(8,"validation")]:
        auc,lo,hi=r[ix:ix+3]
        if not Q(lo)<=Q(auc)<=Q(hi):
            outside.append([r[0],r[1],set_name,auc,lo,hi])
assert outside==[["CART","DWI+MbV","training","0.625","0.551","0.599"]]

print(json.dumps({
    "stage_selection":{"initial_assessed":373,"retained":282,
      "segmentation_training":116,"segmentation_validation":102,"segmentation_test":64,
      "LNM_radiomics_training":102,"LNM_radiomics_validation":30,
      "LNM_validation_also_in_segmentation_test":30,
      "LNM_validation_fraction_previously_used_for_upstream_architecture_comparison":1.0,
      "classification_labels_distinct_from_upstream_mask_labels":True},
    "dice_printed_bounds":dice,"dice_control_n2_extremum":math.sqrt(.5),
    "preprint_18_dice_mean_sd_cells":pre_dice,
    "preprint_to_published_metric_transitions":{"cells_compared":240,"validation_accuracy_identical":30,"changed":v1diff,"field_change_counts":{k:sum(v["field"]==k for v in v1diff) for k in fields}},
    "figure_5C_6C":fig_panels,"table2_positive_controls":controls,
    "table3":computed,"LR_validation_balanced_sensitivity_analysis":lrs,
    "common_validation_accuracy_grids_1_through_1000":all_val_den,
    "point_estimates_outside_printed_interval":outside,
},ensure_ascii=False,indent=2,sort_keys=True))
