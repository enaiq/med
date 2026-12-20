#!/usr/bin/env python3
"""Replay publisher's aggregate rates, ROC stroke grids, and finite moment bounds."""
import argparse
from hashlib import sha256
from itertools import product
import json
from math import floor
from pathlib import Path

# Published Table 2 printed AUC, SEN, SPE, ACC, Precision, F1; all scale 1000.
NAMES = ["AdaBoost","BaggingDecisionTree","DecisionTree","GaussianProcess","GBDT","KNN",
         "logistic","QDA","RandomForest","SGD","SVM","XGBoost"]
TRAIN = [1000,1000,985,1000,1000,1000,553,685,978,502,670,1000]
TEST = [
    [917,753,878,769,760,755], [821,613,803,658,716,634],
    [655,540,762,547,546,543], [951,909,957,915,909,908],
    [878,776,886,769,776,765], [941,818,1000,829,829,822],
    [660,473,723,504,534,487], [805,526,762,556,643,529],
    [846,646,811,650,663,650], [687,469,723,479,478,470],
    [873,530,791,581,407,444], [871,669,834,701,720,685]
]
# Figure 4B, native-pixel axes (x=0, x=1, y=0, y=1).
AXES=(662.5,1050.5,405.0,33.5)
BOX=(658,1053,25,403)
COLORS=("CN","MCI","Dem")
FIG_SUM=117
CENTER={"0":{"x":[667.5,672.5,681.5,784.5,789.5,794,859.5],"y":[44.5,109.5,175,186,240.5]},"1":{"x":[669,675,681,687,705.5,736,748,760,796.5,808.5,821,827,857,881.5,887.5,942.5],"y":[40,47.5,61,96,103.5,138,145,166,173,180,201,215,222]},"2":{"x":[663,667.5,690,703,730,739,743,779,810,846,949,967],"y":[33,58,83,95,107.5,120,157,182,194,268]}}
FIG4_HASH="28f107985f37e2c1c0cac0cd83e3cd0d8c298e1f9ce920c8c5a5332ac1d0dd7e"
FIG4_SIZE=(1102,509)
PDF_HASH="afa8a46d55f7fa0ebd197a96e1235b0aafa0dc81401b8e08ecf89a4a1e086d2e"

def integer_options(n,x):
    # Inclusive half-display-unit interval (also includes either endpoint rounding convention).
    return [k for k in range(max(0,(x*n)//1000-1),min(n,(x*n)//1000+2)+1)
            if abs(2000*k-2*x*n)<=n]

def all_acc(arr,n):
    return [integer_options(n,a) for a in arr]

def grids(arr):
    return [n for n in range(1,501) if all(all_acc(arr,n))]

def format_moment(n,avg,sd,t,side,sample=True):
    # k points at least t, or at most t. If their mean is d away from overall mean,
    # ANOVA between these k and the rest forces SS>=n*k*d*d/(n-k).
    # Use outer endpoints of 0.01 display intervals to keep bound conservative.
    d=t-(avg+.005) if side=="high" else (avg-.005)-t
    assert d>0
    s2=(n-(1 if sample else 0))*(sd+.005)**2
    kmax=n*s2/(s2+n*d*d)
    return {"max_count":floor(kmax), "relaxed_count_upper":round(kmax,8)}

def group_moments():
    nn=[35,73,32]
    bm=[(27.27,2.42),(27.02,3.13),(27.52,3.54)]
    mo=[(26.74,.98),(21.82,1.51),(13.94,2.41)]
    ret={}
    for sample in (True,False):
        b={c:format_moment(n,*x,35,"high",sample) for c,n,x in zip(COLORS,nn,bm)}
        b0=sum(n-b[c]["max_count"] for c,n in zip(COLORS,nn))
        ret["sample_SD" if sample else "population_SD"]={
            "BMI_ge_35":b,"BMI_lt_35_minimum":b0,
            "MoCA_CN_at_most_18":format_moment(35,*mo[0],18,"low",sample),
            "MoCA_Dem_at_least_26":format_moment(32,*mo[2],26,"high",sample)}
    return ret

def groups(xs):
    if len(xs)==0:return []
    out=[[int(xs[0])]]
    for x in xs[1:]:
        x=int(x)
        if x>out[-1][-1]+1:out.append([x])
        else:out[-1].append(x)
    return out

def centers(im,delta):
    import numpy as np
    r,g,b=im.transpose(2,0,1)
    blue=(g-r>18+delta)&(b-r>52+delta)&(b-g>=27)&(g>128)&(r>56)&(r<205)
    orange=(r-g>20+delta)&(g-b>22)&(r-b>52+delta)&(r>215)
    red=(r-g>43+delta)&(r-b>28+delta)&(b-g>-7)&(b-g<31)&(r>157)&(r<253)
    def take(rows,k):
        ii=[i for i,seq in enumerate(rows) if any(len(x)>=9 for x in groups(np.flatnonzero(seq)))]
        return [(g[0]+g[-1])/2+k for g in groups(ii)]
    a,b,c,d=BOX
    out={}
    for j,m in enumerate((blue,orange,red)):
        m[247:,825:b]=False  # exclude figure legend to the right, retain data at the left
        q=m[c:d,a:b]
        out[str(j)]={"x":take(q.T,a),"y":take(q,c)}
    return out

def error(vals,origin,end,k):
    unit=(end-origin)/k
    levels=[round((p-origin)/unit) for p in vals]
    residue=max(abs(p-(origin+unit*j)) for p,j in zip(vals,levels))
    return residue,levels

def pair_grid(data,n,p,axis=AXES):
    x0,x1,y0,y1=axis
    x,kx=error(data["x"],x0,x1,n-p)
    y,ky=error(data["y"],y0,y1,p)
    return x,y,kx,ky

def minimum_joint_error(n,data):
    e=[{p:max(pair_grid(data[str(j)],n,p)[:2]) for p in range(1,n-1)} for j in range(3)]
    cur=(float("inf"),())
    for p in range(1,n-1):
        for q in range(1,n-p):
            r=n-p-q
            quality=max(e[0][p],e[1][q],e[2][r])
            if quality<cur[0]:cur=(quality,(p,q,r))
    return [round(cur[0],9),list(cur[1])]

def geometry(data):
    return {
      "axis":AXES,"positive":[34,53,30],"negative":[83,64,87],"centers_px":data,
      "fit":{str(j):tuple(round(t,9) for t in pair_grid(data[str(j)],FIG_SUM,p)[:2])
             for j,p in enumerate([34,53,30])},
      "best_joint_error_fixed_N":{str(n):minimum_joint_error(n,data) for n in (42,98,117)},
      "compatible_N_le_140_at_1p5px":[n for n in range(3,141) if minimum_joint_error(n,data)[0]<=1.5],
      "compatible_N_le_140_at_2p0px":[n for n in range(3,141) if minimum_joint_error(n,data)[0]<=2]
    }

def cm_metrics(d,fp,ps):
    n=sum(ps)
    sen=sum(a/b for a,b in zip(d,ps))/3
    spe=sum(1-c/(n-b) for b,c in zip(ps,fp))/3
    acc=sum(d)/n
    pre=sum((a/(a+c) if a+c else 0) for a,c in zip(d,fp))/3
    f1=sum(2*a/(a+b+c) for a,b,c in zip(d,ps,fp))/3
    return (sen,spe,acc,pre,f1)

def inverse(n,ps,row):
    tar=row[1:]
    counts=integer_options(n,tar[2])
    all_count=0; margins=set(); skip=[set() for _ in tar]
    for a,b,c in product(*(range(t+1) for t in ps)):
        d=(a,b,c)
        if a+b+c not in counts: continue
        if abs(1000*sum(t/p for t,p in zip(d,ps))/3-tar[0])>.5: continue
        e,f,g=[p-t for p,t in zip(ps,d)]
        for x,y,z in product(range(e+1),range(f+1),range(g+1)):
            fpp=(y+z,x+g-z,e+f-x-y)
            m=cm_metrics(d,fpp,ps)
            bad=[j for j,(a,b) in enumerate(zip(m,tar)) if abs(1000*a-b)>.5]
            if not bad:
                all_count+=1
                margins.add(d+fpp)
            elif len(bad)==1:
                k=bad[0]
                skip[k].add((d+fpp,round(1000*m[k])))
    return {"accuracy_counts":counts,
            "compatible_3x3_matrices":all_count,
            "aggregate_TP_three_then_FP_three":sorted(margins),
            "implied_other_display_values_if_only_this_field_changes":
                {k:sorted({b for _,b in skip[j]}) for j,k in enumerate(["SEN","SPE","ACC","PRE","F1"]) if skip[j]}}

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fig4",type=Path)
    cli.add_argument("--paper-pdf",type=Path)
    a=cli.parse_args()
    if a.paper_pdf:
        assert sha256(a.paper_pdf.read_bytes()).hexdigest()==PDF_HASH
    if a.fig4:
        import io
        import numpy as np
        from PIL import Image
        image=a.fig4.read_bytes()
        assert len(image)==91938 and sha256(image).hexdigest()==FIG4_HASH
        pic=Image.open(io.BytesIO(image)).convert("RGB")
        assert pic.size==FIG4_SIZE
        assert centers(np.asarray(pic,dtype=np.int16),0)==CENTER
    g=geometry(CENTER)
    assert g["best_joint_error_fixed_N"]["117"][1]==[34,53,30]
    assert g["compatible_N_le_140_at_1p5px"]==[117]
    ar=[row[3] for row in TEST]
    tr=grids(TRAIN);te=grids(ar)
    i={m:inverse(FIG_SUM,[34,53,30],r) for m,r in zip(NAMES,TEST)}
    assert sum(x["compatible_3x3_matrices"]>0 for x in i.values())==10
    assert i["KNN"]["implied_other_display_values_if_only_this_field_changes"]["SPE"]==[910]
    obj={
      "accuracy_column_order":NAMES,
      "trained_AGG_N_42_98_273":{str(n):all_acc(TRAIN,n) for n in (42,98,273)},
      "tested_AGG_N_42_98_117":{str(n):all_acc(ar,n) for n in (42,98,117)},
      "all_accuracy_matches_N_le_500":{"train":tr,"test":te},
      "complete_possible_pairs_train_test_exact_ratio_7_3_N_le_500_each":[[n,m] for n in tr for m in te if n*3==m*7],
      "figure4B":g,
      "test_metrics_from_one_matrix_with_macro_class_scores":i,
      "strict_test_dominance_over_QDA_six_stated_metrics":[
          m for m,row in zip(NAMES,TEST) if all(t>r for t,r in zip(row,TEST[NAMES.index("QDA")]))],
      "KNN_macro_SPE_upper_percent":{
          "any_three_class_margin_at_rounded_overall_accuracy":round(100*(2+.8295)/3,8),
          "n117_and_largest_OvR_negative_class_87":round(100*(1-20/(3*87)),8),
          "micro_SPE_at_97_correct_of_117":round(100*(1-20/(2*117)),8)
      },
      "published_sample_selectivity_bounds":group_moments(),
      "radiomics_feature_subcounts":[2264,104,14],
      "displayed_feature_total":2313
    }
    print(json.dumps(obj,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
