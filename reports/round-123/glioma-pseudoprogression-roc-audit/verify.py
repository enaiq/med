#!/usr/bin/env python3
"""R123 offline replay: printed aggregates and ROC path geometry only."""
import json
import math
from fractions import Fraction as F
from itertools import combinations
from statistics import NormalDist

ND = NormalDist()
Z95 = ND.inv_cdf(.975)
AX = (137.8431, 263.9402, 239.8105, 113.6250)  # x0,x1,y0,y1 PDF points
EPS = .30
VEC = {
    "training": [[137.8945,239.7446],[137.8945,148.0616],[145.3802,148.0616],
      [145.3802,142.4144],[152.9431,142.4144],[152.9431,136.7894],
      [155.4126,136.7894],[155.4126,131.0758],[175.7862,131.0758],
      [175.7862,119.4272],[218.5398,119.4272],[218.5398,113.4922],[263.9174,113.4922]],
    "validation": [[138.0133,205.3746],[143.8549,205.3746],[143.8549,159.4887],
      [167.9178,159.4887],[167.9178,148.1280],[173.9738,148.1280],
      [173.9738,125.0743],[216.0435,125.0743],[216.0435,113.4922]],
}
LIN = {"training": (72, ".889", "72.7", "100.0", ".929"),
       "validation": (32, ".813", "90.9", "71.4", ".853")}

def win(s):
    q = F(s)
    h = F(1, 2 * 10 ** len(s.partition(".")[2]))
    return q - h, q + h

def ok(q, s, scale=1):
    a, b = win(s)
    return a <= q * scale <= b

def perf(n, s_acc, s_se, s_sp, p=None):
    rows = []
    for k in (range(1, n) if p is None else [p]):
        m = n-k
        for tp in (i for i in range(k+1) if ok(F(i,k),s_se,100)):
            for tn in (j for j in range(m+1) if ok(F(j,m),s_sp,100)):
                a = F(tp+tn,n)
                if s_acc is None or ok(a,s_acc):
                    rows.append(dict(positive=k,negative=m,tp=tp,tn=tn,accuracy=float(a)))
    return rows

def map_vec(v, pn, axes=AX, tolerance=EPS):
    x0,x1,y0,y1 = axes
    fits=[]
    for p in range(1,pn):
        n=pn-p
        pts=[(round((x-x0)/(x1-x0)*n),round((y-y0)/(y1-y0)*p)) for x,y in v]
        err=max(max(abs(x-(x0+i*(x1-x0)/n)),abs(y-(y0+j*(y1-y0)/p)))
                for (x,y),(i,j) in zip(v,pts))
        if err <= tolerance:
            fits.append((p,n,pts,err))
    return fits

def auc(pts, p, n):
    assert pts[0] == (0,0) and pts[-1] == (n,p)
    assert all(a<=c and b<=d and (a==c or b==d) for (a,b),(c,d) in zip(pts,pts[1:]))
    k=sum((c-a)*b for (a,b),(c,d) in zip(pts,pts[1:]))
    return dict(concordant_pair_count=k,total_pairs=p*n,value=float(F(k,p*n)))

def on_integer_path(pts):
    expected=set()
    for (a,b),(c,d) in zip(pts,pts[1:]):
        expected.update((x,y) for x in range(a,c+1) for y in range(b,d+1))
    return expected

def lin():
    out = {}
    for key,(tot,sacc,sse,ssp,sauc) in LIN.items():
        fits=map_vec(VEC[key],tot)
        assert len(fits) == 1, fits
        p,n,pts,e=fits[0]
        pts=list(dict.fromkeys([(0,0)]+pts+[(n,p)]))
        ar=auc(pts,p,n)
        youden=lambda fp,tp: F(tp,p)-F(fp,n)
        jmax=max(youden(fp,tp) for fp,tp in pts)
        jpts=[(fp,tp) for fp,tp in pts if youden(fp,tp)==jmax]
        aux=perf(tot,None,sse,ssp,p)
        pub_candidates=perf(tot,None,sse,ssp)
        full=perf(tot,sacc,sse,ssp)
        inter=sorted([fp,tp,(fp,tp) in pts] for fp,tp in on_integer_path(pts)
                   if ok(F(tp+n-fp,tot),sacc))
        assert len(aux)==1 and [(n-aux[0]["tn"],aux[0]["tp"])] == jpts
        assert not full and ok(F(ar["concordant_pair_count"],ar["total_pairs"]),sauc)
        out[key] = dict(published=[tot,sacc,sse,ssp,sauc],
                        figure_positive=p,figure_negative=n,figure_grid_candidates=len(fits),
                        max_abs_pdf_point_residual=e,figure_staircase=pts,figure_auc=ar,
                        sensitivity_specificity_only_pub_candidates=pub_candidates,
                        same_threshold_all_metrics_candidates=full,
                        figure_published_rate_point=aux[0],
                        figure_unique_max_youden_J=float(jmax),
                        accuracy_compatible_path_points_FP_TP_is_vertex=inter)
    assert [(out[k]["figure_positive"],out[k]["figure_negative"]) for k in LIN] == [(22,50),(11,21)]
    assert [out[k]["figure_auc"]["concordant_pair_count"] for k in LIN] == [1022,197]
    return out

TABLE = {
 "sex": ["2.888",".783","10.648",".636",".001",".111"],
 "age": [".981",".282","3.415",".666","2.538",".977"],
 "volume": ["1.145",".885","1.481",".131","1.062",".303"],
 "lesion_rCBV": ["1.494","1.191","1.874",".116","12.051","<.001"],
 "lesion_ADC": [".983",".975",".991",".004","17.148","<.001"],
 "edema_ADC": ["1.009","1.003","1.015",".003","9.054",".003"],
}
def w_from_p(p):
    return ND.inv_cdf(1-float(p)/2)**2
def solve(row):
    orx,l,h,se,w,p = row
    lo_b,hi_b=map(math.log,win(orx))
    lo_l,hi_l=map(math.log,win(l))
    lo_h,hi_h=map(math.log,win(h))
    lo_s,hi_s=map(float,win(se))
    wlo,whi=map(float,win(w))
    if p.startswith("<"):
        wlo=max(wlo,w_from_p(p[1:]))
    else:
        plo,phi=win(p)
        wlo=max(wlo,w_from_p(phi))
        whi=min(whi,w_from_p(plo))
    if wlo > whi:
        return None
    sign=1 if lo_b > 0 else -1
    # Each inequality is a * beta + b * SE <= c. A bounded
    # feasible polygon has a vertex at two boundary lines.
    C=[(1,0,hi_b),(-1,0,-lo_b),(0,1,hi_s),(0,-1,-lo_s),
       (1,-Z95,hi_l),(-1,Z95,-lo_l),(1,Z95,hi_h),(-1,-Z95,-lo_h),
       (-sign,math.sqrt(wlo),0),(sign,-math.sqrt(whi),0)]
    verts=[]
    for (a,b,c),(d,e,f) in combinations(C,2):
        det=a*e-b*d
        if abs(det) < 1e-13:
            continue
        beta,s=(c*e-b*f)/det,(a*f-c*d)/det
        if all(g*beta+i*s<=j+1.e-13 for g,i,j in C):
            verts.append((beta,s))
    if not verts:
        return None
    beta,s=[sum(v[k] for v in verts)/len(verts) for k in (0,1)]
    return dict(OR=math.exp(beta),CI95=[math.exp(beta-Z95*s),math.exp(beta+Z95*s)],
                SE=s,Wald=(beta/s)**2,P=math.erfc(abs(beta/s)/math.sqrt(2)))
def he():
    out={}
    for name,row in TABLE.items():
        row0=list(row)
        a,b,c,s,w,p=row
        v=dict(as_printed=row0,from_CI_se=math.log(float(c)/float(b))/(2*Z95))
        if name in ("sex","age"):
            other=TABLE["age" if name=="sex" else "sex"]
            v.update({label:solve([a,b,c,t,u,p]) for label,t,u in
                      (("unchanged",s,w),("SE_only",other[3],w),
                       ("Wald_only",s,other[4]),("both",other[3],other[4]))})
            assert all(v[x] is None for x in ("unchanged","SE_only","Wald_only")) and v["both"]
        else:
            v["unchanged"]=solve(row0)
            assert v["unchanged"],name
        out[name]=v
    dw={}
    for name,z,p in [("lesion_rCBV","2.143",".030"),
                     ("lesion_ADC","1.738",".080"),("edema_ADC","3.787","<.001")]:
        a,b=win(z)
        lo,hi=[math.erfc(float(v)/math.sqrt(2)) for v in [b,a]]
        compatible=lo<float(p[1:]) if p.startswith("<") else hi>=float(win(p)[0]) and lo<=float(win(p)[1])
        dw[name]=dict(printed=[z,p],two_sided_normal_P=math.erfc(float(z)/math.sqrt(2)),
                      from_rounding=[lo,hi],same_display_compatible=compatible)
    assert [v["same_display_compatible"] for v in dw.values()] == [False,False,True]
    ctl=perf(106,None,"87.7","90.2",65)
    assert len(ctl)==1 and (ctl[0]["tp"],ctl[0]["tn"])==(57,37)
    return dict(table_3=out,table_5=dw,table_4_control=ctl[0])

def qin():
    x0,x1,y0,y1=144.5,780.5,707.6,71.5
    x=[145,159,172,199,347,469,483]
    y=[390,317,220,147,122,98,72]
    v=[(x[i], Y) for i in range(len(x)) for Y in ([y[0]] if i==0 else [y[i-1],y[i]])]
    fits=map_vec(v,73,(x0,x1,y0,y1),2.5)
    assert len(fits)==1, fits
    p,n,pts,e=fits[0]
    pts=[(0,0)]+pts+[(n,p)]
    ar=auc(pts,p,n)
    yj=max(F(tp,p)-F(fp,n) for fp,tp in pts)
    assert [(fp,tp) for fp,tp in pts if F(tp,p)-F(fp,n)==yj]==[(4,23)]
    ctl=perf(73,None,"88.46","91.49")
    assert len(ctl)==1 and (ctl[0]["tp"],ctl[0]["tn"])==(23,43)
    assert ar["concordant_pair_count"]==1135 and ok(F(1135,26*47),".929")
    assert (p,n)==(26,47)
    return dict(figure_pixel_residual=e,figure_staircase=pts,figure_auc=ar,
                figure_unique_max_youden_J=float(yj),
                abstract_unique_integer_operating_point=ctl[0])

if __name__ == "__main__":
    print(json.dumps(dict(lin_2023=lin(),he_2026=he(),qin_2025=qin()),
                     ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))
