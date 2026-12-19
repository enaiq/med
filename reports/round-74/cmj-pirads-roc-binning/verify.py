#!/usr/bin/env python3
"""R74: source tables, ROC rendering, and identified-set checks (aggregate only)."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from math import ceil, erfc, sqrt
from pathlib import Path
from statistics import variance
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.special import betaincinv

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC4910366.1/"
RAW = [
  [
    "PMC4910366.1.xml",
    62334,
    "adc38d70ca0fce9f02def8e62df09be568fcd89fb5d5619688d00df65299334f"
  ],
  [
    "CMJ-129-1432-g004.jpg",
    42217,
    "4ba5573fb626e89dfbd81811372be8b88d5020c09d8667c7bb4031f3005dea15"
  ]
]

# Rows and columns are the original T2WI and DWI scores, 1..5.
CELLS = list(product(range(1,6),repeat=2))
BIN = lambda s: (s-1)//2
CUTS = (4,6,8,10)
M0 = np.array(
    [[int(i==k) for i,j in CELLS] for k in range(1,6)]
    + [[int(j==k) for i,j in CELLS] for k in range(1,6)]
    + [[int(BIN(i+j)==k) for i,j in CELLS] for k in range(5)], dtype=int)
M1 = np.array([[int(i+j>=s) for i,j in CELLS] for s in CUTS],dtype=int)
AXES = {"x":[[93,96],[556,559]], "y":[[500,503],[38,40]]}
FOOTPRINT = [
    [[218,231],[184,197]], # combined score >= 4
    [[112,125],[291,305]], # >= 6
    [[92,105],[411,425]],  # >= 8
    [[89,101],[476,490]],  # >= 10
]
DERIVED_EXAMPLES = [[[[1,0,1,0,0],[57,12,4,3,0],[7,5,19,20,2],[7,0,0,19,4],[0,0,0,0,8]],[[67,1,0,2,0],[374,47,10,0,0],[72,19,8,0,1],[15,0,8,4,0],[0,0,0,1,0]]],[[[1,1,0,0,0],[51,5,14,3,3],[20,0,10,20,3],[0,11,0,15,4],[0,0,0,4,4]],[[67,0,3,0,0],[396,30,2,3,0],[65,23,12,0,0],[0,14,9,4,0],[0,0,0,0,1]]]] # synthetic integer allocations, not participant data
CENTER = [
    [[221,227],[186,196]], [[115,121],[293,304]],
    [[95,101],[413,424]], [[91,98],[478,489]],
]


def get(entry, local):
    name, size, digest = entry
    if local:
        body = (local/name).read_bytes()
    else:
        for i in range(3):
            try:
                with urlopen(Request(BASE+name,headers={"User-Agent":"Med-repro/1.0"}),timeout=35) as f:
                    body=f.read()
                break
            except OSError:
                if i==2:
                    raise
    if len(body)!=size or sha256(body).hexdigest()!=digest:
        raise ValueError("Substitute or changed source: "+name)
    return body


def norm(x):
    return " ".join("".join(x.itertext()).split())


def source(xml):
    doc = ET.fromstring(xml)
    assert "10.4103/0366-6999.183419" in [i.text for i in doc.findall(".//article-id")]
    text=norm(doc.find("body"))
    assert all(s in text for s in ("133 consecutive patients","60 of the 133 patients","798 regions",
                                   "169 (21.2%)","SAS (version 9.2","(P = 0.004)",
                                   "having at least one of T2WI and DWI to be scored 3 or higher"))
    values={}
    tables={}
    t=doc.find(".//table-wrap[@id='T1']")
    for row in t.findall(".//tbody/tr"):
        a=[norm(x) for x in row]
        k=a[0]
        if k in ("T2WI","DWI","T2WI + DWI"):
            kind=k
            values[kind]=[]
        elif k!="All" and len(a)>=4 and a[1].isdigit():
            cases,total=int(a[1]),int(a[2])
            assert abs(round(100*cases/total,1)-float(a[3]))<1e-8
            values[kind].append((k,cases,total-cases))
    t=doc.find(".//table-wrap[@id='T2']")
    for row in t.findall(".//tbody/tr"):
        a=[norm(x) for x in row]
        k=a[0]
        if k in values:
            tables[k]={"AUC":float(a[1]),"SD":float(a[2]),"CI95_printed":list(map(float,a[3:5])),
                       "row_P_printed":a[5],"cutoff_printed":a[6],
                       "sensitivity_pct":float(a[7]),"specificity_pct":float(a[8]),"youden":float(a[9])}
    z=doc.find(".//fig[@id='F4']")
    assert "ROC analysis of T2WI, DWI, and T2WI + DWI" in norm(z)
    assert [len(a) for a in values.values()]==[5,5,5] and len(tables)==3
    keys=("T2WI","DWI","T2WI + DWI")
    return keys, [values[k] for k in keys], tables


def wins_n2(pos,neg):
    return sum(p*(2*sum(neg[:i])+neg[i]) for i,p in enumerate(pos))


def cum(pos,neg):
    z=[(0,0)]
    for p,n in zip(pos[::-1],neg[::-1]):
        z.append((z[-1][0]+n,z[-1][1]+p))
    return z


def beta(A,n):
    s=A*n
    return [float(betaincinv(s,n-s+1,.025)),float(betaincinv(s+1,n-s,.975))]


def inferences(pos,neg):
    P,N=sum(pos),sum(neg)
    n=P+N
    A=wins_n2(pos,neg)/(2*P*N)
    # Cochran–Armitage scores 1..5, with the published magnitude convention.
    X=sum((i+1)*(p+q) for i,(p,q) in enumerate(zip(pos,neg)))
    XX=sum((i+1)**2*(p+q) for i,(p,q) in enumerate(zip(pos,neg)))
    Y=sum((i+1)*p for i,p in enumerate(pos))
    T=(Y-P*X/n)/sqrt(P*N/n**2*(XX-X*X/n))
    q1=A/(2-A)
    q2=2*A*A/(1+A)
    sehm=sqrt((A*(1-A)+(P-1)*(q1-A*A)+(N-1)*(q2-A*A))/(P*N))
    # DeLong independent-sextant benchmark. Scaled influence values keep all
    # paired optimization objectives integers.
    V=[2*sum(neg[:i])+q for i,q in enumerate(neg)]
    W=[2*sum(pos[i+1:])+p for i,p in enumerate(pos)]
    se=sqrt(variance([x/(2*N) for x,k in zip(V,pos) for _ in range(k)])/P
            +variance([x/(2*P) for x,k in zip(W,neg) for _ in range(k)])/N)
    tp=sum(pos[2:]);fp=sum(neg[2:])
    return {
      "rank_numerator_wins_plus_half_ties":wins_n2(pos,neg)/2,
      "auc":A, "negative_positive": [N,P], "ROC_corners_FP_TP":cum(pos,neg),
      "trend_Z_magnitude":T, "Hanley_McNeil_SE":sehm,
      "fractional_beta_total_sextants":beta(A,n),
      "95pct_wald_using_Hanley_McNeil": [A-1.96*sehm,A+1.96*sehm],
      "naive_independent_sextant_DeLong_SE":se,
      "95pct_naive_independent_sextant_DeLong":[A-1.96*se,A+1.96*se],
      "score_ge3_or_five_bin_3_FPR_TPR":[fp,tp],
      "score_ge3_or_five_bin_3_sensitivity_specificity":[tp/P,1-fp/N],
      "score_ge3_or_five_bin_3_youden":tp/P-fp/N,
      "scaled_DeLong_pos_neg_components":[V,W]
    }


def lin_int(cost,A,lo,hi):
    cost=np.asarray(cost,dtype=np.int64)
    ans=[]
    for z in (1,-1):
        sol=milp(z*cost, integrality=np.ones(25,dtype=int), bounds=Bounds(0,np.inf),
                 constraints=LinearConstraint(A,lo,hi),
                 options={"mip_rel_gap":0.0})
        assert sol.success and sol.mip_gap==0.0,sol.message
        x=np.rint(sol.x).astype(int)
        assert np.max(np.abs(sol.x-x))<1e-6
        assert np.all((A@x>=lo) & (A@x<=hi))
        assert abs(sol.fun-z*int(np.dot(cost,x)))<1e-3
        ans.append((int(np.dot(cost,x)),x))
    return ans


def pix_counts(n, a0, a1, marker):
    # All possible counts whose projected point can fall within the marker's
    # window for at least one axis calibration in the indicated intervals.
    v=[k for k in range(n+1)
       if ((n-k)*a0[0]+k*a1[0])/n <= marker[1] and
          ((n-k)*a0[1]+k*a1[1])/n >= marker[0]]
    return min(v),max(v)


def graph(marg, P, N, base_2wins, windows):
    bn=[];bp=[]
    for x,y in windows:
        bn.append(pix_counts(N,*AXES["x"],x))
        bp.append(pix_counts(P,*AXES["y"],y))
    A=np.vstack([M0,M1])
    per_status=[]
    for j,lim in enumerate([bp,bn]):
        known=np.concatenate([x[j] for x in marg])
        boardlo=np.concatenate([known,[l for l,h in lim]])
        boardhi=np.concatenate([known,[h for l,h in lim]])
        # Within a two-score bin, breaking ties changes twice the AUC U
        # numerator by P_upper*N_bin - N_upper*P_bin. No cross-bin change.
        costs=[int(marg[2][1-j][BIN(i+k)])*(1-2*j) if (i+k)%2==0 and i+k>2 else 0
               for i,k in CELLS]
        per_status.append(lin_int(costs,A,boardlo,boardhi))
    ends=[]
    for i in (0,1):
        sol=[q[i] for q in per_status]
        delta=sum(y[0] for y in sol)
        ends.append({"raw_AUC":(base_2wins+delta)/(2*P*N),
                     "delta_twice_wins":delta,
                     "purely_aggregate_extreme":True})
    return {"pixel_windows_x_y":windows,
            "raw_cutoffs":CUTS,
            "unconstrained_integer_window_FP":bn,"unconstrained_integer_window_TP":bp,
            "raw_AUC_min_max_under_all_margins":[u["raw_AUC"] for u in ends],
            "integer_extreme_Witness_matrices":ends}


def paired(marg, r, a, b, P,N):
    delta=r[b]["auc"]-r[a]["auc"]
    results=[]
    for o,(n,opp) in enumerate(((P,N),(N,P))):
        w=[]
        for i,j in CELLS:
            ind=(i-1,j-1,BIN(i+j))
            z=r[b]["scaled_DeLong_pos_neg_components"][o][ind[b]]-r[a]["scaled_DeLong_pos_neg_components"][o][ind[a]]
            w.append(z*z)
        y=np.concatenate([v[o] for v in marg])
        lim=lin_int(w,M0,y,y)
        results.append([(x/(2*opp)**2-n*delta*delta)/(n*(n-1)) for x,_ in lim])
    ans=[]
    for vc,vn in zip(*results):
        se=sqrt(vc+vn)
        ans.append({"SE":se,"P_two_sided":erfc(abs(delta)/(sqrt(2)*se))})
    return {"auc_b_minus_a":delta, "attainable_min_SE_max_SE":[x["SE"] for x in ans],
            "attainable_min_P_max_P":[x["P_two_sided"] for x in ans]}


def scored_example(marg, specimen, P,N, wide):
    # Fixed, feasible synthetic matrices. The result is a witness, not an
    # estimate, confidence band or universal bound for the ungrouped inference.
    columns={"DWI":lambda i,j:j,"raw_sum":lambda i,j:i+j,"sum_binned":lambda i,j:BIN(i+j)}
    masks=[np.array(specimen[i],dtype=int).ravel() for i in range(2)]
    for o,v in enumerate(masks):
        assert np.array_equal(M0@v,np.concatenate([g[o] for g in marg]))
        bound=wide["unconstrained_integer_window_TP" if o==0 else "unconstrained_integer_window_FP"]
        assert all(lo<=k<=hi for (lo,hi),k in zip(bound,M1@v))
    X={}
    for nm,col in columns.items():
        key=[col(i,j) for i,j in CELLS]
        freqs=[{z:sum(int(n) for k,n in zip(key,v) if k==z) for z in sorted(set(key))} for v in masks]
        vals=[[sum(y*(2*(q<z)+(q==z)) for q,y in freqs[1].items())/(2*N) for z in key],
              [sum(y*(2*(q>z)+(q==z)) for q,y in freqs[0].items())/(2*P) for z in key]]
        X[nm]=(vals,sum(x*int(y) for x,y in zip(vals[0],masks[0]))/P)
    out={}
    for nm in ("raw_sum","sum_binned"):
        d=X[nm][1]-X["DWI"][1]
        parts=[sum((a-b-d)**2*int(w) for a,b,w in zip(X[nm][0][j],X["DWI"][0][j],masks[j]))/(n*(n-1))
               for j,n in enumerate((P,N))]
        se=sqrt(sum(parts))
        out[nm]={"AUC":X[nm][1],"paired_naive_DeLong_P_two_sided_vs_DWI":erfc(abs(d)/(sqrt(2)*se))}
    return out


def normalized(value):
    # Stable machine-readable output across minor differences in special-function
    # library implementations.
    if isinstance(value,float):
        return float(f"{value:.13g}")
    if isinstance(value,dict):
        return {k:normalized(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [normalized(v) for v in value]
    return value


def patients(P_pos, N_pos):
    # 133 patients have six sectors each; histology-positive patients count 60.
    # A patient is classified positive by any MRI-positive sector at the grouped
    # cutoff; no additional relationship between sectors is imposed.
    res=[]
    for hit in range(61):
        for fp_case in range(74):
            for on_true_cases in range(N_pos+1):
                fp_neg=N_pos-on_true_cases
                if (P_pos>0 and hit==0) or not (hit<=P_pos+on_true_cases<=6*hit):
                    continue
                if not fp_case<=fp_neg<=6*fp_case:
                    continue
                # Allocate pathology-positive MRI-negative sectors. Every patient
                # in the analysis must be consistent with its histology status.
                fn=169-P_pos
                alivepositivemin=(60-hit)+max(0,hit-P_pos)
                if not alivepositivemin<=fn<=6*60-P_pos-on_true_cases:
                    continue
                # Each detected histology-positive patient lacking an MRI TP
                # needs an MRI FP slot and a distinct MRI-negative pathology TP.
                if max(0,hit-P_pos)>on_true_cases:
                    continue
                res.append((hit,fp_case))
                break
    return {"detected_histology_positive_min_max":[min(a for a,b in res),max(a for a,b in res)],
            "MRI_positive_histology_negative_min_max":[min(b for a,b in res),max(b for a,b in res)],
            "joint_minimum_MRI_positive_people":min(a+b for a,b in res),
            "minimum_true_patient_detections_at_100pct_specificity":min(a for a,b in res if b==0),
            "patient_level_cells_feasible":len(res)}


def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument("--source-dir",type=Path)
    args=pa.parse_args()
    with ThreadPoolExecutor(max_workers=2) as pool:
        x,b=pool.map(lambda n:get(n,args.source_dir),RAW)
    keys,v,T2=source(x)
    marg=[(np.array([p for k,p,n in a],dtype=int),np.array([n for k,p,n in a],dtype=int)) for a in v]
    P,N=169,629
    assert all(p.sum()==P and n.sum()==N for p,n in marg)
    r=[inferences(p.tolist(),n.tolist()) for p,n in marg]
    result={"Table1":dict(zip(keys,v)),"Table2":T2}
    for i,k in enumerate(keys):
        a,t=r[i],T2[k]
        assert round(a["auc"],3)==t["AUC"]
        assert round(a["Hanley_McNeil_SE"],3)==t["SD"]
        assert [round(y,3) for y in a["fractional_beta_total_sextants"]]==t["CI95_printed"]
        assert round(a["trend_Z_magnitude"],3)==(9.910,14.451,13.610)[i]
        assert [round(100*y,1) for y in a["score_ge3_or_five_bin_3_sensitivity_specificity"]]==[t["sensitivity_pct"],t["specificity_pct"]]
        assert round(a["score_ge3_or_five_bin_3_youden"],3)==t["youden"]
    result["metrics_recomputed"]=dict(zip(keys,r))
    result["fractional_beta_n_scan_80_through_3499_matching_all_six_rounded_limits"]=[
        n for n in range(80,3500) if all([round(y,3) for y in beta(a["auc"],n)]==T2[k]["CI95_printed"] for a,k in zip(r,keys))]
    im=Image.open(BytesIO(b)).convert("L")
    assert im.size==(599,586)
    result["figure4"]={"axis_pixel_intervals":AXES}
    for key,win in (("full_printed_triangle_footprints",FOOTPRINT),("narrower_marker_windows",CENTER)):
        hit=[sum(im.getpixel((x,y))<95 for x in range(a,b+1) for y in range(c,d+1)) for (a,b),(c,d) in win]
        assert all(a>=40 for a in hit)
        z=graph(marg,P,N,wins_n2(*marg[-1]),win)
        z["dark_pixels_in_user_visible_triangle_windows"]=hit
        assert z["raw_AUC_min_max_under_all_margins"][0] > 0.7495
        result["figure4"][key]=z
    result["paired_DeLong_independent_sextant_sensitivity"]={
        "sum_bins_minus_T2WI":paired(marg,r,0,2,P,N),
        "sum_bins_minus_DWI":paired(marg,r,1,2,P,N),
        "DWI_minus_T2WI":paired(marg,r,0,1,P,N)
    }
    result["either_score_ge3_extra_over_sum_ge5_margins_only"]=[
      [x[0] for x in lin_int([int(max(i,j)==3 and min(i,j)==1) for i,j in CELLS],M0,
                   np.concatenate([m[z] for m in marg]),np.concatenate([m[z] for m in marg]))]
       for z in (0,1)]
    result["figure4"]["two_fixed_synthetic_unclustered_example_allocations"]=[
        scored_example(marg,q,P,N,result["figure4"]["full_printed_triangle_footprints"]) for q in DERIVED_EXAMPLES]
    result["patient_rule_any_positive_sextant"]=patients(91,68)
    print(json.dumps(normalized(result),ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
