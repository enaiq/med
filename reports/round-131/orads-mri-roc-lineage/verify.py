#!/usr/bin/env python3
"""From published aggregate O-RADS categories, ROC coordinates and operating rates."""
from fractions import Fraction as F
from itertools import product
from math import erfc, exp, sqrt
from statistics import median, variance
import json

P, N = 86, 84
B_PAPER = (16,51,6,11)
M_PAPER = (0,10,41,35)
POOLED = tuple(a+b for a,b in zip(B_PAPER,M_PAPER))
G = P*N
Z95 = 1.959963984540054

def rounded(v,s,dp):
    z=F(s)
    h=F(1,2*10**dp)
    return z-h<=v<z+h

def rank2(b,m):
    prefix=0; score=0
    for bn,mn in zip(b,m):
        score+=mn*(2*prefix+bn)
        prefix+=bn
    return score

def auc(b,m):
    return F(rank2(b,m),2*sum(b)*sum(m))

def tied_sd(pooled,p,n):
    t=p+n
    v=F(p*n,12)*(t+1-F(sum(x**3-x for x in pooled),t*(t-1)))
    return sqrt(v)

def rank_z(b,m,correction=0.):
    all_=tuple(x+y for x,y in zip(b,m))
    p,n=sum(m),sum(b)
    u=rank2(b,m)/2
    return (u-p*n/2-correction)/tied_sd(all_,p,n)

def delong_ci_as_if_same_group_ordinal(b,m):
    n,p=sum(b),sum(m)
    # Placement groups repeat a scalar by an aggregate frequency. No individual inputs.
    vh=[(sum(b[:i])+b[i]/2)/n for i,w in enumerate(m) for _ in range(w)]
    vb=[(sum(m[i+1:])+m[i]/2)/p for i,w in enumerate(b) for _ in range(w)]
    s=sqrt(variance(vh)/p+variance(vb)/n)
    a=float(auc(b,m))
    return {"placement_SE":s,"Wald95":[a-Z95*s,a+Z95*s]}

def rate(n,s):
    return [i for i in range(n+1) if rounded(F(i,n),s,3)]

def zhang_record(b,m):
    z=rank_z(b,m)
    return {"benign_scores_2_to_5":b,"malignant_endpoint_scores_2_to_5":m,
            "common_pool_score_counts":tuple(x+y for x,y in zip(b,m)),
            "p_and_n":[sum(m),sum(b)],"2U":rank2(b,m),"U":rank2(b,m)/2,
            "AUC":float(auc(b,m)), "TP_at_3p5":sum(m[2:]),"TN_at_3p5":sum(b[:2]),
            "se":float(F(sum(m[2:]),sum(m))), "sp":float(F(sum(b[:2]),sum(b))),
            "z_abs_no_continuity":z,"z_abs_half_continuity":rank_z(b,m,.5),
            "standard_two_sided_p_no_continuity":erfc(z/sqrt(2)),
            "ordinary_ordinal_DeLong_reference_not_method_id":delong_ci_as_if_same_group_ordinal(b,m)}

def zhang():
    a0=zhang_record(B_PAPER,M_PAPER)
    moves=[];sel=[]
    for i,j,k in product((2,3),(0,1),(2,3)):
        b=list(B_PAPER); m=list(M_PAPER)
        b[i]-=1;b[j]+=1;m[1]-=1;m[k]+=1
        a=auc(b,m)
        moves.append({"benign_score_change":[i+2,j+2],"malignant_score_change":[3,k+2],
                      "AUC":float(a),"matches_printed_AUC":rounded(a,".849",3)})
        if rounded(a,".849",3):sel.append((tuple(b),tuple(m)))
    assert len(sel)==1
    B,M=sel[0]
    a1=zhang_record(B,M)
    matches=[]; last=[]
    for m2,m4 in product(range(10),range(48)):
        m=(m2,9-m2,m4,77-m4)
        b=tuple(v-w for v,w in zip(POOLED,m))
        if min(m)<0 or min(b)<0:
            continue
        if rounded(auc(b,m),".849",3):
            o={"B":b,"M":m,"2U":rank2(b,m),"Z":rank_z(b,m)}
            matches.append(o)
            if rounded(o["Z"],"8.227",3):last.append(o)
    assert len(matches)==2 and len(last)==1 and (last[0]["B"],last[0]["M"])==(B,M)
    zsd=tied_sd(POOLED,P,N)
    zgrid=[u for u in range(2*G+1) if rounded((u/2-G/2)/zsd,"8.227",3)]
    assert zgrid==[12266]
    rows=[
        (50,85.0),(60,83.0),(70,82.0),(80,80.0),(90,78.589),
        (100,77.0),(110,76.0),(120,74.0),(130,72.536)]
    nominal=(47.5,252,221,16)
    def pred(axes,b,m,y):
        x0,x100,y0,y100=axes
        z=(y0-y)/(y0-y100)
        # Sampled rows lie between the class-5 and class-4+5 curve vertices.
        x5,y5=b[-1]/N,m[-1]/P
        x4,y4=sum(b[2:])/N,sum(m[2:])/P
        assert y5<=z<=y4
        return x0+(x100-x0)*(x5+(x4-x5)*(z-y5)/(y4-y5))
    def loss(axes,b,m):
        return median(abs(x-pred(axes,b,m,y)) for y,x in rows)
    axes_corners=[tuple(a+d for a,d in zip(nominal,v)) for v in product((-1,1),repeat=4)]
    raw0,raw1=loss(nominal,B_PAPER,M_PAPER),loss(nominal,B,M)
    eps0,eps1=[(min(vals),max(vals)) for vals in
        [[loss(a,*h) for a in axes_corners] for h in [(B_PAPER,M_PAPER),(B,M)]]]
    assert raw0>2 and raw1<.5 and eps0[0]>eps1[1]
    H=5.806/2
    hl=exp(-H)*(1+H+H*H/2+H**3/6)
    se0,sp0=F(77,86),F(68,84)
    se1,sp1=F(73,86),F(76,84)
    return {"paper_Table1":a0,"compatible_aggregate_variant":a1,
            "printed_Table2_rank_Z":-8.227,"printed_Table4_single_score":
            {"AUC":.849,"Sen":.895,"Spec":.810,"Youden":.705,"threshold":3.5,"CI":[.786,.912]},
            "printed_Table4_composite_at_point536":
            {"TP":73,"FN":13,"TN":76,"FP":8,"Youden":float(se1+sp1-1)},
            "all_one_in_each_class_move_candidates":moves,
            "preserving_combined_grade_counts_and_threshold_totals_compatible_AUC":matches,
            "preserving_combined_grade_counts_compatible_AUC_and_Z":last,
            "compatible_doubled_U_from_rank_Z_given_combined_grade_counts":zgrid,
            "chart_check":{"native_image_demo_dimensions":[1040,263],
              "sampled_y_and_contrast_center_x":rows,"approx_axes_x0_x100_y0_y100":nominal,
              "median_abs_horizontal_error_px_table1_candidate":[raw0,raw1],
              "axis_corner_perturbation_px":1,"axis_corner_median_error_range_raw":eps0,
              "axis_corner_median_error_range_alternate":eps1,
              "predictions_at_centers":[[y,x,pred(nominal,B_PAPER,M_PAPER,y),pred(nominal,B,M,y)] for y,x in rows]},
            "fixed_cutpoint_categorical_NRI_if_exact_same_cases":float(se1-se0+sp1-sp0),
            "paper_NRI_unspecified_rule":.408,"Hosmer_Lemeshow_df8_chi2p":hl}

def li_op(tp,tn,p,n):
    f=F
    return (100*f(tp,p),100*f(tn,n),100*f(tp+tn,p+n),100*f(tp,tp+n-tn),
            100*f(tn,tn+p-tp),(f(tp,p)+f(tn,n))/2)

def delong_binary_down_only(p,n,tp_reduced,tn_added):
    # For a binary score, placement difference equals half the score change
    # plus a class-constant. Each nonzero change is -1 for positives and +1
    # for negatives, when the only move is a downgrade.
    r,s=F(tp_reduced,p),F(tn_added,n)
    v=float((r*(1-r)/F(p-1)+s*(1-s)/F(n-1))/4)
    delta=float((s-r)/2)
    z=delta/sqrt(v)
    return {"delta_auc":delta,"variance":v,"z":z,"p_two_sided":erfc(abs(z)/sqrt(2))}

def li():
    cases=[
      ("overall",[144,86],[141,60],[140,79],
       ["97.9","69.8","87.4","84.4","95.2",".838"],
       ["97.2","91.9","95.2","95.2","95.2",".945"],"<.001"),
      ("premenopausal",[79,53],[77,35],[76,48],
       ["97.5","66.1","84.8","81.1","94.6",".818"],
       ["96.2","90.6","93.9","93.8","94.1",".934"],"<.001"),
      ("postmenopausal",[65,33],[64,25],[64,31],
       ["98.5","75.8","90.8","88.9","96.2",".871"],
       ["98.5","93.9","98.0","97.0","96.9",".962"],".008")]
    res=[]; errors=[]
    for name,(p,n),base,opt,pr0,pr1,cmp in cases:
        o=[]
        for role,(tp,tn),printed in [("before",base,pr0),("after",opt,pr1)]:
            q=li_op(tp,tn,p,n)
            flags=[rounded(v,s,3 if j==5 else 1) for j,(v,s) in enumerate(zip(q,printed))]
            o.append({"stage":role,"TP_TN":[tp,tn],"metrics_reconstructed":list(map(float,q)),
                      "printed_Se_Sp_ACC_PPV_NPV_AUC":printed,"rounds_to_printed":flags})
            for j,c in enumerate(flags):
                if not c:errors.append((name,role,j))
        # Re-enumerate the hidden denominators using both stages. Omit only the
        # explicitly tested conflicting column for the two diagnosed rows.
        opt_sets=[]
        base_sets=[]
        for pn in range(1,p+n):
            nn=p+n-pn
            def half_for_stage(target,omit):
                rows=[]
                for t in range(1,pn+1):
                    if not rounded(100*F(t,pn),target[0],1): continue
                    for u in range(1,nn+1):
                        m=li_op(t,u,pn,nn)
                        if all(j in omit or rounded(v,s,3 if j==5 else 1)
                               for j,(v,s) in enumerate(zip(m,target))):
                            rows.append((t,u))
                return rows
            obase=half_for_stage(pr0,{1} if name=="premenopausal" else set())
            oopt=half_for_stage(pr1,{2} if name=="postmenopausal" else set())
            if obase and oopt:
                base_sets += [(pn,nn,t,u) for t,u in obase]
                opt_sets += [(pn,nn,t,u) for t,u in oopt]
        assert base_sets==[(p,n,*base)] and opt_sets==[(p,n,*opt)]
        r=delong_binary_down_only(p,n,base[0]-opt[0],opt[1]-base[1])
        assert r["p_two_sided"]<.001 if cmp=="<.001" else rounded(r["p_two_sided"],cmp,3)
        res.append({"stratum":name,"p_and_n":[p,n],"rows":o,
                    "DeLong_binary_if_only_downgrades":r,"printed_DeLong_p":cmp,
                    "exhaustive_common_denominator_and_threshold_rows_after_omitting_two_conflicting_cells":{
                        "tuple_order":["P","N","TP","TN"],
                        "before":base_sets,"after":opt_sets}})
    assert errors==[("premenopausal","before",1),("postmenopausal","after",2)]
    ob=(60,22,4);om=(3,35,106)
    assert sum(ob)==86 and sum(om)==144 and sum(om[1:])==141
    tp4,tn4=34,20
    f=li_op(tp4,tn4,35,22)
    for v,s in zip(f[:3],("97.1","90.9","94.7")):
        assert rounded(v,s,1)
    return {"Table2":res,"conditional_original_ordinal_B_3_to_5":ob,
            "conditional_original_ordinal_M_3_to_5":om,
            "conditional_original_ordinal_auc":float(auc(ob,om)),
            "threshold_only_original_auc":float(li_op(141,60,144,86)[-1]),
            "within_grade4_Cart_TP_TN":[34,20],"whole_if_transferred_only_4":[106+34,60+20],
            "whole_printed_from_table2_reconstructed":[140,79],
            "whole_accuracy_if_transferred_only_4":float(F(220,230))}

def jama():
    # JAMA 2020 Table3: patients. Score 1 is split by extra-adnexal suspicion.
    p2to5=[2,12,60,119]; n2to5=[569,201,62,14]
    ap,an=10,3
    bp,bn=0,78
    truep=sum(p2to5[2:])+ap
    truen=sum(n2to5[:2])+bn
    allp=sum(p2to5)+ap+bp
    alln=sum(n2to5)+an+bn
    assert (truep,truen,allp,alln)==(189,848,203,927)
    return {"TP_TN_P_N_population":[truep,truen,allp,alln],
            "se":float(F(truep,allp)),"sp":float(F(truen,alln)),
            "grade4_endpoint":[60,122],"grade5_endpoint":[119,133]}

out={"Zhang_2025_score":zhang(),"Li_2024_score":li(),"JAMA_2020_threshold_control":jama()}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
