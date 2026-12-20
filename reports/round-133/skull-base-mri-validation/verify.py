#!/usr/bin/env python3
"""Offline reproduction of published group summaries and chart-scale coordinates."""
import json
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, sqrt, isclose
from scipy.stats import chi2_contingency, fisher_exact

def clipped(values,rule):
    return (min(values),max(values))

def printed(x,target,places):
    a=F(target)
    h=F(1,2*10**places)
    return a-h<=x<a+h

def cm_results():
    blocks=[("clinical_LDA",(6,2,10,21),[".69",".68",".91",".78",".31",".35"]),
            ("radiomics_LDA",(1,7,2,29),[".77",".94",".81",".86",".08",".09"]),
            ("fusion_LR",(6,2,1,30),[".92",".97",".94",".95",".75",".75"])]
    out=[]
    for name,(tn,fp,fn,tp),s in blocks:
        n=tn+fp+fn+tp
        P,N=tp+fn,tn+fp
        assert [n,P,N]==[39,31,8]
        acc=F(tn+tp,n)
        exp=F((tn+fp)*(tn+fn)+(tp+fn)*(tp+fp),n*n)
        mcc=(tp*tn-fn*fp)/sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
        v=(acc,F(tp,P),F(tp,tp+fp),F(2*tp,2*tp+fp+fn),(acc-exp)/(1-exp),mcc)
        out.append({"model":name,"TN_FP_FN_TP":(tn,fp,fn,tp),
            "quantity_order":["accuracy","recall","precision","binary_F1","Cohen_kappa","MCC"],
            "computed":[float(x) for x in v],"table_two_decimal":s,
            "ordinary_rounding_matches":[printed(x,y,2) for x,y in zip(v,s)],
            "non_chordoma_specificity":float(F(tn,N)),
            "proportion_test":n})
    assert sum(sum(q["ordinary_rounding_matches"]) for q in out)==16
    def acc_hits(text,d):
        return [k for k in range(40) if printed(F(k,39),text,d)]
    return {"figure2":out,"at_fixed_test_size_39_abstract_and_table_n_correct":{
        "abstract_87_percent":acc_hits(".87",2),"Table_2_dot92":acc_hits(".92",2)},
        "abstract_CI":[.86,.98],"Table_2_CI":[.826,.987],
        "positive_class":"chordoma (published 31:8 test margins)"}

def baseline():
    # Columns in print order: chondrosarcoma (44), chordoma (136).
    rows=[
      ("sex",[[26,18],[85,51]],".686"),("remove",[[39,5],[130,6]],".094"),
      ("boundary",[[42,2],[131,5]],".796"),("eccentric_centric",[[24,20],[81,55]],".558"),
      ("bone_destruction",[[36,8],[119,17]],".343"),("soft_tissue_mass",[[0,44],[2,134]],".419"),
      ("hardened_edge",[[42,2],[132,4]],".606"),("calcification",[[28,16],[108,28]],".034"),
      ("bone_fibrous_septum",[[30,14],[79,57]],"<.001"),
      ("enhancement_degree",[[1,6,37],[13,49,74]],".002"),
      ("enhancement_pattern",[[7,37,0],[10,125,1]],".209"),
      ("T1WI",[[4,40],[6,130]],".309"),("T2WI",[[3,41],[5,131]],".379"),
      ("hemorrhage",[[43,1],[136,0]],".078")]
    out=[]
    for key,A,p in rows:
        assert list(map(sum,A))==[44,136]
        chi,pear,df,_=chi2_contingency(A,correction=False)
        pp={"feature":key,"table":A,"printed_p":p,"pearson_chisq":float(chi),
            "df":int(df),"pearson_p":float(pear),
            "pearson_matches":bool(pear<.001) if p.startswith("<") else printed(float(pear),p,3)}
        if len(A[0])==2:
            chiY,pY,*_=chi2_contingency(A,correction=True)
            pp.update({"Fisher_two_sided":float(fisher_exact(A).pvalue),"Yates_p":float(pY)})
        out.append(pp)
    assert [x["feature"] for x in out if not x["pearson_matches"]]==["bone_fibrous_septum","T1WI"]
    perturb={}
    for method in ("Pearson","Fisher"):
        for d in range(14):
            cand=[]
            for offset in range(-d,d+1):
                a=14+offset
                for s in sorted({-(d-abs(offset)),d-abs(offset)}):
                    b=57+s
                    if not (0<=a<=44 and 0<=b<=136): continue
                    A=[[44-a,a],[136-b,b]]
                    p=chi2_contingency(A,correction=False)[1] if method=="Pearson" else fisher_exact(A).pvalue
                    if p<.001: cand.append({"new_septum_counts":(a,b),"p":float(p)})
            if cand:
                perturb[method]={"min_aggregate_cell_label_changes":d,"solutions":cand}
                break
    assert perturb["Pearson"]["min_aggregate_cell_label_changes"]==perturb["Fisher"]["min_aggregate_cell_label_changes"]==8
    return {"printed_table1_gender_model_features":out,
            "septum_minimum_count_gap_same_n_same_test":perturb,
            "without_edema_two_groups_zero_Fisher":1.0}

def phase_audit():
    # Conditional on 180 being the same patient set through the two methods sections.
    train,test=141,39
    seg_fold=180//5
    z=[]
    def rec(rem,prefix):
        if len(prefix)==4:
            if rem<=seg_fold:yield (*prefix,rem)
        else:
            for k in range(min(seg_fold,rem)+1):yield from rec(rem-k,(*prefix,k))
    for n in rec(test,()):
        z.append((test*test-sum(x*x for x in n),n))
    least=min(a for a,b in z)
    ex=sorted({tuple(sorted(b,reverse=True)) for a,b in z if a==least})
    assert least==216 and ex==[(36,3,0,0,0)]
    return {"claimed_proportions":"8:2","integer_split_printed":(train,test),
      "nominal_exact_split_of_180":(144,36),
      "printed_split_actual_proportions":(train/180,test/180),
      "overall_chordoma_chondrosarcoma":(136,44),"test_chordoma_chondrosarcoma":(31,8),
      "case_stratified_nominal_20pct":(27.2,8.8),"same_pool_equal_segmentation_fold_size":seg_fold,
      "min_other_eval_members_enter_segmentation_training_per_eval_ROI":test-seg_fold,
      "min_ordered_eval_person_to_other_eval_segmentation_exposures":least,"extremal_fold_occupancy":ex}

def delong_lattice():
    M,N=31,8
    k1=(19,21,24,26,28,29,30,31)
    k2=(13,21,21,26,28,29,29,30)
    def ap(k):
        return [sum(i<v for v in k) for i in range(M)]
    assert sum(k1)==sum(ap(k1))==208 and sum(k2)==sum(ap(k2))==197
    def span(a,b):
        x,y=sorted(a),sorted(b)
        return sum((i-j)**2 for i,j in zip(x,y)),sum((i-j)**2 for i,j in zip(x,reversed(y)))
    zz=[]
    for q in [i for i in range(M+1) if printed(F(i+215,M*N),".92",2)]:
        K=(q,29,31,31,31,31,31,31)
        for case,B,ztext in [("clinical_to_fusion",k1,"1.2275"),("radiomics_to_fusion",k2,"1.8646")]:
            D=sum(K)-sum(B)
            lP,hP=span(ap(B),ap(K))
            lN,hN=span(B,K)
            assert lP%2==hP%2==lN%2==hN%2==D%2
            cand=[]
            target=F(ztext)
            low=target-F(1,20000);hi=target+F(1,20000)
            for p,n in product(range(lP,hP+1,2),range(lN,hN+1,2)):
                v=(F(p)-F(D*D,M))/(M*(M-1)*N*N)+(F(n)-F(D*D,N))/(N*(N-1)*M*M)
                z2=F(D*D,(M*N)**2)/v
                zi=sqrt(float(z2))
                cand.append({"dS2_pos":p,"dS2_neg":n,"z":zi,
                             "eligible":low*low<=z2<hi*hi})
            ok=[x for x in cand if x["eligible"]]
            close=min(cand,key=lambda x:abs(x["z"]-float(target)))
            zz.append({"test":case,"q_covered_fusion_first_bin":q,"fusion_wins":sum(K),
                  "fusion_AUC":float(F(sum(K),M*N)),"printed_Z":ztext,
                  "delta_wins":D,"rank_difference_square_sum_ranges_under_reordering":[(lP,hP),(lN,hN)],
                  "eligible_pairs_on_superset_lattice":ok,"nearest_pair_on_superset_lattice":close})
    assert [(x["test"],x["q_covered_fusion_first_bin"]) for x in zz if x["eligible_pairs_on_superset_lattice"]]==[
        ("radiomics_to_fusion",13),("clinical_to_fusion",14)]
    # Raw native chart line centers have pixel-level uncertainty; this only checks grid alignment.
    axes=(93.,781.,605.,56.5)
    ys1=[267.5,232.5,180,144.5,109,91.5,74,56.5]
    ys2=[374,232.5,233,144.5,109,92,91,74]
    ys3=[None,91.5,56.5,56.5,56.5,56.5,56.5,56.5]
    def diff(k,ys):
        y0,y1=axes[2:];dy=y0-y1
        return [None if y is None else abs(y-(y0-dy*a/M)) for a,y in zip(k,ys)]
    sy={"clinical":{"counts":k1,"y_native_median":ys1,"distance_px":diff(k1,ys1)},
        "radiomics":{"counts":k2,"y_native_median_or_overlaid":ys2,"distance_px":diff(k2,ys2)},
        "fusion":{"counts":[None,29,31,31,31,31,31,31],"y_native_median_or_overlaid":ys3,
                   "distance_px":diff((0,29,31,31,31,31,31,31),ys3)}}
    assert max(x for y in sy.values() for x in y["distance_px"] if x is not None)<3
    return {"no_cross_class_ties_conditional":True,
      "dimension":(826,685),"axis_endpoints_approx":axes,
      "fixed_grid_bin_midpoints_x":(136,222,308,394,480,566,652,738),
      "Figure_1_y_trace":sy,"clinical_radiomics_U":(208,197),
      "clinical_radiomics_auc":[float(F(j,M*N)) for j in (208,197)],
      "two_sided_normal_p_from_printed_Z":[erfc(v/sqrt(2)) for v in (1.2275,1.8646)],
      "tests":zz}

def decisions():
    axes=(106.5,1343.5,603.,58.5)
    x0,x1,y0,y1=axes
    d=[]
    for x,clin,fus in [(1225,(367,369),(380,386)),(1227,(367,369),(384,390)),(1229,(367,369),(388,395))]:
        p=(x-x0)/(x1-x0)
        allp=[(x-l)/(r-l) for l,r in product((x0-2,x0+2),(x1-2,x1+2))]
        b=lambda k:(y0-k)/(y0-y1)
        delta=[(r-l)/(y0-y1) for l,r in product(clin,fus)]
        assert .06<min(allp)<max(allp)<.91 and min(delta)>0
        d.append({"native_column":x,"threshold_nominal":p,"threshold_under_2px_axis_bound":clipped(allp,None),
               "clinical_blue_y_band":clin,"fusion_orange_y_band":fus,
               "clinical_NB_mid_approx":b(sum(clin)/2),"fusion_NB_mid_approx":b(sum(fus)/2),
               "clinical_minus_fusion_geometry_NB_bounds":clipped(delta,None)})
    return {"dimension":(1370,956),"nominal_axes_x_0_x_1_y_0_y_1":axes,
            "published_threshold_interval":(.06,.91),"plot_samples":d}

def mcnemar_examples():
    def p(b,c):
        return F(2*sum(comb(b+c,j) for j in range(min(b,c)+1)),2**(b+c))
    return {name:[float(min(ps)),float(max(ps))] for name,ps in (
        ("clinical_accuracy_vs_fusion_same_39",[p(12-h,3-h) for h in range(4)]),
        ("radiomics_accuracy_vs_fusion_same_39_with_class_margins",[p(9-h,3-h) for h in range(1,4)]))}

out={"confusion_matrices_and_CI":cm_results(),"table1_baseline":baseline(),"segmenter_fence":phase_audit(),
     "roc_and_paired_delong_bound":delong_lattice(),"DCA_chart_scope":decisions(),"contrast_different_estimands":mcnemar_examples()}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
