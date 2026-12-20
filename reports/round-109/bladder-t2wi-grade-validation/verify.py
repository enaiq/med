#!/usr/bin/env python3
"""Replay printed aggregate counts. Optional --fig2 compares a local publisher PNG byte-for-byte by digest."""
import argparse
import hashlib
import itertools
import json
import math
from statistics import mean, variance
from fractions import Fraction
from pathlib import Path

# p.128 Table 2: age(mean, SD); male/female by lesion, diameter by lesion;
# single/multiple patients and histological grades (high, low) by lesion.
COHORTS = {
    "train": {"patients":81, "lesions":109, "grade":[46,63],
              "age":[64.39,11.20], "sex":[99,10], "size":[79,30], "multiplicity":[63,18]},
    "internal": {"patients":42, "lesions":47, "grade":[20,27],
                 "age":[68.96,10.70], "sex":[38,9], "size":[30,17], "multiplicity":[34,8]},
    "external": {"patients":54, "lesions":55, "grade":[45,10],
                 "age":[62.82,13.30], "sex":[47,8], "size":[12,43], "multiplicity":[53,1]}
}
# Table 3 entry order: AUC thousandths, and accuracy/sensitivity/specificity tenths of a percent.
PUBLISHED = {
    "train": {"auc":863, "rates":[839,794,880], "ci":[[785,893],[673,885],[796,939]]},
    "internal": {"auc":856, "rates":[809,778,828], "ci":[[696,921],[659,897],[720,936]]},
    "external": {"auc":814, "rates":[782,773,818], "ci":[[673,891],[662,883],[716,920]]}
}
# x0,x1,y0,y1: read the centers of the two endpoints of each full plotted ROC.
# 0-based native image pixels, y increases down. Match sustained horizontal/vertical strokes.
PIXEL = {
    "internal": {"box":[575,990,25,297], "axes":[598.5,978.5,318.5,32.5],
                 "centers25":{"x":[598.5,610.5,624.5,663.5,729.5,743.5,795.5],
                            "y":[255.5,175.5,144.5,96.5,80.5,65.5,32.5]}},
    "external": {"box":[1095,1515,25,297], "axes":[1117.5,1497.5,318.5,33.5],
                 "centers25":{"x":[1117.5,1152.0,1186.5,1290.5,1324.5,1359.5,1394.5,1429.5,1463.5],
                            "y":[150.5,124.5,99.0,92.5,85.5,72.5,59.5,40.5,33.5]}}
}
PNG_BYTES = 375466
PNG_SHA256 = "a84baa72dced9cef99497f95669ed16ac6a503651b731c6825ef51bb6d66efee"

def matches(k, n, displayed):
    # Inclusive precision interval (also permits either rounding rule at exactly half a unit).
    return n > 0 and abs(2000*k - 2*displayed*n) <= n

def matrices(n, rates):
    ar, sr, cr = rates
    accs = [k for k in range(n+1) if matches(k,n,ar)]
    both = []
    for p in range(1,n):
        q = n-p
        for tp in (k for k in range(p+1) if matches(k,p,sr)):
            for tn in (k for k in range(q+1) if matches(k,q,cr)):
                both.append([p,q,tp,tn, tp+tn in accs])
    return {"compatible_correct_counts":accs,
            "sensitivity_and_specificity_matrices_P_N_TP_TN_accuracy_match":both,
            "all_three_matrices_P_N_TP_TN":[m[:4] for m in both if m[4]]}

def margins(n, ng, rates):
    return {name:{"rate_numerators_compatible_counts_ACC_SEN_SPE":[
                     [k for k in range(d+1) if matches(k,d,a)] for d,a in zip([n,p,q],rates)]}
            for name,(p,q) in (("high_positive",ng),("low_positive",ng[::-1]))}

def rounded_wald(num,den,n_for_se):
    p=num/den
    half=1.96*math.sqrt(p*(1-p)/n_for_se)
    return [round(100*(p-half),7),round(100*(p+half),7)]

def ci_replay(n,p,q,tp,tn):
    pairs=[(tp+tn,n),(tp,p),(tn,q)]
    return {
        "using_all_lesions":[rounded_wald(s,d,n) for s,d in pairs],
        "using_each_rate_denominator":[rounded_wald(s,d,d) for s,d in pairs],
    }

def grid_score(v,lo,hi,d):
    ix=[round(d*(a-lo)/(hi-lo)) for a in v]
    err=[abs(a-(lo+(hi-lo)*k/d)) for a,k in zip(v,ix)]
    return ix,max(err)

def grid_run(g,centers,p,q):
    x0,x1,y0,y1=g
    x,xe=grid_score(centers["x"],x0,x1,q)
    y,ye=grid_score(centers["y"],y0,y1,p)
    return {"x_FP":x,"y_TP":y,"max_x_px":round(xe,7),"max_y_px":round(ye,7)}

def score_staircase(g,v,n):
    return [[p, n-p] for p in range(1,n) if max(
            grid_run(g,v,p,n-p)["max_x_px"], grid_run(g,v,p,n-p)["max_y_px"])<=2.5]

def path_area(p,q,x,y):
    assert len(x)==len(y) and x[0]==0 and y[-1]==p
    assert all(a<b for a,b in zip(x,x[1:])) and all(a<b for a,b in zip(y,y[1:]))
    return sum((b-a)*k for a,b,k in zip(x,x[1:]+[q],y))

def two_sided_norm(z):
    return math.erfc(abs(z)/math.sqrt(2))


def delong(p,q,x,y):
    # Each positive between adjacent vertical endpoints outranks all q-xj negatives below.
    # Each negative between adjacent horizontal endpoints is outranked by yj positives above.
    u=[]; w=[]; prev=0
    for j,(xj,yj) in enumerate(zip(x,y)):
        u.extend([Fraction(q-xj,q)]*(yj-prev))
        w.extend([Fraction(yj,p)]*((x[j+1] if j+1<len(x) else q)-xj))
        prev=yj
    assert len(u)==p and len(w)==q and mean(u)==mean(w)
    a=variance(u)/p
    b=variance(w)/q
    return mean(u),a,b


def score_label_reallocation(p,q,x,y,nflip,fp_threshold,tp_threshold):
    # Synthetic order consistent with the plotted pure steps: 1=positive, 0=negative.
    # Reallocate the minimum number of negatives to positives, retain order & threshold.
    order=[]
    prior=0
    for j,(xj,yj) in enumerate(zip(x,y)):
        order.extend([True]*(yj-prior))
        order.extend([False]*((x[j+1] if j+1<len(x) else q)-xj))
        prior=yj
    assert len(order)==p+q and sum(order)==p
    cut=fp_threshold+tp_threshold
    assert sum(order[:cut])==tp_threshold
    data=[]
    for ix in itertools.combinations([i for i,y in enumerate(order) if not y],nflip):
        arr=[yes or i in ix for i,yes in enumerate(order)]
        wins=seen=0
        for label in arr:
            if label: seen+=1
            else: wins+=seen
        pp=p+nflip; qq=q-nflip; tp=sum(arr[:cut]); fp=cut-tp; tn=qq-fp
        data.append([Fraction(wins,pp*qq),Fraction(tp,pp),Fraction(tn,qq),Fraction(tp+tn,pp+qq)])
    return {"scenarios":len(data),"bounds_AUC_SEN_SPE_ACC":[
        [round(float(min(x)),10),round(float(max(x)),10)] for x in zip(*data)]}

def groups(xs):
    out=[]
    for x in xs:
        if not out or x>out[-1][-1]+1: out.append([x])
        else: out[-1].append(x)
    return out

def extracted_centers(im,box,s):
    import numpy as np
    x0,x1,y0,y1=box
    rr,gg,bb=im[y0:y1,x0:x1,:].transpose(2,0,1)
    mask=(rr-gg>=s)&(rr-bb>=s)&(gg<=209)&(bb<=209)
    def measured(rows, offset):
        good=[]
        for i,row in enumerate(rows):
            if any(len(g)>=8 for g in groups(np.flatnonzero(row).tolist())):
                good.append(i)
        return [(g[0]+g[-1])/2+offset for g in groups(good)]
    return {"x":measured(mask.T,x0),"y":measured(mask,y0)[::-1]}

def confirm_png(path,out):
    import io
    import numpy as np
    from PIL import Image
    b=path.read_bytes()
    if len(b)!=PNG_BYTES or hashlib.sha256(b).hexdigest()!=PNG_SHA256:
        raise ValueError("Use the native publisher Fig. 2 PNG with the recorded file digest.")
    im=np.asarray(Image.open(io.BytesIO(b)).convert("RGB"),dtype=np.int16)
    assert im.shape==(414,2067,3)
    for key,layout in PIXEL.items():
        axes=layout["axes"]
        data=out[key]["ROC"]
        pos,neg=data["grid_margins"]
        reference=data["grid_expected"]
        allruns=[]
        for threshold in [20,25,30]:
            coords=extracted_centers(im,layout["box"],threshold)
            if threshold==25:
                assert coords==layout["centers25"],(key,coords)
            at=grid_run(axes,coords,pos,neg)
            assert at["x_FP"]==reference["x_FP"] and at["y_TP"]==reference["y_TP"],(key,threshold,coords,at)
            assert score_staircase(axes,coords,pos+neg)==[[pos,neg]],(key,threshold)
            for jitter in itertools.product([-1,0,1],repeat=4):
                shifted=[a+j for a,j in zip(axes,jitter)]
                shifted_result=grid_run(shifted,coords,pos,neg)
                assert shifted_result["x_FP"]==reference["x_FP"] and shifted_result["y_TP"]==reference["y_TP"]
                allruns.append(max(shifted_result["max_x_px"],shifted_result["max_y_px"]))
        print(key + " image: 3 masks, 243 axis variants; max fitting pixel deviation "
              + str(round(max(allruns),5)), file=__import__("sys").stderr)

def baseline():
    from scipy.stats import chi2_contingency,fisher_exact,ttest_ind_from_stats
    a=COHORTS["train"]; b=COHORTS["internal"]
    cont={}
    for label,stats in {"sex":[3.055,.108],"size":[1.166,.342],"multiplicity":[.167,.817]}.items():
        tab=[a[label],b[label]]
        chi=chi2_contingency(tab,correction=False)
        cont[label]={"printed":stats,"pearson_chi2":round(float(chi.statistic),9),
                     "pearson_p":round(float(chi.pvalue),9),"two_sided_fisher_p":round(float(fisher_exact(tab).pvalue),9)}
    age={}
    for unit in ["patients","lesions"]:
        r=ttest_ind_from_stats(*a["age"],a[unit],*b["age"],b[unit],equal_var=True)
        extremes=[]
        for off in itertools.product([-.005,.005],repeat=4):
            x,s=[z+d for z,d in zip(a["age"],off[:2])]
            y,t=[z+d for z,d in zip(b["age"],off[2:])]
            extremes.append(abs(float(ttest_ind_from_stats(x,s,a[unit],y,t,b[unit],equal_var=True).statistic)))
        age[unit]={"t":round(abs(float(r.statistic)),9),"p":round(float(r.pvalue),9),
                   "range_using_print_precision":[round(min(extremes),9),round(max(extremes),9)]}
    return {"age_rounded_inputs_printed_t_p":[2.366,.019],
            "age_conditional_single_pool_equal_variance":age,
            "train_internal_baselines":cont}

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fig2",type=Path)
    cli.add_argument("--paper-pdf",type=Path)
    args=cli.parse_args()
    if args.paper_pdf:
        b=args.paper_pdf.read_bytes()
        assert len(b)==3869353 and hashlib.sha256(b).hexdigest()=="d48baee9e28580bf1963a8706f8097bda0f23a40f09629f64a8f0632df6feee3"
    result={}
    shifts={}
    for key,c in COHORTS.items():
        pr=PUBLISHED[key]; n=c["lesions"]; pa=c["patients"]; m=matrices(n,pr["rates"])
        result[key]={"published_margins_high_low":c["grade"],"published_total_patients_lesions":[pa,n],
                     "published_metrics":pr,"lesion_count_matrix_search":m,
                     "patient_count_matrix_search":matrices(pa,pr["rates"]),
                     "matrix_search_fixed_grade_margins":margins(n,c["grade"],pr["rates"])}
        if key=="train":
            assert not m["compatible_correct_counts"]
            continue
        exact=m["all_three_matrices_P_N_TP_TN"]
        assert len(exact)==1 and not result[key]["patient_count_matrix_search"]["all_three_matrices_P_N_TP_TN"]
        p,q,tp,tn=exact[0]; xcut=q-tn
        # One red ROC step model. Compare the printed grading margins in both possible orientations.
        gg=PIXEL[key]; a=gg["axes"]; cc=gg["centers25"]
        px=grid_run(a,cc,p,q)
        assert score_staircase(a,cc,n)==[[p,q]]
        auc_n=path_area(p,q,px["x_FP"],px["y_TP"])
        assert matches(auc_n,p*q,pr["auc"])
        assert (xcut,tp) in list(zip(px["x_FP"],px["y_TP"]))
        vals=ci_replay(n,p,q,tp,tn)
        assert [[round(10*k) for k in x] for x in vals["using_all_lesions"]]==pr["ci"]
        p_print,q_print=c["grade"]
        result[key]["ROC"]={"grid_margins":[p,q],"centers25":cc,"axes_px":a,
              "grid_expected":px,"grid_enum_sub_2p5px_matching_all_cutoffs":score_staircase(a,cc,n),
              "table2_high_as_positive":grid_run(a,cc,p_print,q_print),
              "table2_low_as_positive":grid_run(a,cc,q_print,p_print),
              "auc_concordant_pairs":auc_n,"auc_all_pairs":p*q,"recovered_auc":round(auc_n/(p*q),10),
              "operating_point_FP_TP":[xcut,tp]}
        result[key]["ci_percent"]=vals
        shifts[key]=score_label_reallocation(p,q,px["x_FP"],px["y_TP"],p_print-p,xcut,tp)
    replay={}
    for key in PIXEL:
        g=result[key]["ROC"]; se=g["grid_expected"]
        p,q=g["grid_margins"]
        replay[key]=delong(p,q,se["x_FP"],se["y_TP"])
        assert replay[key][0]==Fraction(g["auc_concordant_pairs"],g["auc_all_pairs"])
    ai,vi1,vi0=replay["internal"]; ae,ve1,ve0=replay["external"]
    sed=math.sqrt(vi1+vi0+ve1+ve0)
    z=(ai-ae)/sed
    result["ordinary_independent_lesion_DeLong"]={
        "from_each_step_curve":{k:{"auc":round(float(a),10),"v_positive":round(float(v1),11),
                                  "v_negative":round(float(v0),11),"se":round(math.sqrt(v1+v0),11)}
                                for k,(a,v1,v0) in replay.items()},
        "difference":round(float(ai-ae),11),"difference_se":round(sed,11),
        "Z":round(z,10),"two_sided_P":round(two_sided_norm(z),10),
        "printed_Z_P":[.905,.365],"printed_Z_given_standard_normal_P":round(two_sided_norm(.905),10)
    }
    result["same_records_fixed_score_minimum_grade_changes_sensitivity"]=shifts
    result["site1_patient_partition"]={
        "published_unique_site1":115,
        "training_or_internal_memberships":81+42,
        "minimum_common_people_if_groups_are_site1_subsets":81+42-115,
        "test_lesions_from_common_people_if_multiplicity_is_global_and_counts_valid":47-34,
        "test_min_lesions_if_all_multiplicity_is_within_part":34+2*8,
    }
    result["source_baseline_crosschecks"]=baseline()
    if args.fig2: confirm_png(args.fig2,result)
    print(json.dumps(result, indent=2, ensure_ascii=False,sort_keys=True))

if __name__=="__main__":
    main()
