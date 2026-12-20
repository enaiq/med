#!/usr/bin/env python3
"""Recompute published aggregate evidence only. No external lookups."""
import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import sqrt
from pathlib import Path

def r(x):
    return round(float(x),9)

def decimal_fraction(x):
    return Fraction(Decimal(str(x)))

def rounding_interval(x, decimals=2):
    t=decimal_fraction(x)
    d=Fraction(1,2*10**decimals)
    return t-d,t+d

def can_round(v,x,decimals=2):
    lo,hi=rounding_interval(x,decimals)
    return lo<=v<hi

def hits(point,n):
    return [k for k in range(n+1) if can_round(Fraction(100*k,n),point)]

def nearest(v,n):
    k=int(v*n+Fraction(1,2))
    return k,abs(v-Fraction(k,n))

def extent_error(v,n):
    return [100*float(nearest(x,n)[1]) for x in v]

def searchable_grid(v,lo,hi,tolerance_pp):
    return [n for n in range(lo,hi+1) if max(extent_error(v,n))<=tolerance_pp]

def visual(s, class_n):
    fig=s["fig4c"]
    coords=fig["coordinates"]
    xl,xr,yt,yb=(decimal_fraction(v) for v in coords["frame_xy"])
    xv=[(Fraction(a+b,2)-xl)/(xr-xl) for _,a,b in coords["vertical_x_bands_bottom_first"]]
    yv=[(yb-Fraction(a+b,2))/(yb-yt) for a,b in coords["horizontal_y_bands_bottom_first"]]
    assert len(xv)==len(yv)==7
    lo,hi=fig["denominator_search_integers_inclusive"]
    grid_sweep={}
    for t in fig["accepted_grid_tolerances_pp"]:
        p=searchable_grid(yv,lo,hi,t); n=searchable_grid(xv,lo,hi,t)
        grid_sweep[str(t)]={"sensitivity_grids":p,"false_positive_rate_grids":n,
                             "pairs_with_total_le_83":[[a,b] for a,b in product(p,n) if a+b<=sum(class_n)]}
    n_pos,n_neg=grid_sweep[str(fig["accepted_grid_tolerances_pp"][0])]["pairs_with_total_le_83"][0]
    assert [n_pos,n_neg]==[21,52]
    assert all(x["pairs_with_total_le_83"]==[[n_pos,n_neg]] for x in grid_sweep.values())
    xx=[0]+[nearest(v,n_neg)[0] for v in xv]+[n_neg]
    yy=[nearest(v,n_pos)[0] for v in yv]+[n_pos]
    numer=sum(d*(b-a) for d,a,b in zip(yy,xx,xx[1:]))
    auc=Fraction(numer,n_pos*n_neg)
    j,fp,tp=max((Fraction(t,n_pos)-Fraction(f,n_neg),f,t) for t,f in zip(yy,xx))
    assert can_round(auc,s["aggregates"]["main_model"]["auc"])
    assert can_round(j,s["aggregates"]["main_model"]["youden"])
    def fingerprints_if_forced_grid(n_p,n_n):
        vx=[0]+[nearest(v,n_n)[0] for v in xv]+[n_n]
        vy=[nearest(v,n_p)[0] for v in yv]+[n_p]
        A=Fraction(sum(d*(b-a) for d,a,b in zip(vy,vx,vx[1:])),n_p*n_n)
        J=max(Fraction(t,n_p)-Fraction(f,n_n) for t,f in zip(vy,vx))
        return {'auc':r(A),'maximum_youden':r(J)}
    g=s["aggregates"]["main_model"]
    return {
        "geometry_only_conditional_empirical_step_grid_search_tolerance_pp":grid_sweep,
        "mci_nc_minimal_grid":[n_pos,n_neg],
        "horizontal_plateau_starts_fp_counts":xx[:-1],
        "horizontal_plateau_heights_tp_counts":yy,
        "native_normalized_vertical_fpr":list(map(r,xv)),
        "native_normalized_horizontal_tpr":list(map(r,yv)),
        "maximum_center_residual_pp":{
            "geometry_x_at_52":r(max(extent_error(xv,n_neg))),
            "geometry_y_at_21":r(max(extent_error(yv,n_pos))),
            "geometry_x_at_published_57":r(max(extent_error(xv,class_n[1]))),
            "geometry_y_at_published_26":r(max(extent_error(yv,class_n[0])))
        },
        "empirical_step_area_num_den":[numer,n_pos*n_neg],"empirical_step_auc":r(auc),
        "summary_if_forced_onto_published_grid":fingerprints_if_forced_grid(*class_n),
        "best_j_fp_tp_tn":[fp,tp,n_neg-fp],"maximum_empirical_j":r(j),
        "best_j_sensitivity_specificity_pct":[r(Fraction(100*tp,n_pos)),r(Fraction(100*(n_neg-fp),n_neg))],
        "figure_best_minus_printed_specificity_pp":r(Fraction(100*(n_neg-fp),n_neg)-decimal_fraction(g["summary_roc_rates_percent"][1]))
    }

def table(s, class_n):
    rows=s["aggregates"]["table3_roc"]["rows"]
    assert len(rows)==16
    g=s["aggregates"]["main_model"]
    assert rows[-1][4:]==[g["youden"],*g["summary_roc_rates_percent"]]
    o=[]
    alt=[21,52]
    for name,auc,lower,upper,J,sen,spec in rows:
        intrinsic_j=(decimal_fraction(sen)+decimal_fraction(spec))/100-1
        possible_j=[intrinsic_j-Fraction(1,10000),intrinsic_j+Fraction(1,10000)]
        actual_j=rounding_interval(J)
        j_agrees=max(possible_j[0],actual_j[0])<min(possible_j[1],actual_j[1])
        o.append({
            "indicator":name,"published_auc":auc,
            "grid_counts_actual_class_n":[hits(sen,class_n[0]),hits(spec,class_n[1])],
            "grid_counts_swapped_class_n":[hits(sen,class_n[1]),hits(spec,class_n[0])],
            "grid_counts_candidate_21_52":[hits(sen,21),hits(spec,52)],
            "j_from_printed_rates":r(intrinsic_j),"j_printed":J,"youden_with_rounding_agrees":j_agrees
        })
    assert not any(any(z["grid_counts_actual_class_n"]) for z in o)
    fail=[x["indicator"] for x in o if not x["youden_with_rounding_agrees"]]
    assert fail==["Ne 右侧尾状核","组合"]
    grid_rank=[]
    lo,hi=s["fig4c"]["denominator_search_integers_inclusive"]
    for col,N,alt_n in zip((5,6),class_n,alt):
        vals=[decimal_fraction(row[col])/100 for row in rows]
        def mean_abs(n):
            x=extent_error(vals,n)
            return sum(x)/len(x)
        ranking=sorted((mean_abs(n),n) for n in range(lo,hi+1))
        min_error=ranking[0][0]
        grid_rank.append({"minimum_mae_pp":r(min_error),
                          "minimizing_grids":[n for e,n in ranking if abs(e-min_error)<1e-10],
                          "printed_denominator_mae_pp":r(mean_abs(N)),
                          "alternative_denominator_mae_pp":r(mean_abs(alt_n)),
                          "within_0_12_pp_of_alternative":sum(e<=.12 for e in extent_error(vals,alt_n)),
                          "max_distance_pp_of_alternative":r(max(extent_error(vals,alt_n)))})
    conf=g["paragraph_correct_counts"]
    return {
        "n_class_mci_nc":class_n,"matching_individual_rate_cells_on_printed_grid":0,
        "number_of_rate_cells":len(rows)*2,"j_consistent_rows":len(rows)-len(fail),"j_inconsistent_rows":fail,
        "per_indicator":o, "table_nearest_grid_diagnostic":grid_rank,
        "body_count_confusion_tp_fn_tn_fp":[conf[0],class_n[0]-conf[0],conf[1],class_n[1]-conf[1]],
        "body_count_sensitivity_specificity_pct":[r(Fraction(100*k,n)) for k,n in zip(conf,class_n)],
        "body_count_youden":r(sum(Fraction(k,n) for k,n in zip(conf,class_n))-1)
    }

def variance_cap(a,b,mean_lo,mean_hi,n):
    mu=min(max((a+b)/2,mean_lo),mean_hi)
    return sqrt((b-mu)*(mu-a)*n/(n-1))

def moca(s):
    d=s["aggregates"]["table1_moca_points"]
    a=d["normal_rule_minimum"]
    b=d["scale"][1]
    out={}
    def sums(mean, n):
        return [k for k in range(d["scale"][0]*n,d["scale"][1]*n+1)
                if can_round(Fraction(k,n),mean,d["mean_decimals"])]
    for g in d["groups"]:
        n=g["n"]
        mlo,mhi=map(float,rounding_interval(g["baseline_mean"],d["mean_decimals"]))
        v=[variance_cap(lo,b,mlo,mhi,n) for lo in (a,a-1)]
        minSD=float(rounding_interval(g["baseline_sample_sd"],d["sd_decimals"])[0])
        out[g["group"]]={"n":n,"sd_upper_if_all_moca_ge26":r(v[0]),"sd_upper_if_all_moca_ge25":r(v[1]),
                         "printed_minimum_sd":r(minSD),"baseline_integer_score_sum_possible":sums(g["baseline_mean"],n),
                         "year4_integer_score_sum_possible":sums(g["y4_mean"],n)}
    assert out["PD-MCI"]["sd_upper_if_all_moca_ge25"]<out["PD-MCI"]["printed_minimum_sd"]
    assert out["PD-NC"]["sd_upper_if_all_moca_ge26"]>out["PD-NC"]["printed_minimum_sd"]
    positive_control_counts=[23,15,1,0,18]  # synthetic distribution, not study records
    n=sum(positive_control_counts)
    A=sum(k*v for k,v in zip(range(26,31),positive_control_counts))
    B=sum(k*k*v for k,v in zip(range(26,31),positive_control_counts))
    sample_sd=sqrt((B-A*A/n)/(n-1))
    assert n==57 and can_round(Fraction(A,n),27.56) and round(sample_sd,2)==1.73
    out["synthetic_nc_baseline_control"]={"levels":[26,27,28,29,30], "counts":positive_control_counts,
           "mean":r(Fraction(A,n)), "sample_sd":r(sample_sd)}
    return out

def run(s):
    agg=s["aggregates"]
    c=agg["study_design_figure_1"]
    assert c["initial_ppmi_pd"]-c["baseline_no_mri"]==c["baseline_pd_with_mri"]
    assert c["baseline_pd_with_mri"]-c["baseline_cognitive_impairment_excluded"]==c["baseline_pd_nc"]
    assert c["y4_pd_mci_precut"]+c["y4_pd_nc_precut"]==c["baseline_pd_nc"]
    assert c["y4_pd_mci_precut"]-c["y4_no_mri_mci"]==c["final_pd_mci"]
    assert c["y4_pd_nc_precut"]-c["y4_no_mri_nc"]==c["final_pd_nc"]
    n=[c["final_pd_mci"],c["final_pd_nc"]]
    g=agg["main_model"]
    return {"doi":s["primary"]["doi"],"participant_flow_arithmetic_checks":5,
            "figure4C":visual(s,n),"table3_and_body":table(s,n),"table1_moca":moca(s),
            "timeline":{
                "published_clocks_predicted_group":g["outcome_visit"],
                "published_delta_visits":g["predictor_visit_labels"],
                "moca_followup_negative_group_threshold":g["outcome_negative_moca_min"],
                "LNS_is_one_of_domain_tests": "LNS" in g["listed_domain_scores"],
                "algebra":"delta_Z=(value_year4-value_baseline)/sd_NC_baseline; the group mean cancels"
            }}

def measure_pixels(raw):
    import numpy as np
    from PIL import Image
    import io
    a=np.array(Image.open(io.BytesIO(raw)).convert("RGB"),dtype=np.int16)
    nx,ny=a.shape[1],a.shape[0]
    dark=a.max(2)<62
    def chunks(mask):
        idx=np.flatnonzero(mask)
        return [v for v in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1) if len(v)]
    def longest(mask):
        return max(chunks(mask),key=len)
    def rs(u):
        return [int(u[0]),int(u[-1])]
    bounds=range(1480,2068)
    spans={}
    for yy in range(8,585):
        z=longest(dark[yy,bounds]) if dark[yy,bounds].any() else np.array([])
        if len(z)>=520:
            spans[yy]=z+1480
    yy=chunks(np.isin(np.arange(ny),list(spans)))
    top,bottom=yy; yt=float(top.mean()); yb=float(bottom.mean())
    xl=float(np.mean([spans[y][0] for y in top])); xr=float(np.mean([spans[y][-1] for y in top]))
    blue=(a[:,:,2]-a[:,:,0]>15)&(a[:,:,2]-a[:,:,1]>5)&(a[:,:,0]<234)
    lo,hi=1505,2064
    yr=np.zeros(ny,dtype=bool)
    for y in range(18,256):
        if blue[y,lo:hi].any():
            yr[y]=len(longest(blue[y,lo:hi]))>=12
    ordered=chunks(yr)[::-1]
    y_edges=[rs(t) for t in ordered]
    y_mid=[float(w.mean()) for w in ordered]+[yt]
    x_for_transition=[]
    for a,b in zip(y_mid,y_mid[1:]):
        row=round((a+b)/2)
        chord=rs(longest(blue[row,lo:hi])+lo)
        x_for_transition.append([row,*chord])
    return {"native_wh":[nx,ny], "frame_xy":[xl,xr,yt,yb],
            "horizontal_y_bands_bottom_first":y_edges,
            "vertical_x_bands_bottom_first":x_for_transition}

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources",type=Path,default=Path(__file__).with_name("sources.json"))
    ap.add_argument("--figure4",type=Path,help="Optional exact local original publisher figure PNG")
    args=ap.parse_args()
    source=json.loads(args.sources.read_text(encoding="utf-8"))
    if args.figure4 is not None:
        raw=args.figure4.read_bytes()
        assert sha256(raw).hexdigest()==source["fig4c"]["sha256"]
        assert measure_pixels(raw)==source["fig4c"]["coordinates"]
    print(json.dumps(run(source),ensure_ascii=False,indent=2,sort_keys=True))
