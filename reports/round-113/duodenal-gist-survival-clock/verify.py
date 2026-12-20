#!/usr/bin/env python3
"""Replay source-anchored aggregate calculations. No networking or patient input."""
import argparse
import calendar
import datetime as dt
from hashlib import sha256
import io
import json
from math import erfc, exp, log, sqrt
from pathlib import Path

Z95 = 1.959963984540054

def r(x):
    return round(float(x), 8)

def pnormal(z):
    return erfc(abs(z)/sqrt(2))

def max_error(x, y):
    return max(abs(a-b) for xa,ya in zip(x,y) for a,b in zip(xa,ya))

def transpose(m):
    return list(map(list, zip(*m)))

def chi2_pearson(two_rows, likelihood_ratio=False):
    row_sums = list(map(sum, two_rows))
    col_sums = list(map(sum, zip(*two_rows)))
    n = sum(row_sums)
    cells = [(obs, rr*cc/n) for row,rr in zip(two_rows,row_sums)
             for obs,cc in zip(row,col_sums)]
    if likelihood_ratio:
        return 2*sum(obs*log(obs/e) for obs,e in cells if obs)
    return sum((obs-e)**2/e for obs,e in cells)

def shift_months(d, months):
    i = 12*d.year+d.month-1+months
    y, m = divmod(i, 12)
    return dt.date(y, m+1, min(d.day, calendar.monthrange(y, m+1)[1]))

def month_start(ym):
    return dt.date.fromisoformat(ym+"-01")

def axis_from_ticks(ticks):
    p = sum((b-a)/20 for a,b in zip(ticks,ticks[1:]))/3
    y100 = sum(y-(i+1)*20*p for i,y in enumerate(ticks))/4
    return y100,p

def calc_pct(bands,y100,p):
    # Published censor marks extend upward. The lower center (larger row y)
    # among supported horizontal bands reduces that mark's influence.
    y = max((a+b)/2 for a,b in bands)
    s = 100+(y100-y)/p
    return {"row_center":y, "pct_unclipped":r(s), "pct":r(min(100,max(0,s)))}

def fig_replay(data):
    f = data["frame"]
    y100,p=axis_from_ticks(f["y_20pp_intervals"])
    results={}
    for month,v in data["months"].items():
        x=round(f["x0"]+(f["x144"]-f["x0"])*int(month)/144)
        assert x==v["x"]
        results[month]={"x":x,"red":calc_pct(v["red_row_bands"],y100,p),
                         "purple":calc_pct(v["purple_row_bands"],y100,p)}
    return {"y100":r(y100),"pixels_per_percent":r(p),"months":results}

def check_native_png(raw, data):
    """Optionally verify local genuine journal image bytes and recompute bands.
    Default replay consumes the separately frozen bands without Pillow/NumPy."""
    import numpy as np
    from PIL import Image
    assert sha256(raw).hexdigest()==data["sha256"], "Source image differs from frozen version"
    a=np.array(Image.open(io.BytesIO(raw)).convert("RGB"),dtype=np.int16)
    h,w,_=a.shape
    assert [w,h]==data["pixels_wh"]
    def chunks(mask):
        cols=np.flatnonzero(mask)
        return [z for z in np.split(cols,np.flatnonzero(np.diff(cols)>1)+1) if len(z)]
    dark=a.max(2)<60
    cnt=dark[h//10:4*h//5,:w//5].sum(0)
    left=chunks(cnt>=.98*cnt.max())
    assert len(left)==1
    x0=float(left[0].mean())
    cnt=dark[:,w//6:9*w//10].sum(1)
    axis0=chunks(cnt>=.98*cnt.max())
    assert len(axis0)==1
    yt=round(axis0[0].mean())
    cnt=dark[:,round(x0)+30:round(x0)+50].sum(1)
    interior=chunks((cnt>17)&(np.arange(h)>h//14)&(np.arange(h)<yt-50))
    assert len(interior)==4
    ticks=[float(z.mean()) for z in interior]
    y100,p=axis_from_ticks(ticks)
    cnt=dark[yt-30:yt-10,:].sum(0)
    right=chunks((cnt>=18)&(np.arange(w)>w*.95))
    assert len(right)==1
    x144=float(right[0].mean())
    assert data["frame"]=={"x0":x0,"x144":x144,"y_20pp_intervals":ticks}
    red=(a[:,:,0]-a[:,:,1]>100)&(a[:,:,0]-a[:,:,2]>105)
    purple=(a[:,:,2]-a[:,:,1]>32)&(a[:,:,2]-a[:,:,0]>28)&(a[:,:,2]<185)
    for month,m in data["months"].items():
        x=round(x0+(x144-x0)*int(month)/144)
        assert m["x"]==x
        for mask,label in [(red,"red"),(purple,"purple")]:
            observations=set()
            for ox in (-8,0,8):
                rows=mask[:round(y100+.62*100*p),x+ox-30:x+ox+31].sum(1)
                for z in chunks(rows>=52):
                    if len(z)>=3:
                        observations.add((int(z[0]),int(z[-1])))
            assert [list(z) for z in sorted(observations)]==m[label+"_row_bands"]

def main(s):
    a=s["aggregate_literals"]
    c=a["cox"]
    site=c["table3_site"]
    assert a["count_total"]==sum(a["centers"])==sum(a["sex_counts"])
    assert a["count_total"]==sum(a["direct_neoadjuvant"])==sum(a["surgery_cases"])
    assert sum(a["direct_risk_counts"])==a["direct_neoadjuvant"][0]
    assert sum(a["direct_high_risk_postoperative_adjuvant"])==a["direct_risk_counts"][1]
    assert sum(a["duration_subgroups"]["n"])==a["direct_high_risk_postoperative_adjuvant"][0]
    assert sum(c["site_n"].values())+c["table3_genotype_missing"]==a["direct_neoadjuvant"][0]

    f={k:fig_replay(v) for k,v in s["figures"]["measurements"].items()}
    def by_arm(g,h):
        return [[f[no]["months"]["60"][color]["pct"] for no in (g,h)]
                for color in ("red","purple")]
    im=by_arm("7","8")
    abstract=a["abstract_matched_surgery_pct_by_arm_by_endpoint"]["matrix"]
    errors={name:r(max_error(im,guess)) for name,guess in {
        "abstract_as_printed":abstract,
        "transpose_center_cells":transpose(abstract),
        "globally_swap_both_arms":abstract[::-1],
        "globally_swap_both_endpoints":[row[::-1] for row in abstract],
    }.items()}
    assert errors["transpose_center_cells"]<0.3
    assert errors["abstract_as_printed"]>8
    controls=a["adjacent_descending_arms"]
    pd=by_arm("9","10")
    assert max_error(pd,controls["five_year_by_arm"])<0.3
    complications=controls["complications_total"]
    grade_totals=list(map(sum,controls["complication_grade_counts"]))
    def ncomp(values):
        return chi2_pearson([[k,n-k] for n,k in zip(controls["n"],values)])
    m=a["match_controls"]
    match_keys=("positions_before","positions_after","size_before","size_after")
    match_values=[chi2_pearson(m[k]) for k in match_keys]
    match_lr=[chi2_pearson(m[k],True) for k in match_keys]
    assert all(q in (round(x,2),round(y,2)) for q,x,y in zip(m["reported_chi_square"],match_values,match_lr))

    earliest=month_start(a["enrollment_edge_months"][0])
    cutoff_start=month_start(a["follow_up_cutoff_month"])
    latest=shift_months(cutoff_start,1)-dt.timedelta(days=1)
    elapsed_full=(latest.year-earliest.year)*12+latest.month-earliest.month
    elapsed_full-=latest.day<earliest.day
    reported_max=a["follow_up_postoperative_months"][2]

    b, se, hr=site["b"],site["se"],site["hr"]
    step=.5*10**-site["b_decimals"]
    exp_bracket=[exp(b-step),exp(b+step)]
    hr_bracket=[hr-.005,hr+.005]
    assert exp_bracket[1]<hr_bracket[0]
    witness_b,witness_se=1.0457,.4739
    witness=[
        round(witness_b,2),round(witness_se,3),round((witness_b/witness_se)**2,2),
        round(exp(witness_b),2),round(exp(witness_b-Z95*witness_se),2),
        round(exp(witness_b+Z95*witness_se),2),round(pnormal(witness_b/witness_se),3)]
    assert witness==[-b,se,site["wald"],hr,site["low"],site["high"],site["p"]]
    control_pairs=[]
    for label,co,ha in c["paired_positive_controls"]:
        exp_band=[exp(co-.005),exp(co+.005)]
        ok=(ha+.005>=exp_band[0] and ha-.005<=exp_band[1])
        assert ok
        control_pairs.append({"label":label,"exp_rounded_beta_band":list(map(r,exp_band)),
                              "published_hr":ha,"rounded_intersection":ok})

    h,l,u,printed_p=c["table2_site"]
    cise=(log(u)-log(l))/(2*Z95)
    p_est=pnormal(log(h)/cise)
    se_possible=[(log(u-.005)-log(l+.005))/(2*Z95),
                 (log(u+.005)-log(l-.005))/(2*Z95)]
    p_band=[pnormal(log(h-.005)/se_possible[0]),pnormal(log(h+.005)/se_possible[1])]
    assert p_band[0]>.05>printed_p
    duration=a["duration_subgroups"]
    df=[r(y-x) for x,y in zip(*duration["five_year_by_arm"])]
    dur_controls=f["5"]["months"]
    return {
      "doi":s["source_main"]["doi"],
      "five_year_matched_surgery":{
        "groups":["open","laparoscopic"],"endpoints":["OS","DFS"],
        "abstract":abstract,"figure_7_8":im,"max_absolute_difference_pp":errors,
        "adjacent_figure_9_10_observed":pd,"adjacent_figure_9_10_published":controls["five_year_by_arm"],
        "adjacent_positive_control_max_error_pp":r(max_error(pd,controls["five_year_by_arm"])),
        "interpretive_tolerance_pp":0.7
      },
      "figure_pixel_replay":f,
      "cox_table_3":{
        "site_exp_printed_beta":r(exp(b)), "site_exp_beta_rounding_band":list(map(r,exp_bracket)),
        "printed_hr_rounding_band":list(map(r,hr_bracket)),"reciprocal_printed_hr":r(1/hr),
        "printed_beta_se_wald_p_as_displayed":r(pnormal(b/se)),
        "positive_beta_witness_unrounded":[witness_b,witness_se],
        "positive_beta_witness_rounded_beta_se_wald_hr_lo_hi_p":witness,
        "same_table_and_neighbor_beta_hr_controls":control_pairs
      },
      "cox_table_2": {
        "site_p_printed":printed_p,"site_reported_interval":[l,u],
        "p_from_log_hr_and_ci_width_under_one_wald_test":r(p_est),
        "conservative_wald_p_rounding_interval":list(map(r,p_band)),
        "other_significant_rows":c["table2_other"]
      },
      "table_4_labels":c["table4_endpoints_cn_en_column"],
      "calendar":{
        "earliest_if_surgery_within_enrollment":earliest.isoformat(), "latest_cutoff":latest.isoformat(),
        "maximum_days":(latest-earliest).days,"maximum_complete_months":elapsed_full,
        "additional_days_after_complete_months":(latest-shift_months(earliest,elapsed_full)).days,
        "inclusive_named_months_or_maximum_ceiling":elapsed_full+1,
        "reported_maximum_months":reported_max,
        "earliest_date_plus_reported_months":shift_months(earliest,reported_max).isoformat()
      },
      "duration_postoperative":{
        "event_time_origin":"surgery", "n":duration["n"],"printed_5y_differences_pp_os_dfs":df,
        "share_qualified_on_future_duration":r(duration["n"][1]/sum(duration["n"])),
        "conditional_minimum_surviving_person_months_ge36":duration["n"][1]*36,
        "figure5_os_36m_by_color":[dur_controls["36"][k]["pct"] for k in ("red","purple")]
      },
      "counts_and_extra_controls":{
        "seventeen_centers_sum":sum(a["centers"]), "matched_arms":[a["matched_per_arm"]]*2,
        "matching_four_pearson_chi_square_pre_post_site_pre_post_size":list(map(r,match_values)),
        "matching_four_lr_chi_square_pre_post_site_pre_post_size":list(map(r,match_lr)),
        "matching_four_published_chi_square":m["reported_chi_square"],
        "complications_reported_total":complications,"complications_grade_count_sum":grade_totals,
        "complications_chi_square_using_reported_total":r(ncomp(complications)),
        "complications_chi_square_using_grade_count_sum":r(ncomp(grade_totals))
      }
    }

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--sources", type=Path, default=Path(__file__).with_name("sources.json"))
    ap.add_argument("--fig", action="append", default=[], metavar="NUMBER=LOCAL_PNG")
    args=ap.parse_args()
    src=json.loads(args.sources.read_text(encoding="utf-8"))
    for pair in args.fig:
        number,path=pair.split("=",1)
        check_native_png(Path(path).read_bytes(),src["figures"]["measurements"][number])
    print(json.dumps(main(src), ensure_ascii=False, indent=2, sort_keys=True))
