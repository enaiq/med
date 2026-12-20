"""Recompute published aggregate provenance — offline, Python standard library."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def compatible(k, n, displayed, digits=1):
    half = F(1, 2 * 10**digits)
    display = F(str(displayed))
    return display - half <= F(100*k, n) < display + half


def inverse(n, displayed, digits=1):
    return [k for k in range(n+1) if compatible(k, n, displayed, digits)]


def fisher2(k, l, n, m):
    """Two-sided conditional Fisher using exact probability ordering."""
    events = k+l
    nums = [math.comb(n,i)*math.comb(m,events-i)
            for i in range(max(0,events-m), min(n,events)+1)]
    weight = math.comb(n,k)*math.comb(m,l)
    return float(F(sum(v for v in nums if v <= weight), math.comb(n+m,events)))


def crude_rr(k, l, n, m):
    rr = (k/n)/(l/m)
    se = math.sqrt(1/k-1/n+1/l-1/m)
    return (rr, rr*math.exp(-1.96*se), rr*math.exp(1.96*se))


def main(data):
    c, v, p, b = (data[k] for k in ("cn_print","vision","psmafore","bridges"))
    n, m = v["treatment_AE_safety_n"]
    t = v["safety_counts"]
    assert sum(v["randomized"])==831 and n+m==734
    assert [sum(z) for z in zip(v["earlier_randomized"],v["rpfs_set_from_2019_03_05"])]==v["randomized"]
    assert sum(v["rpfs_set_from_2019_03_05"])==581
    assert [inverse(j,x) for j,x in zip((n,m),c["vision_AE_percent_p482"])]==[[279],[78]]
    assert c["vision_any_AE_grade_label_p482"]==">3" and t["any_AE_ge3"]==[279,78]
    assert inverse(n,c["vision_neutropenia_ge3_p487"])==[t["neutropenia_ge3"][0]]==[18]
    assert inverse(n,c["vision_neutropenia_ge3_p488"])==[t["thrombocytopenia_ge3"][0]]==[42]
    assert inverse(n,c["vision_neutropenia_any_grade"])==[t["neutropenia_any"][0]]==[45]
    assert c["vision_neutropenia_ge3_p488"]==c["vision_thrombocytopenia_ge3_p488"]
    assert "".join(c["table3_anemia_graded_ge3"].split())==c["table3_platelet_grade1"]
    assert [b[z]["phase"] for z in ("vision","psmafore")]==[2,2] and c["bridge_cited_phase"]=="III"
    assert [b[z]["actual_enrollment"] for z in ("vision","psmafore")]==[62,63]

    print("VISION randomized/rPFS/safety populations:",sum(v["randomized"]),sum(v["rpfs_set_from_2019_03_05"]),n+m)
    print("VISION treatment severe neutropenia printed -> admissible counts:",[(x,inverse(n,x)) for x in (3.4,7.9)])
    for label in ("leukopenia_any","leukopenia_ge3","lymphopenia_any","lymphopenia_ge3","neutropenia_any","neutropenia_ge3","thrombocytopenia_any","thrombocytopenia_ge3"):
        k,l=t[label]
        print(label,f"{k}/{n} = {100*k/n:.4f}%, {l}/{m} = {100*l/m:.4f}%")
    for label in ("thrombocytopenia_any","thrombocytopenia_ge3"):
        k,l=t[label]
        ratio,low,high=crude_rr(k,l,n,m)
        print(label,f"crude RR {ratio:.9f} [{low:.9f},{high:.9f}]; Fisher p={fisher2(k,l,n,m):.11g}")
    print("VISION stopped before assigned treatment (pre/post):",
          *[" / ".join(f"{x}/{j}={100*x/j:.2f}%" for x,j in zip(v[events],v[den]))
            for events,den in (("pre_noassigned_treatment","earlier_randomized"),
                               ("post_noassigned_treatment","rpfs_set_from_2019_03_05"))])

    s, d = (v["sse_or_death_composite_breakdown"][k] for k in ("skeletal_event_first","death_first"))
    assert [x+y for x,y in zip(s,d)]==v["sse_or_death_counts"]==[256,137]
    assert c["sse_called_event_only_medians"]==v["sse_or_death_median_mo"]
    print(f"VISION SSE-or-death first-event partition: skeletal {s}, death {d}, death / composite = {sum(d)}/{sum(s+d)} = {100*sum(d)/sum(s+d):.5f}%")
    assert sum(p["random_analysis_final"])==p["early_report_analyzable_n"]+p["randomized_after_first_cutoff_and_in_later_analysis"]==468
    assert c["psmafore_called_median_OS_mo"]==p["third"]["random_to_cutoff_median_mo"]
    assert c["psmafore_called_median_OS_mo"] not in p["third"]["os_medians"]
    assert p["third"]["pfs_medians"]==c["psmafore_rpfs_median_mo"]
    assert p["third"]["pfs_HR_CI_95"][0]==c["psmafore_rpfs_hr"]
    assert p["final"]["itt_os_HR_CI_95"]!=p["final"]["ipcw_os_HR_CI_95"]
    print("PSMAfore time-from-randomisation label, third OS median, final ITT OS median:",
          c["psmafore_called_median_OS_mo"],p["third"]["os_medians"],p["final"]["os_medians"])
    control = p["random_analysis_final"][1]
    print("PSMAfore crossovers:",*[f"{p[k]['crossovers_control']}/{control}={100*p[k]['crossovers_control']/control:.2f}%" for k in ("third","final")])
    print("PSMAfore ORR/CR measurable arms:",*[
        [round(100*x/z,5) for x,z in zip(p[k],p["measurable_at_baseline"])]
        for k in ("third_ORR_counts","third_CR_counts")])


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
