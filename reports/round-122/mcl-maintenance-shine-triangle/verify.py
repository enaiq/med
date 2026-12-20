#!/usr/bin/env python3
"""Verify only published aggregate data and conditional information bounds offline."""
import json
import math
from pathlib import Path

Z95 = 1.959963984540054


def pearson_four_groups(events, sizes):
    p = sum(events)/sum(sizes)
    chi2 = sum((o-n*p)**2/(n*p*(1-p)) for o,n in zip(events, sizes))
    t = chi2/2
    # df=3 chi-square survival function
    return chi2, math.erfc(math.sqrt(t)) + 2*math.sqrt(t)*math.exp(-t)/math.sqrt(math.pi)


def wald_from_display(triple):
    hr, low, high = triple
    se = math.log(high/low)/(2*Z95)
    se_hi = math.log((high+.0005)/(low-.0005))/(2*Z95)
    p = math.erfc(abs(math.log(hr))/(math.sqrt(2)*se))
    return se_hi, math.ceil(4/se_hi**2), p


def km_retention_bounds(n, point_percent, uncertainty_pp):
    l, u = (point_percent-.05)/100, (point_percent+.05)/100
    err_min = (uncertainty_pp-.05)/100
    # f(s)=s^2(1-s) maximised at 2/3; evaluate on the displayed interval
    s = max(l, min(2/3,u))
    before = math.floor(n*(1-l))
    after = math.floor(s*s*(1-s)/err_min**2)
    linear_halfwidth_min = Z95*math.sqrt(min(l*(1-l),u*(1-u))/n)
    return before, after, before+after, linear_halfwidth_min


def illustrative_km_bounds():
    # Synthetic sequences of aggregate risk counts check both mathematical directions;
    # they do not reconstruct any people or timings from the paper.
    total, seen = 20, 0
    for n1 in range(6,total+1):
      for d1 in range(1,n1-1):
        for n2 in range(2,n1-d1+1):
          for d2 in range(1,n2):
            s=(1-d1/n1)*(1-d2/n2)
            var=s*s*(d1/(n1*(n1-d1))+d2/(n2*(n2-d2)))
            m=n2-d2
            assert (d1+d2) <= total*(1-s)+1e-12
            assert s*(1-s)/total <= var+1e-12
            assert var <= s*s*(1-s)/m+1e-12
            seen+=1
    return seen


def pct(k, n):
    return 100*k/n


def main(e):
    x=e["domestic"]
    n=x["n"]
    assert sum(n)==x["maintenance_N"]==309
    print("Table 1 control rows:")
    for field in ("age_ge65","b_symptoms","gi","high_dose_cytarabine"):
        rec=x["table1"][field]
        _,p=pearson_four_groups(rec["x"],n)
        assert round(p,3)==rec["printed_p"]
        print(f"{field}: Pearson P={p:.9f}")
    m=x["table1"]["marrow"]
    printed=m["x"]
    candidates=[a for a in range(n[-1]+1) if round(pearson_four_groups(printed[:-1]+[a],n)[1],3)==m["printed_p"]]
    assert candidates==[31] and sum(printed[:-1])+31==m["body_total"]==138
    assert sum(printed)==144
    for row in (printed, printed[:-1]+[31]):
        c,p=pearson_four_groups(row,n)
        print(f"marrow cells={row}, total={sum(row)}, fourth rate={pct(row[-1],n[-1]):.6f}%, chi2={c:.9f}, P={p:.9f}")
    before,m,upper,hw=km_retention_bounds(sum(n),x["group_5yr_km_pfs_os_pct"][1],x["group_5yr_os_plus_minus_pp"])
    assert (before,m,upper)==(53,119,172)
    for rec in [r for r in x["table2"] if r["outcome"]=="OS"]:
        hi,k,p=wald_from_display(rec["hr_ci"])
        print(f"{rec['label']}: max Wald SE={hi:.9f}, minimum events={k}, center P~{p:.9f}")
        if rec["label"]=="治疗线数≥3线": assert k==237 and k>upper and round(p,3)==.008
        else: assert k<=upper
    print(f"Conditional KM deaths first 60 months <= {before}, after <= {m}, all <= {upper}; linear 95% min halfwidth={100*hw:.6f} pp")
    print(f"Verified bound on {illustrative_km_bounds()} synthetic aggregate trajectories")
    other=x["table2"][3]["hr_ci"]
    print(f"Reciprocal for cytarabine contrast under opposite arm coding: {1/other[0]:.6f} [{1/other[2]:.6f},{1/other[1]:.6f}]")
    s=e["shine"]; n=s["n_safety"]
    assert s["registry_p"]<x["discussion_shine_p"]==s["one_sided_final_boundary_strict"]
    assert round(s["registry_p"],2)==s["journal_p"]
    print(f"SHINE registry P={s['registry_p']}, NEJM display={s['journal_p']}, prespecified strict bound={s['one_sided_final_boundary_strict']}")
    for k,counts in s["safety_counts"].items(): print(k, " / ".join(f"{pct(a,b):.3f}%" for a,b in zip(counts,n)))
    f=e["fil"]; r=f["reasons"]
    assert f["n_assigned"][0]-f["not_started"]==f["started"]==f["completed"]+f["ongoing"]+f["flowchart_discontinued"]
    assert sum(r.values())==f["flowchart_discontinued"]==39
    assert f["abstract_discontinued"]==f["flowchart_discontinued"]+f["ongoing"]==41
    dd=r["disease_recurrence"]+r["toxic_deaths"]
    assert dd==9
    print(f"FIL 41/104 by not complete, 39/104 discontinued, 9/104 disease/death = {pct(dd,f['n_assigned'][0]):.6f}%")
    ea=e["earlier"]; assert ea["maintenance_five_year_pfs_os_pct"]==x["group_5yr_km_pfs_os_pct"]
    assert sum(ea["maintenance_listed_n"])==308
    t=e["triangle"]; assert sum(t["n"])==870
    assert t["reg_ffs_origin"]!=t["eu_protocol_ffs_origin"] and "progression" in t["reg_os_literal"] and "death" in t["published_os_origin_and_event"]


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
