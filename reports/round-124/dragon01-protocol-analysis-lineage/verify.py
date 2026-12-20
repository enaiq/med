"""Offline checks of published DRAGON-01 aggregate metadata and numbers."""
import json
import math
from datetime import date
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist


def shown(k,n,x):
    """Acceptance region for a percentage displayed to one decimal."""
    x = F(str(x))
    return x - F(1,20) <= F(100*k,n) < x + F(1,20)


def possible(pcts,maxn):
    out=[]
    for n in range(1,maxn+1):
        klist=[[k for k in range(n+1) if shown(k,n,p)] for p in pcts]
        if all(klist):
            out.append([n,*[v[0] for v in klist]])
    return out


def designs(p):
    """Schoenfeld events plus exponential accrual/follow-up conversion."""
    q=F(2,3)
    norm=NormalDist()
    treated,control=p["os_median_assumed"]
    z=norm.inv_cdf(1-p["alpha"]/p["sided"])+norm.inv_cdf(p["power"])
    events=z*z/(q*(1-q)*math.log(control/treated)**2)
    accrual=12*p["accrual_years"]
    fup=12*p["followup_years"]
    def observe(med):
        lam=math.log(2)/med
        return 1-(math.exp(-lam*fup)-math.exp(-lam*(fup+accrual)))/(lam*accrual)
    observed=q*observe(treated)+(1-q)*observe(control)
    return events,observed,events/observed


def rd_wald(x,y,n,m):
    a,b=x/n,y/m
    se=math.sqrt(a*(1-a)/n+b*(1-b)/m)
    return [a-b,a-b-1.96*se,a-b+1.96*se]


def main(d):
    s=d["supplement_2"]
    a=d["abstract_2025"]
    j=d["jama_2026"]
    elderly=d["protocol_2022"]
    v=d["supplement_1"]["versions"]
    assert sum(d["registry"]["target_by_arm"])==v[0]["sample_transition"][0]==217
    assert v[0]["sample_transition"][1]==v[1]["sample_transition"][0]==238
    assert v[1]["sample_transition"][1]==s["sample_n"]==222
    assert v[1]["primary_analysis_transition"]==["ITT","mITT"]
    days=(date.fromisoformat(j["enrollment_end"])-date.fromisoformat(v[1]["date"])).days
    assert days==37
    assert j["enrollment_start"]<v[0]["date"]<v[1]["date"]<j["enrollment_end"]<a["data_cutoff"]<j["data_cutoff"]
    assert round(elderly["sample_before_increment"]*(1+elderly["allowance"]))==238
    needed,q,n=designs(s)
    assert math.ceil(n)==s["sample_before_increment"]==171
    assert round(s["sample_before_increment"]*(1+s["allowance"]))==222
    print(f"Sample versions 217 -> 238 -> 222; v1.2 before end of recruitment: {days} days")
    print(f"Schoenfeld events {needed:.8f}; observation fraction {q:.8f}; enrollment {n:.8f}")

    r=j["randomized_by_arm"]
    m=j["mitt_by_arm"]
    c=j["withdrawals_before_protocol_therapy"]
    assert [ra-ca for ra,ca in zip(r,c)]==m==a["results_by_arm"]==s["sample_by_arm"]
    assert sum(r)==238 and sum(m)==222 and sum(j["os_deaths"])==201
    assert shown(r[0],sum(r),j["randomized_ip_figure_caption_pct"])
    assert not shown(r[0],sum(r),j["randomized_ip_body_pct"])
    assert [x+y for x,y in zip(j["baseline_cy_positive"],j["baseline_cy_negative"])]==m
    print("Screened, randomized, treated:",j["screened"],sum(r),sum(m))
    print("CY0 and CY1 totals:",sum(j["baseline_cy_negative"]),sum(j["baseline_cy_positive"]))
    print("Printed ITT and mITT HRs:",j["full_itt_hr"],j["os_hr"])

    p=a["grade_34_pct"]
    ip=(p["leukopenia"][0],p["neutropenia"][0])
    ps=(p["leukopenia"][1],p["neutropenia"][1])
    assert possible(ip,r[0])==[]
    assert possible(ip,161)==[[161,35,32]]
    assert possible(ps,m[1])==[]
    assert possible(ps,r[1])==[[77,19,18]]
    print("IP first shared rounded denominator and counts:",possible(ip,161))
    print("PS shared denominator and counts up to randomized N=80:",possible(ps,r[1]))
    for label in ("leukopenia","neutropenia","any"):
        counts=j["grade_34"][label]
        assert all(shown(k,n,y) for k,n,y in zip(counts,m,j["grade_34_pct"][label]))
        print(label,"JAMA",*[f"{k}/{n}={100*k/n:.6f}%" for k,n in zip(counts,m)])
    print("JAMA grade 3–4 absolute crude RD (pp), Wald 95% CI:",*[round(100*x,6)
          for x in rd_wald(*j["grade_34"]["any"],*m)])
    steps=j["routes_label_only"]
    assert steps["ip_regimen_iv"]+steps["ip_regimen_ip"]==steps["ps_regimen_iv"]
    assert sum(d["phoenix"]["fas_by_arm"])==164


if __name__=="__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
