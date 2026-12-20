#!/usr/bin/env python3
"""Aggregate verification, standard Python; Poppler only for optional original PDF."""
import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
from html.parser import HTMLParser
import json
from math import comb, sqrt
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE / "source-values.json").read_text())
C, S = SOURCE["carmena"], SOURCE["surtime"]

def centres(hr, lo, hi, places=2):
    eps = .5 * 10**(-places)
    a, b = sqrt((lo-eps)*(hi-eps)), sqrt((lo+eps)*(hi+eps))
    return {"range": [a,b], "contains_a_point_rounding_to_hr": max(a, hr-eps) <= min(b, hr+eps)}

def from_percent(n, printed, places):
    q = Fraction(str(printed))
    half = Fraction(1, 2*10**places)
    return [x for x in range(n+1) if q-half <= Fraction(100*x,n) < q+half]

def exact_table(a, na, b, nb):
    total = a + b
    vals = {x:Fraction(comb(total,x)*comb(na+nb-total,nb-x),comb(na+nb,nb))
            for x in range(max(0, total-na), min(total, nb)+1)}
    p = vals[b]
    return {"direction_deferred_higher": sum(v for x,v in vals.items() if x>=b),
            "direction_deferred_lower": sum(v for x,v in vals.items() if x<=b),
            "two_sided_prob_order": sum(v for v in vals.values() if v<=p),
            "observed_mass": p}

def cp(k, n, level):
    def tail(lo, hi, p):
        return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(lo,hi+1))
    a = (1-level)/2
    def solve(f, goal):
        lo, hi = 0., 1.
        for _ in range(75):
            m = (lo+hi)/2
            if f(m) < goal: lo = m
            else: hi = m
        return (lo+hi)/2
    return [solve(lambda p:tail(k,n,p),a), solve(lambda p:1-tail(0,k,p),1-a)]

def add(a, b):
    return [x+y for x,y in zip(a,b)]

def raw_checks(directory):
    meta = json.loads((HERE/"sources.json").read_text())
    check = {}
    class Reader(HTMLParser):
        def __init__(self):
            super().__init__()
            self.parts = []
        def handle_data(self, data): self.parts.append(data)
    def norm(s):
        return re.sub(r'\s+', ' ', s).strip().lower()
    for spec in meta["frozen_files"]:
        f = directory/spec["file"]
        data = f.read_bytes()
        assert hashlib.sha256(data).hexdigest() == spec["sha256"], f.name
        ft = spec["format"]
        if ft=="html":
            reader = Reader()
            reader.feed(data.decode("utf-8"))
            t = " ".join(reader.parts)
        elif ft=="xml":
            t = " ".join(ET.fromstring(data).itertext())
        elif ft=="pdf":
            assert data.startswith(b"%PDF"), f.name
            t=subprocess.run(["pdftotext", "-f", str(spec["page"]), "-l", str(spec["page"]), "-layout", str(f), "-"],
                             check=True, stdout=subprocess.PIPE).stdout.decode()
            t=re.sub(r"(?<=\d)-\s+(?=\d)", "-", t)
        else:
            p=json.loads(data)["protocolSection"]
            t = json.dumps(p, ensure_ascii=False, sort_keys=True)
            assert p["designModule"]["enrollmentInfo"]["count"] == spec["enrollment"]
            assert p["outcomesModule"]["primaryOutcomes"][0]["measure"] == spec["primary"]
        missing = [s for s in spec.get("anchors", []) if norm(s) not in norm(t)]
        assert not missing, (f.name, missing)
        check[f.name + (":" + str(spec["page"]) if ft=="pdf" else "")] = {"sha256":spec["sha256"],"anchor_count":len(spec.get("anchors", []))}
    return check

def run():
    n0, n1=S["randomized"]
    candidates=[from_percent(n,p,0) for n,p in zip([n0,n1],S["jama_pct_integer"])]
    assert [len(x) for x in candidates]==[1,1]
    assert [from_percent(n,p,1) for n,p in zip([n0,n1],S["esmo_pct_one_decimal"])]==candidates
    a,b=[x[0] for x in candidates]
    probs=exact_table(a,n0,b,n1)
    ci90=[[100*q for q in cp(k,n,.90)] for k,n in zip([a,b],[n0,n1])]
    ci95=[[100*q for q in cp(k,n,.95)] for k,n in zip([a,b],[n0,n1])]
    assert [[round(q) for q in ci] for ci in ci90] == S["jama_rate_CI_90_percent"]
    assert [[round(q,1) for q in ci] for ci in ci95] == S["esmo_CI_percent"]
    assert round(float(probs["direction_deferred_lower"]),2)==S["jama_one_sided_P"]
    assert round(float(probs["direction_deferred_higher"]),2)==.55
    assert float(probs["two_sided_prob_order"])>S["esmo_two_sided_P_exceeds"]
    assert S["deferred_per_protocol_surgery"]+S["deferred_off_protocol_surgery"]==S["actual_surgery"][1]
    assert S["cn_pfr_assigned_pfs_triplet"]==S["jama_pfs_triplet"]
    assert add(C["2021_IMDC_exactly_one_n"],C["2021_IMDC_exactly_two_n"])==C["2021_IMDC_intermediate_n"]
    assert add(C["2021_IMDC_intermediate_n"],C["2021_IMDC_poor_n"])==C["randomized"]
    assert add(C["2021_IMDC_exactly_one_OS_events"],C["2021_IMDC_exactly_two_OS_events"])==C["2021_IMDC_intermediate_OS_events"]
    assert C["2021_IMDC_exactly_two_n"]==C["2021_Figure_1_two_factor_baseline_n"]
    assert C["2018_nejm_MSKCC_intermediate_HR_CI"]==C["2018_asco_MSKCC_intermediate_HR_CI"]
    assert C["2020_pumch_MSKCC_intermediate_HR_CI"]==C["eau_MSKCC_intermediate_HR_CI"]
    assert C["2018_nejm_itt_OS_month"]==C["2018_asco_itt_OS_month"]==C["eau_itt_OS_month"]==C["cn_eau_itt_OS_month"]
    wald={
        "carm_nejm": centres(*C["2018_nejm_MSKCC_intermediate_HR_CI"]),
        "carm_pumch_eau": centres(*C["2020_pumch_MSKCC_intermediate_HR_CI"]),
        "surt_jama": centres(*S["jama_pfs_triplet"][:3]),
        "surt_eau": centres(*S["eau_pfs_triplet"][:3])}
    assert [m["contains_a_point_rounding_to_hr"] for m in wald.values()]==[True,False,True,False]
    scope=C["2021_IMDC_exactly_two_n"]
    wide=add(scope,C["2021_IMDC_poor_n"])
    old=SOURCE["eau_2018_periodical_table_1"]
    ps_counts=[[from_percent(n,p,1)[0] for p in pair] for n,pair in zip([n0,n1],old["surtime_esmo_ps_arm_pct"])]
    surt_ps=add(*ps_counts)
    assert surt_ps==[67,32]
    assert [round(x*100/(n0+n1),1) for x in surt_ps]==old["surtime_ps_printed_pct"]
    assert sum(old["surtime_ps_counts"])==100
    return {
        "eau_2018_periodical_table_1": {
            "surtime_PS_counts_from_ESMO_two_arms": ps_counts,
            "surtime_PS_counts_corrected": surt_ps,
            "surtime_PS_counts_published_total": sum(old["surtime_ps_counts"]),
            "surtime_PS_percentages_using_printed_counts": [v*100/(n0+n1) for v in old["surtime_ps_counts"]],
            "carmena_PS_percentages_using_published_counts": [v*100/sum(C["randomized"]) for v in old["carmena_ps_counts"]],
            "carmena_MSKCC_intermediate_pct_with_known_risk": 100*sum(C["2018_nejm_MSKCC_intermediate_n"])/(sum(C["2018_nejm_MSKCC_intermediate_n"])+sum(C["2018_nejm_MSKCC_poor_n"]))},
        "surtime": {
            "possible_integer_successes_each_arm": candidates,
            "week28_success_failure": [[a,n0-a],[b,n1-b]],
            "observed_proportion_difference_pp": float(100*(Fraction(b,n1)-Fraction(a,n0))),
            "ordinary_fixed_margins_Fisher": {k:float(v) for k,v in probs.items()},
            "CP_90_pct_immediate_deferred": ci90,
            "CP_95_pct_immediate_deferred": ci95,
            "surgery_deferred_extra_over_cn_summary": S["actual_surgery"][1]-S["cn_deferred_final_surgery"],
            "same_PFS_triplet_in_cn_week28_sentence": S["cn_pfr_assigned_pfs_triplet"]==S["jama_pfs_triplet"]},
        "carmena": {
            "pumch_over_nejm_median_OS_SUN_months": float(Decimal("18.9")-Decimal("18.4")),
            "mskcc_intermediate_and_poor_n": [sum(C["2018_nejm_MSKCC_intermediate_n"]),sum(C["2018_nejm_MSKCC_poor_n"])],
            "mskcc_risk_label_absent_n": sum(C["randomized"])-sum(C["2018_nejm_MSKCC_intermediate_n"])-sum(C["2018_nejm_MSKCC_poor_n"]),
            "imdc_2_reconstructed_by_arm": scope,
            "imdc_2_reconstructed_total": sum(scope),
            "imdc_ge2_in_whole_itt_by_arm": wide,
            "imdc_ge2_in_whole_itt_total": sum(wide),
            "additional_n_under_abstract_literal": sum(wide)-sum(scope),
            "intermediate_OS_events_from_two_subsets": add(C["2021_IMDC_exactly_one_OS_events"],C["2021_IMDC_exactly_two_OS_events"]),
            "table_3_metastasis_sites_ge2_by_arm": C["2021_Table_3_at_least_two_metastasis_sites_n"]},
        "geometric_centre_rounding_check_if_log_Wald": wald}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--raw-dir",type=Path)
    args=p.parse_args()
    results=run()
    if args.raw_dir: results["raw_checks"]=raw_checks(args.raw_dir)
    print(json.dumps(results,indent=2,ensure_ascii=False))

if __name__=="__main__": main()
