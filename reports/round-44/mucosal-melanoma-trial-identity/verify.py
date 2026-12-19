#!/usr/bin/env python3
"""Check aggregate claims and optionally refresh R44 public source snapshots."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET


HERE = Path(__file__).resolve().parent


def fisher(a, n, b, m):
    """Two-sided probability-order Fisher exact with fixed margins."""
    K = a+b
    low, high = max(0,K-m), min(n,K)
    f = lambda x: math.comb(n,x)*math.comb(m,K-x)
    observed = f(a)
    return sum(f(x) for x in range(low,high+1) if f(x) <= observed)/math.comb(n+m,K)


def offline(d):
    t = d["trail"]
    cur, hist, proto = t["current_registry"], t["old_registry"], t["publication_protocol"]
    a, l = t["asco21_public"], t["annals22_public"]
    assert a["nct_id"] == l["nct_id"] == cur["nct_id"]
    assert cur["protocol_id"] != proto["id"]
    assert len(cur["strata"]) == 1 and len(proto["strata"]) == 3
    assert hist["estimated_n"] == cur["detailed_description_target"] == 220
    assert a["randomized"] == l["randomized"] == sum(l["arm_n"].values()) == 145
    assert a["screened"]-a["randomized"] == 42
    assert cur["actual_n"] == 6 and cur["n_type"] == "ACTUAL" and cur["status"] == "TERMINATED"
    assert proto["planned_n"] == 148
    assert [cur["actual_completion"], a["cutoff"], l["cutoff"], cur["version_last_posted"]] == sorted(
        [cur["actual_completion"], a["cutoff"], l["cutoff"], cur["version_last_posted"]])
    print(f"Registry {cur['nct_id']}: old estimated={hist['estimated_n']}, actual={cur['actual_n']}; "
          f"publication supplement planned={proto['planned_n']}, actual randomized={l['randomized']}; "
          f"IDs {cur['protocol_id']} / {proto['id']}")
    assert sum(l["completed_year"].values()) == 52
    assert sum(l["events_RFS"].values()) == 97
    assert sum(l["stage_I"].values()) == 86
    for arm in ("T","H"):
        assert l["positive"][arm] + l["negative"][arm] == l["arm_n"][arm]
    assert round(100*sum(l["positive"].values())/l["randomized"],1) == a["pd_l1_positive_pct"]
    assert a["pd_l1_assay"] != l["pd_l1_assay"]
    p, neg = l["positive_hr_ci_p"], l["negative_hr_ci_p"]
    center = math.log(p[0]/neg[0])
    sd = math.hypot(math.log(p[2]/p[1])/3.92,math.log(neg[2]/neg[1])/3.92)
    ci = (math.exp(center-1.96*sd),math.exp(center+1.96*sd))
    print(f"Approximate PD-L1 treatment interaction ratio {math.exp(center):.6f}, "
          f"95% CI [{ci[0]:.6f}, {ci[1]:.6f}]")

    s = l["severe_safety"]
    n = s["safety_table_n"]
    rate = lambda a, k: 100*a[k]/n[k]
    all_ae, related = s["TEAE"], s["TRAE"]
    assert all(related[k] < all_ae[k] for k in ("T","H"))
    stated = [round(rate(related,"T"),1), round(rate(all_ae,"H"),1)]
    assert stated == s["discussion_T_H"]
    assert s["media_T_H"][1] == round(rate(related,"H"),1)
    assert [x for x in range(n["T"]+1) if round(100*x/n["T"],1)==s["media_T_H"][0]] == [11]
    for lab,r in [("TEAE",all_ae),("TRAE",related),("mixed",{"T":related["T"],"H":all_ae["H"]})]:
        x,y = rate(r,"T"),rate(r,"H")
        print(f"{lab}: {r['T']}/{n['T']}={x:.6f}%, {r['H']}/{n['H']}={y:.6f}%, difference={y-x:.6f} pp")
    age = l["age_65"]
    assert sum(age["H_printed_counts"]) == n["H"]
    real = [round(100*x/n["H"],1) for x in age["H_printed_counts"]]
    assert real == [75.0,25.0] != age["H_printed_pct"]
    assert [round(100*x/n["T"],1) for x in age["T_counts"]] == age["T_pct"]
    print(f"HDI baseline age percentages: counts imply {real}; printed {age['H_printed_pct']}")

    v = d["educational_transfer"]
    assert sum(v["asco23_cohort"].values()) == 247 and sum(v["asco23_psm"].values()) == 130
    assert all(v["asco23_psm"][x] < v["asco23_cohort"][x] for x in ("chemo","toripalimab"))
    assert v["cco_claim"].endswith("prospective trial") and v["true_asco23_design"].startswith("retrospective")
    print("CCO terminology: prospective trial; cited retrospective 247, matched 130.")
    z = d["other_ethical_registry"]
    assert date.fromisoformat(z["recruitment_to"]) < date.fromisoformat(z["publication_cutoff_month"]+"-31") \
        < date.fromisoformat(z["ethics_approval_field_date"])
    assert z["registered_date"] == z["ethics_approval_field_date"]
    assert [n-x-y for n,x,y in zip(z["primary_n"],z["lost_followup"],z["withdrew_toxicity"])] == z["onsite_case_followup_n"]
    c = z["safety_grade3_4_anorexia_events"]
    p = fisher(c["H"],63,c["C"],63)
    assert .01 < p < .02 and z["anorexia_grade3_4_printed_p"] == "NA"
    assert fisher(0,63,0,63) == 1
    print(f"2013 grade 3/4 anorexia: Fisher for 0/63 vs 7/63, P={p:.9f}; printed NA.")

    g = d["phase3"]
    assert sum(g["arm_n"].values()) == 204
    assert g["first_submitted"] < g["first_public"]
    assert g["first"]["OS_p"] == .083 and g["later"]["OS_HR_CI_P"][3] == .270
    print("Same phase III trial: OS P .083 early and .270 in longer follow-up.")


def normalize_doi(x):
    return re.sub(r"^https?://(?:dx\.)?doi\.org/", "", (x or "").strip().lower())


def live(d, r):
    try:
        req = Request(r["url"],headers={"User-Agent":"Mozilla/5.0"})
        with urlopen(req,timeout=60) as s:
            b = s.read()
        h = hashlib.sha256(b).hexdigest()
        same = h == r["sha256"]
        ok = same or r["role"].startswith("live")
        note = f"{'same' if same else 'different'} bytes: {h}"
        k = r["id"]
        if k in d["novelty"]["catalogues"]:
            f,n,expect = d["novelty"]["catalogues"][k]
            rows = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
            hits = sorted({normalize_doi(x[f]) for x in rows} & set(d["novelty"]["checked_dois"]))
            note += f" | rows={len(rows)} | hits={hits}"
            ok &= hits == expect
        if k == "reg_2":
            v = json.loads(b)["protocolSection"]
            a = v["designModule"]["enrollmentInfo"]
            x = d["trail"]["current_registry"]
            ok &= a == {"count":x["actual_n"],"type":x["n_type"]}
            ok &= v["identificationModule"]["orgStudyIdInfo"]["id"] == x["protocol_id"]
            ok &= v["statusModule"]["overallStatus"] == x["status"]
            note += f" | enrollment={a['count']} {a['type']} | status={v['statusModule']['overallStatus']}"
        if k == "reg_3":
            v = json.loads(b)["protocolSection"]
            ok &= v["identificationModule"]["orgStudyIdInfo"]["id"] == d["phase3"]["secondary_id"]
        if k == "protocol_cdn":
            z = zipfile.ZipFile(io.BytesIO(b))
            e = ET.fromstring(z.read("word/document.xml"))
            n = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
            tx = "".join(x.text or "" for x in e.iter("{"+n+"}t"))
            p = d["trail"]["publication_protocol"]
            ok &= all(x in tx for x in (p["id"], "148 patients", "PD-L1 expression status"))
        return ok,f"{k}: {note}"
    except Exception as e:
        return False,f"{r['id']}: {type(e).__name__}: {e}"


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--live",action="store_true",help="fetch the fixed public source snapshots")
    a=p.parse_args()
    d=json.loads((HERE/"evidence.json").read_text(encoding="utf-8"))
    offline(d)
    if a.live:
        with ThreadPoolExecutor(max_workers=8) as p:
            out=list(p.map(lambda x:live(d,x),d["sources"]))
        for _,line in out:
            print(line)
        if not all(g for g,_ in out):
            raise SystemExit("Review changed or unavailable source snapshots against the frozen evidence.")


if __name__=="__main__":
    main()
