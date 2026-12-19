#!/usr/bin/env python3
"""Reconstruct published aggregate comparisons; no individual records required."""
import argparse
import csv
import hashlib
import html
import io
import json
import math
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
F = E["facts"]
S = E["sources"]


def halfup(value, places=0):
    return Decimal(str(value)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def pearson_binary(events, sizes):
    event_total = sum(events)
    size_total = sum(sizes)
    stat = 0.0
    for event, size in zip(events, sizes):
        mu = size * event_total / size_total
        stat += (event-mu)**2/mu + ((size-event)-(size-mu))**2/(size-mu)
    if len(events) == 2:
        return math.erfc(math.sqrt(stat / 2))
    if len(events) == 3:
        return math.exp(-stat / 2)
    raise ValueError("Only 2×2 and 3×2 Pearson cases are needed here")


def fisher_two_sided(events, sizes):
    r, s = sizes
    k = sum(events)
    c = math.comb
    observed = c(r,events[0]) * c(s,events[1])
    numerators = (c(r,x) * c(s,k-x) for x in range(max(0,k-s),min(r,k)+1))
    return float(Fraction(sum(m for m in numerators if m <= observed),c(r+s,k)))


def numeric():
    fl = F["guide_fingerprints"]
    for key in ["percent","hr","ci95"]:
        assert fl["p66"][key] == fl["p75"][key], key
    assert fl["p66"]["treatment_labels"] != fl["p75"]["treatment_labels"]
    assert fl["p66"]["citation"] == 30 and fl["p75"]["citation"] == 53
    m = F["margul"]
    assert m["percent_mis_open"] == fl["p66"]["percent"]
    assert m["hr_mis_open"] == fl["p66"]["hr"]
    assert m["ci"] == fl["p66"]["ci95"]
    print("Guideline pages 66/75 numeric fingerprint; Margul corroborated:",m["percent_mis_open"],m["hr_mis_open"],m["ci"])
    assert fl["next_paragraph"]["citation"] == 54
    assert sum(F["li"]["n"]) == 2268 and F["li"]["eligibility_excluded_concurrent_chemoradiotherapy"]

    d = F["stars"]
    n = d["n"]
    e = d["distant_events"]
    got = [float(halfup(a*100/b,1)) for a,b in zip(e,n)]
    wrong = [float(halfup(a*100/b,1)) for a,b in zip(e,d["printed_prose_distant_denominator"])]
    assert got == d["printed_distant_percentage"]
    assert all(a != b for a,b in zip(got,wrong))
    assert (sum(n),sum(e)) == (1048,98)
    assert [a+b+c for a,b,c in zip(e,d["recurrence_local"],d["recurrence_unknown"])] == d["recurrence_all"]
    print("STARS RT/CCRT/SCRT, percentages with true vs printed denominators:",got,wrong)
    for name, i, expected in (("SCRT vs RT",0,0.0543021166),("SCRT vs CCRT",1,0.0353565851)):
        es, ns = (e[2],e[i]), (n[2],n[i])
        value = pearson_binary(es,ns)
        assert abs(value-expected) < 2e-10
        assert float(halfup(value,2)) == d["printed_prose_distant_p_scrt_vs_rt_ccrt"][i]
        other_n = (d["printed_prose_distant_denominator"][2],d["printed_prose_distant_denominator"][i])
        print(name, "Pearson",value,"Fisher",fisher_two_sided(es,ns),"Pearson with wrong denominators",pearson_binary(es,other_n))
    p_distant = pearson_binary(e,n)
    p_any = pearson_binary(d["recurrence_all"],n)
    assert abs(p_distant-0.0785041081) < 2e-10 and abs(p_any-0.0373982540) < 2e-10
    print("Omnibus P: distant only",p_distant,"any recurrence",p_any)

    death_all = [a+b for a,b in zip(d["supplement_death_tumour"],d["supplement_death_other"])]
    assert death_all == [42,35,30] and sum(death_all) == 107 and sum(d["main_table_os_event"]) == 102
    print("STARS main-table OS vs supplementary cause sums", d["main_table_os_event"],death_all)
    assert sum(d["safety"]["n"]) == 921

    w = F["weng"]
    assert [x-y for x,y in zip(w["n_randomized"],w["excluded_after_randomization"])] == w["n_labelled_itt"]
    assert [x-y for x,y in zip(w["n_labelled_itt"],w["switch_after_itt"])] == w["n_pp"]
    assert sum(w["n_randomized"]) == 337 and sum(w["n_labelled_itt"]) == 329
    assert w["abstract_five_year_os_pct"] == w["pfs_five_year_pct"]
    assert w["abstract_five_year_os_pct"] != w["os_five_year_pct"]
    delta = [float(halfup(a-b,1)) for a,b in zip(w["os_five_year_pct"],w["abstract_five_year_os_pct"])]
    assert delta == [3.1,2.4]
    upper_margin_distance = w["declared_pfs_margin_hr"] - w["pfs_unadjusted"]["ci"][1]
    assert abs(upper_margin_distance-0.013)<1e-10
    print("Weng abstract 'OS', PFS, and body OS:",w["abstract_five_year_os_pct"],w["pfs_five_year_pct"],w["os_five_year_pct"],
          "OS differences (pp)",delta,"unadjusted PFS upper CI to margin",upper_margin_distance)


def download(url):
    rq = urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(rq,timeout=25) as r:
        return r.read()


def digest(data, expected, label):
    obtained = hashlib.sha256(data).hexdigest()
    assert obtained == expected,(label,expected,obtained)
    print("original bytes",label,obtained)


def text_pages(data):
    assert data.startswith(b"%PDF")
    r = subprocess.run(["pdftotext","-layout","-","-"],input=data,capture_output=True,check=True)
    return r.stdout.decode("utf-8").split("\f")


def squash(s):
    return " ".join(s.split())


def need(text, anchors):
    text = squash(text)
    for value in anchors:
        assert value in text, value


def stars_public_file(m, local_path=None):
    if local_path:
        return Path(local_path).read_bytes()
    try:
        page = download(m["public_parent"].split("#")[0]).decode("utf-8",errors="replace")
        urls = re.findall(r'''https://cdn\.jamanetwork\.com/[^"'\s<>]+''',page)
        for u in urls:
            if m["publisher_basename"] in u and "?" in u:
                raw = download(html.unescape(u))
                if raw.startswith(b"%PDF"):
                    return raw
    except (OSError,ValueError):
        pass
    try:
        raw = download(m["pmc_link"])
        if raw.startswith(b"%PDF"):
            return raw
    except (OSError,ValueError):
        pass
    raise SystemExit("Open the public JAMA article's Supplements, download the corresponding PDF, and pass the --stars-protocol or --stars-results local path.")


def stars_source_check(p_file, s_file):
    p_info = S["stars"]["supplementary_protocol"]
    s_info = S["stars"]["supplementary_results"]
    p_bytes = stars_public_file(p_info,p_file)
    s_bytes = stars_public_file(s_info,s_file)
    digest(p_bytes,p_info["sha256"],"STARS protocol/SAP PDF")
    digest(s_bytes,s_info["sha256"],"STARS supplements PDF")
    p = text_pages(p_bytes)
    s = text_pages(s_bytes)
    need(p[77],["3.1. Primary endpoint","Distant metastasis-free survival (DMFS)"])
    need(p[97],["moved from primary","December, 2015","changed from 5 years to 3 years"])
    need(s[8],["Distant recurrencec 37 (10.6) 38 (11.0) 23 (6.5)",
               "Death from tumor 39 (11.1) 34 (9.9) 27 (7.6)",
               "Death from othersd 3 (0.9) 1 (0.3) 3 (0.8)"])
    need(s[9],["0.91 (0.64-1.29) 0.59 0.80 (0.56-1.14) .21"])
    print("STARS SAP and primary numerical anchors OK")


def stable_sources():
    g = S["guidance"]; g_raw = download(g["url"]); digest(g_raw,g["sha256"],"guideline PDF")
    p = text_pages(g_raw)
    triple = r"81\.3%\s*vs\.?\s*90\.8%[^0-9]+HR\s*2\.14[^0-9]+95%CI\s*1\.36[～~–-]3\.38"
    assert re.search(triple,squash(p[65]),re.I)
    assert re.search(triple,squash(p[74]),re.I)
    need(p[65],["肿瘤≥2cm","[30]"])
    need(p[74],["[53]","[54]","3~6个疗程","不劣于"])
    need(p[99],["[30] Margul DJ","5502-5502"])
    need(p[100],["[53] Huang H","[54] Li S,Hu T,Chen Y","e73837"])
    l = S["li"]; l_bytes = download(l["pdf"]); digest(l_bytes,l["sha256"],"Li cohort PDF")
    # Two-column PLoS PDF, use plain reading order for this clause.
    l_txt = subprocess.run(["pdftotext","-","-"],input=l_bytes,capture_output=True,check=True).stdout.decode()
    need(l_txt,["2,268 eligible cases","received concurrent chemoradiotherapy"])
    w = S["weng"]; w_s = download(w["supp_file"]); w_x = download(w["xml"])
    digest(w_s,w["supp_sha256"],"Weng supplement PDF")
    digest(w_x,w["xml_sha256"],"Weng journal XML")
    t = text_pages(w_s)
    need(t[5],["90.6% vs 90.0%","93.7% vs 92.4%","0.933 (0.461 to 1.887)","0.826 (0.357 to 1.911)"])
    root = ET.fromstring(w_x)
    abstracts = " ".join(" ".join(a.itertext()) for a in root.findall(".//abstract"))
    assert re.search(r"five.year OS was 90\.6% versus 90\.0%",squash(abstracts),re.I)
    print("Guideline, Li and Weng primary text anchors OK")


def catalogue_checks():
    for q in E["novelty"]["public_catalogues"]:
        raw = download(q["url"])
        sha = hashlib.sha256(raw).hexdigest()
        rs = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        ds = [(r[q["doi_column"]] or "").lower().strip().split("doi.org/")[-1] for r in rs]
        match = sorted(set(E["novelty"]["exact_doi_targets"]).intersection(ds))
        if sha == q["sha256"]:
            assert len(rs) == q["rows"] and ds[0] == q["first_doi"] and not match
        print(q["name"],"row count",len(rs),"sha256",sha,"positive control",q["first_doi"] in ds,"matches",match)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--originals",action="store_true",help="verify public stable PDF/XML anchors and hashes (requires pdftotext)")
    parser.add_argument("--stars",action="store_true",help="verify STARS publisher supplements separately")
    parser.add_argument("--stars-protocol",help="local Supplement 1 PDF, optional instead of public source download")
    parser.add_argument("--stars-results",help="local Supplement 2 PDF, optional instead of public source download")
    parser.add_argument("--catalogues",action="store_true",help="refresh DOI match against original public CSV catalogues")
    a = parser.parse_args()
    numeric()
    if a.originals:
        stable_sources()
    if a.stars or a.stars_protocol or a.stars_results:
        stars_source_check(a.stars_protocol,a.stars_results)
    if a.catalogues:
        catalogue_checks()
