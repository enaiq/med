"""Check the CTR result versions, US results, published article, and protocol bytes."""
import argparse
from decimal import Decimal
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
D = Decimal


def norm(s):
    return " ".join(s.split())


class Cells(HTMLParser):
    """Extract individual TD cells without folding nested result tables into outer TDs."""
    def __init__(self, html):
        super().__init__()
        self.stack, self.cells = [], []
        self.feed(html)

    def handle_starttag(self, tag, attrs):
        if tag in ("td", "th"):
            self.stack.append((tag, []))

    def handle_data(self, data):
        if self.stack:
            self.stack[-1][1].append(data)

    def handle_endtag(self, tag):
        if self.stack and self.stack[-1][0] == tag:
            self.cells.append(norm("".join(self.stack.pop()[1])))


def next_value(seq, key):
    return seq[seq.index(key)+1]


def registr(outcome):
    groups = {i["id"]: i["title"] for i in outcome["groups"]}
    den = outcome["denoms"][0]["counts"]
    m = outcome["classes"][0]["categories"][0]["measurements"]
    a = outcome["analyses"][0]
    return {
        "timeframe": outcome["timeFrame"],
        "order": [groups[i] for i in a["groupIds"]],
        "n": [int(d["value"]) for d in den],
        "means": [i["value"] for i in m],
        "estimate": a["paramValue"],
        "ci": [a["ciLowerLimit"], a["ciUpperLimit"]],
        "se": a["dispersionValue"],
    }


def eu_endpoint(cells, week, marker, count=2):
    heads = [i for i,t in enumerate(cells) if t == "End point title"]
    idx = next(i for i in heads if marker in cells[i+1] and f"Week {week}" in cells[i+1])
    nxt = next((i for i in heads if i>idx), len(cells))
    win = cells[idx:nxt]
    k = win.index(f"Week {week}")
    n = win.index("Number of subjects analysed")
    return {
        "timeframe": next_value(win, "End point timeframe"),
        "display_order": next_value(win, "Comparison groups"),
        "specification": next_value(win, "Analysis specification"),
        "n": [int(re.match(r"\d+", t)[0]) for t in win[n+1:n+count+1]],
        "means": [t.split()[0] for t in win[k+1:k+count+1]],
        "estimate": next_value(win, "Point estimate"),
        "ci": [next_value(win, label) for label in ("lower limit", "upper limit")],
        "se": next_value(win, "Dispersion value"),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, help="optional directory of public source snapshots")
    args = p.parse_args()
    manifest = json.loads((ROOT / "sources.json").read_bytes())["artifacts"]
    inp = json.loads((ROOT / "inputs.json").read_bytes())
    raw, checks = {}, {}
    for id, src in manifest.items():
        f = args.cache/src["file"] if args.cache else None
        if f and f.is_file():
            b = f.read_bytes()
        else:
            req = Request(src["url"], headers={"User-Agent": "Mozilla/5.0"})
            with urlopen(req, timeout=30) as resp:
                b = resp.read()
        raw[id] = b
        sha = hashlib.sha256(b).hexdigest()
        checks[id] = {"sha256": sha, "matches_snapshot_bytes": sha==src["sha256"]}

    us = {}
    for trial in ("CREAD","CREAD2"):
        j = json.loads(raw[trial.lower() + "_us"])
        proto, res = j["protocolSection"], j["resultsSection"]
        s = inp[trial]
        assert proto["identificationModule"]["nctId"]==s["nct"]
        assert proto["designModule"]["enrollmentInfo"]["count"]==sum(s["randomized"])
        g = res["participantFlowModule"]["periods"][0]["milestones"]
        get = lambda kind: [int(k["numSubjects"]) for k in next(i["achievements"] for i in g if i["type"]==kind)]
        assert get("STARTED")==s["randomized"] and get("COMPLETED")==s["registry_completed"]
        safety = [k["seriousNumAtRisk"] for k in res["adverseEventsModule"]["eventGroups"]]
        assert safety==s["safety"]
        o = registr(res["outcomeMeasuresModule"]["outcomeMeasures"][0])
        assert o["order"]==["Placebo","Crenezumab"]
        assert o["n"]==s["visit_observed"] and o["means"]==s["adjusted_mean"]
        assert o["estimate"]==s["p_minus_c"] and o["ci"]==s["ci_p_minus_c"] and o["se"]==s["se"]
        assert f"Week {s['reported_primary_week']}" in o["timeframe"]
        us[trial] = o
        if trial=="CREAD2":
            assert "BN29552" in proto["statusModule"]["whyStopped"]

    eu = {}
    for key in ("cread_eu", "cread2_eu_v1", "cread2_eu_v2"):
        parser = Cells(raw[key].decode("utf-8"))
        cells = parser.cells
        s = inp["CREAD2" if key.startswith("cread2") else "CREAD"]
        fields = eu_endpoint(cells,s["reported_primary_week"],"Clinical Dementia Rating-Sum of Boxes")
        assert fields["n"]==s["visit_observed"]
        assert list(map(D,fields["means"]))==list(map(D,s["adjusted_mean"]))
        assert D(fields["estimate"])==D(s["p_minus_c"])
        assert list(map(D,fields["ci"]))==list(map(D,s["ci_p_minus_c"]))
        for area,n in s["eu_selected_enrollment_areas"].items():
            assert f"{area}: {n}" in cells
        preassign = next_value(cells,"Screening details")
        assert f'{s["eu_reported_centres"]} center' in preassign
        eu[key] = {"version": next_value(cells,"Results version number"),
                   "publication": next_value(cells,"This version publication date"),
                   "endpoint": fields}
        if key=="cread2_eu_v2":
            adas = eu_endpoint(cells,77,"(ADAS-Cog-13)")
            ex = s["secondary_positive_control"]
            assert list(map(D,adas["means"]))==list(map(D,ex["adjusted_mean"]))
            assert D(adas["estimate"])==D(ex["p_minus_c"])
            assert adas["display_order"].startswith("Placebo")
            eu["cread2_adas_cog13_control"] = adas
    old, new = [eu[k]["endpoint"] for k in ("cread2_eu_v1","cread2_eu_v2")]
    assert old["display_order"].startswith("Placebo") and new["display_order"].startswith("Crenezumab")
    assert [k for k in old if old[k]!=new[k]]==["display_order"]
    assert eu["cread2_eu_v1"]["publication"]=="11 Jun 2020"
    assert eu["cread2_eu_v2"]["publication"]=="05 Aug 2020"

    app = ET.fromstring(raw["jama_nlm"]).find(".//article")
    assert "10.1001/jamaneurol.2022.2909" in [i.text for i in app.findall(".//article-id")]
    paras = [norm(" ".join(q.itertext())) for q in app.findall(".//p")]
    assert any("194 sites in 30 countries" in s and "209 sites in 27 countries" in s for s in paras)
    assert any("a preplanned interim analysis for futility" in s.lower() and "on CREAD study data" in s for s in paras)
    assert any("no participants reached week 105" in s for s in paras)
    assert any("November 14, 2022" in s and "protocol supplement" in s for s in paras)

    yang = ET.fromstring(raw["yang_nlm"]).find(".//article")
    pp = [norm(" ".join(q.itertext())) for q in yang.findall(".//body//p")]
    f = next(s for s in pp if "only 2 of the 8 placebo subjects" in s)
    assert all(x in f for x in ("16 received crenezumab", "17 of 20", "5 of the 9",
                                "14 of 19", "3 of 5", "14 of 15", "5 of 6"))
    assert any("70 received crenezumab and 28 received placebo" in q for q in pp)
    assert any("0.0035" in q and "0.01" in q for q in pp)
    assert any("Fisher exact test was used" in q for q in pp)

    txt = subprocess.check_output(["pdftotext", "-f", "119", "-l", "120", "-layout", "-", "-"],
                                  input=raw["cread2_protocol"]).decode()
    content = norm(txt)
    assert "6.4.1 Primary Efficacy Endpoint" in content
    assert "to Week 105. For this primary outcome measure" in content
    print(json.dumps({"sha256_checks": checks, "us": us, "eu": eu,
                      "protocol_primary_week": 105, "protocol_pdf_pages_checked": [119,120],
                      "publication_and_yang_rows_checked": True},
                     ensure_ascii=False, indent=2))


if __name__=="__main__":
    main()
