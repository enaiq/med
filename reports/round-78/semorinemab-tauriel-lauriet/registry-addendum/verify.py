"""Verify Table 3 identifiers against the public trial registers (stdlib only)."""
import argparse
import base64
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen

SOURCE = "https://jcpu.cpu.edu.cn/cn/article/doi/10.11665/j.issn.1000-5048.2024010202"
DOI = "10.11665/j.issn.1000-5048.2024010202"
API = "https://clinicaltrials.gov/api/v2/studies/"
TRIAL_NAMES = {"NCT02820896": "phase1.json", "NCT03289143": "tauriel.json",
               "NCT03828747": "lauriet.json"}
PHASES = {"Ⅱ期临床": {"PHASE2"}, "Ⅱ期临床(失败)": {"PHASE2"},
          "Ⅰ期临床": {"PHASE1"}, "Ⅰb/Ⅱa期临床": {"PHASE1", "PHASE2"}}


class Cells(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.active = False

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.rows.append([])
        elif tag == "td":
            self.rows[-1].append("")
            self.active = True

    def handle_data(self, data):
        if self.active:
            self.rows[-1][-1] += data

    def handle_endtag(self, tag):
        if tag == "td":
            self.active = False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, help="optional source-snapshot directory")
    args = ap.parse_args()
    sources = {}

    def fetch(name, url):
        path = args.cache / name if args.cache else None
        if path and path.is_file():
            b = path.read_bytes()
        else:
            req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urlopen(req, timeout=30) as r:
                b = r.read()
        sources[name] = {"url": url, "sha256": hashlib.sha256(b).hexdigest()}
        return b

    raw_page = fetch("cpbmu.html", SOURCE).decode("utf-8")
    match = re.search(r"""article_meta_data\s*=\s*['"]([^'"]{100,})""", raw_page)
    data = json.loads(base64.b64decode(match.group(1)))
    assert data["doi"] == DOI
    table, = (x for x in data["tableList"] if x["tagId"] == "Table3")
    cells = Cells()
    cells.feed(table["contentCn"])
    headers, *rows = cells.rows
    assert headers[1] == "药物名称" and headers[3:] == ["研发阶段", "NCT编号"]
    assert len(rows) == 8

    trials = {}
    registered_outcomes = {}

    def trial(nct):
        if nct not in trials:
            name = TRIAL_NAMES.get(nct, f"reg{nct[3:]}.json")
            item = json.loads(fetch(name, API + nct))["protocolSection"]
            assert item["identificationModule"]["nctId"] == nct
            trials[nct] = {
                "phases": item["designModule"]["phases"],
                "enrollment": item["designModule"]["enrollmentInfo"],
                "posted_update": item["statusModule"]["lastUpdatePostDateStruct"]["date"],
                "primary_outcome_count": len(item["outcomesModule"].get("primaryOutcomes", [])),
            }
            registered_outcomes[nct] = item["outcomesModule"].get("primaryOutcomes", [])
        return trials[nct]

    comparisons = []
    for col in rows:
        assert len(col) == 5
        _, drug, _, published_phase, nct = (c.strip() for c in col)
        regs = trial(nct)["phases"]
        comparisons.append({
            "drug": drug, "published_phase": published_phase, "nct": nct,
            "registered_phases": regs,
            "matches_inclusive_phase": PHASES[published_phase].issubset(regs),
        })
    assert [v["nct"] for v in comparisons if not v["matches_inclusive_phase"]] == ["NCT02820896"]
    semorinemab = {nct: trial(nct) for nct in TRIAL_NAMES}
    assert [v["enrollment"] for v in semorinemab.values()] == [
        {"count": n, "type": "ACTUAL"} for n in (74, 457, 272)
    ]
    assert [v["phases"] for v in semorinemab.values()] == [["PHASE1"], ["PHASE2"], ["PHASE2"]]
    o1, o2 = (registered_outcomes[nct] for nct in list(TRIAL_NAMES)[:2])
    assert "Adverse Events" in o1[0]["measure"] and "Day 134" in o1[0]["timeFrame"]
    assert "CDR-SB" in o2[0]["measure"] and "73 Weeks" in o2[0]["timeFrame"]
    o3 = registered_outcomes["NCT03828747"]
    assert len(o3) == 2 and all("Week 49" in o["timeFrame"] and "Week 61" in o["timeFrame"] for o in o3)
    assert all(code in o["measure"] for code, o in zip(("ADAS-Cog11", "ADCS-ADL"), o3))
    semorinemab["NCT02820896"]["focal_primary"] = {"domain": "adverse events", "through_day": 134}
    semorinemab["NCT03289143"]["focal_primary"] = {"domain": "CDR-SB", "week": 73}
    semorinemab["NCT03828747"]["focal_primary"] = {"domains": ["ADAS-Cog11", "ADCS-ADL"], "weeks": [49, 61]}
    print(json.dumps({
        "article_doi": data["doi"], "table": "Table 3",
        "phase_column": headers[3], "id_column": headers[4],
        "inclusive_phase_matches": sum(x["matches_inclusive_phase"] for x in comparisons),
        "printed_row_comparisons": comparisons, "semorinemab_registrations": semorinemab,
        "retrieved_sources": sources,
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
