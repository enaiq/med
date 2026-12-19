#!/usr/bin/env python3
"""Verify public reference anchors. Optional: --cache RAW_DIRECTORY --offline."""
import argparse
from hashlib import sha256
from html import unescape
import json
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

here = Path(__file__).resolve().parent
manifest = json.loads((here / "sources.json").read_text())
D = json.loads((here / "inputs.json").read_text())
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--cache", type=Path)
p.add_argument("--offline", action="store_true")
args = p.parse_args()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pdftxt(path, page=None):
    page_args = [] if page is None else ["-f", str(page), "-l", str(page)]
    return subprocess.check_output(["pdftotext", *page_args, "-layout", str(path), "-"], text=True)


def htmltext(html):
    return " ".join(unescape(re.sub(r"<[^>]+>", " ", html)).split())


def includes(s, tokens):
    for token in tokens:
        require(token in s, f"missing anchor {token!r}")


def record_phase(reg, number, records):
    require(reg["protocolSection"]["identificationModule"]["nctId"] == number, "NCT identity")
    all_measures = reg["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    for result, expected in zip(all_measures, records):
        require(result["type"] == "PRIMARY" and "Change From Baseline" in result["title"] and "76" in result["timeFrame"], "primary 76-week change endpoint")
        require(result["dispersionType"] == "Standard Error" and result["paramType"] == "LEAST_SQUARES_MEAN", "registered scale is SE")
        measures = result["classes"][0]["categories"][0]["measurements"]
        require([float(v["value"]) for v in measures] == expected["values"], "model arm estimates")
        if "spread" in expected:
            require([float(v["spread"]) for v in measures] == expected["spread"], "registered arm SE")
        require([int(v["value"]) for v in result["denoms"][0]["counts"]] == expected["n"], "registered arm N")
        out = result["analyses"][0]
        require([float(out[k]) for k in ("paramValue","dispersionValue","ciLowerLimit","ciUpperLimit")] ==
                [expected["contrast"],expected["se"],*expected["ci"]], "registered contrast, SE and CI")
        if "p" in expected:
            require(float(out["pValue"]) == expected["p"], "registered P")


def separate_hta_sections(path):
    s3, s5, s6, s7 = (pdftxt(path, m) for m in (3,5,6,7))
    includes(s3, ["重复发表的文献"])
    includes(s5, ["Jeremic 2025", "21 236", "Jeremic 2024", "16 971", "Silva 2025"])
    includes(s6, ["P=0.96", "21.7%", "241/984", "28/1000", "268/853", "约为 7"])
    includes(s7, ["P=0.86", "RR=1.42", "1.84", "17.8%", "119/874", "17。同时"])


def verify_content(sid, path, blob):
    if sid == "fan_pdf":
        separate_hta_sections(path)
    elif sid == "silva_pdf":
        includes(pdftxt(path,9), ["Figure 5", "iADRS"])
    elif sid == "silva_figure":
        require(blob.startswith(b"\x89PNG\r\n\x1a\n"), "figure file is PNG")
    elif sid == "mintun":
        m = D["mintun_primary"]
        record_phase(json.loads(blob), "NCT03367403",
                     [{"values":m["group_estimates"],"spread":m["standard_errors"],"n":m["n"],
                       "contrast":m["contrast"],"se":m["contrast_se"],"ci":m["ci"],"p":m["p"]}])
    elif sid == "sims_registry":
        record_phase(json.loads(blob), "NCT04437511",
                     [{"values":s["change"],"n":s["any_postbaseline_n"],"contrast":s["contrast"],
                       "se":s["contrast_se"],"ci":s["ci"]} for s in D["sims_primary"].values()
                      if "any_postbaseline_n" in s])
    elif sid == "sims_jama":
        h = blob.decode("utf-8")
        rows = [htmltext(v) for v in re.findall(r"<tr[^>]*>(.*?)</tr>",h,re.S)]
        includes(" ".join(rows), ["Headache 119 (14.0) 86 (9.8)", "Symptomatic 52 (6.1) 1 (0.1)",
                                  "101.31 (18.23)", "98.88 (17.96)", "96.98 (20.87)",
                                  "93.82 (20.38)", "268 (31.4)", "119 (13.6)"])
        includes(htmltext(h), ["1.26", "4.28", "0.69"])
    elif sid == "pmda":
        includes(pdftxt(path,23), ["Table 14", "96.98", "93.82", "101.31", "98.88", "N = 583",
                                   "N = 653", "N = 418", "N = 444", "2.92 [1.508, 4.331]", "3.25 [1.883, 4.618]"])
    elif sid == "crossref":
        v = D["hta_review_versions"]
        m = json.loads(blob)["message"]
        require(m["DOI"].lower() == v["preprint_doi"], "medRxiv DOI")
        require(v["formal_doi"] in [r["id"].lower() for r in m["relation"]["is-preprint-of"]], "formal DOI relationship")
    elif sid == "medrxiv":
        s = re.sub(r"\s+"," ", pdftxt(path))
        require(re.search(r"16[,\s]?971",s) is not None, "16,971 participant label")
    elif sid == "jmir":
        el = ET.fromstring(blob)
        a = " ".join(" ".join(e.itertext()) for e in el.findall(".//abstract"))
        ids = [e.text for e in el.findall(".//article-id") if e.attrib.get("pub-id-type") == "doi"]
        require(D["hta_review_versions"]["formal_doi"] in ids, "JMIR DOI")
        includes(a, ["21,236", "26 studies"])
    elif sid == "tone":
        s = pdftxt(path,12)
        includes(s, ["Headache", "parison with the", "Lecanemab", "Donanemab", "1.42 (1.09, 1.84)", "0.86"])
    elif sid == "yuan":
        s = htmltext(blob.decode("utf-8"))
        includes(s, ["无论疾病基线和病理阶段如何", "认知和功能益处 [ 10 - 11 ]", "[10] Pfeifer M", "[11] Mintun MA", "[12] Sims JR"])


def get(item, tmp):
    name = item["file"]
    path = args.cache / name if args.cache else tmp / name
    if path.exists():
        return path, path.read_bytes()
    require(not args.offline, f"{path} absent and --offline set")
    req = Request(item["url"],headers={"User-Agent":"Mozilla/5.0 (public literature audit; validation of published references)"})
    with urlopen(req, timeout=30) as res:
        blob = res.read()
    tmp_path = tmp / name
    tmp_path.write_bytes(blob)
    return tmp_path, blob


with tempfile.TemporaryDirectory(prefix="med-r76-", dir=str(args.cache.parent) if args.cache else None) as temp:
    checked = {}
    for sid, item in manifest["snapshots"].items():
        try:
            path, blob = get(item, Path(temp))
            digest = sha256(blob).hexdigest()
            verify_content(sid, path, blob)
            checked[sid] = {"content_anchors_verified": True, "sha256": digest,
                            "snapshot_match": digest == item["sha256"]}
        except Exception as ex:
            checked[sid] = {"content_anchors_verified": False, "error": str(ex)}
    print(json.dumps({"checks": checked, "note": "Figure values are a visual transcription; the figure binary check covers its identity only. Publisher/API wrappers may change; compare anchors separately from byte identity."}, ensure_ascii=False, indent=2))
    if not all(v["content_anchors_verified"] for v in checked.values()):
        raise SystemExit(1)
