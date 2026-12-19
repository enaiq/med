#!/usr/bin/env python3
"""Reproduce Chen and Liu aggregate audit without reading any IDAT payload."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
from io import BytesIO
import itertools
import json
from pathlib import Path
import re
from time import sleep
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PM = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9581020.1/"
XML_FILE = "PMC9581020.1.xml"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
XL = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
SCAN = re.compile(r"^(GSM[0-9]+)_(\d+_R\d+C\d+)_(Red|Grn)\.idat\.gz$")
args = argparse.ArgumentParser()
args.add_argument("--inputs", type=Path, help="optional cache directory (file names in inputs-sha256)")
args.add_argument("--offline", action="store_true", help="read only from --inputs")
opts = args.parse_args()


def fetch(name_url):
    name, url = name_url
    f = opts.inputs / name if opts.inputs else None
    if f and f.is_file():
        return name, f.read_bytes()
    if opts.offline:
        raise FileNotFoundError(name)
    for ii in range(3):
        try:
            req = Request(url, headers={"User-Agent":"Academic audit of published metadata/1.0"})
            with urlopen(req, timeout=25) as res:
                blob = res.read(6_000_001)
            if len(blob) > 6_000_000:
                raise ValueError("unexpected large metadata response")
            return name, blob
        except OSError:
            if ii == 2:
                raise
            sleep(1 + ii)


def geo_urls(gse):
    return {
        f"{gse}.files": f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/filelist.txt",
        f"{gse}.series": f"{GEO}?acc={gse}&targ=self&form=text&view=full"
    }


def xlsx_rows(data):
    with ZipFile(BytesIO(data)) as book:
        ss = ET.fromstring(book.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in item.iter(XL + "t")) for item in ss]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
    for row in sheet.iter(XL + "row"):
        rx = []
        for c in row:
            v = c.find(XL + "v")
            if v is None:
                rx.append(None)
            elif c.get("t") == "s":
                rx.append(strings[int(v.text)])
            else:
                rx.append(int(v.text))
        yield rx


def series(data, name):
    fields = data.decode("utf-8", errors="replace").splitlines()
    assert any(x == "^SERIES = " + name for x in fields), name
    title, = [x.partition(" = ")[2] for x in fields if x.startswith("!Series_title = ")]
    ids = {x.partition(" = ")[2] for x in fields if x.startswith("!Series_sample_id = ")}
    return title, ids


def manifest(data):
    d = {}
    for line in data.decode("utf-8").splitlines():
        fields = line.split("\t")
        if len(fields) < 5 or fields[0] != "File":
            continue
        m = SCAN.fullmatch(fields[1])
        if not m:
            continue
        gsm, pos, color = m.groups()
        a = d.setdefault(pos, {})
        assert color not in a
        a[color] = (gsm, int(fields[3]))
    assert d and all(set(rec) == {"Red", "Grn"} and rec["Red"][0] == rec["Grn"][0] for rec in d.values())
    gsm = {rec["Red"][0] for rec in d.values()}
    assert len(gsm) == len(d)
    return d, gsm


def pct(ok, n):
    return round(100 * ok / n, 8)


def err_compatible(n, p):
    d = Decimal(p)
    q = Decimal(1).scaleb(d.as_tuple().exponent)
    return [errors for errors in range(n + 1)
            if (Decimal(100) * (n - errors) / n).quantize(q, rounding=ROUND_HALF_UP) == d]


def reported_errors(n, p, cells, prose=None):
    return {"n": n, "reported_accuracy_percent":p,
        "error_rows":len(cells), "listed_errors":sum(cells),
        "micro_accuracy_from_listed_errors_percent":pct(n - sum(cells), n),
        "same_n_rounding_compatible_error_counts":err_compatible(n, p),
        **({"prose_error_samples":prose, "micro_accuracy_from_prose_errors_percent":pct(n - prose, n)} if prose else {})}


def main():
    files = dict(fetch((p, PM+p)) for p in (XML_FILE, "Table1.XLSX","Table2.XLSX"))
    rows = list(xlsx_rows(files["Table1.XLSX"]))[2:]
    counts = {row[1]:row[2] for row in rows}
    train, tune, *test = counts
    assert (train,tune) == ("GSE90496","GSE109379") and len(test) == 11
    urls = {k:v for g in counts for k,v in geo_urls(g).items()}
    # Domestic conference abstract quotes this accession as n=1,104.
    wrong = "GSE109387"
    urls[f"{wrong}.series"] = geo_urls(wrong)[f"{wrong}.series"]
    # Sequential GEO Accession Display requests respect the site's public service limits.
    with ThreadPoolExecutor(max_workers=4) as e:
        files.update(e.map(fetch, ((k,v) for k,v in urls.items() if k.endswith(".files"))))
    files.update(fetch((k,v)) for k,v in urls.items() if k.endswith(".series"))
    info = {}
    for g in counts:
        title, ids = series(files[g+".series"],g)
        md, raw_ids = manifest(files[g+".files"])
        assert ids == raw_ids, g
        assert counts[g] <= len(md), g
        info[g] = (title, md, ids)
    bad_title, bad_ids = series(files[wrong+".series"],wrong)
    cross = {}
    for a,b in itertools.combinations(counts, 2):
        if a not in [train,tune] and b not in [train,tune] and not (info[a][1].keys() & info[b][1].keys()):
            continue
        da,db = info[a][1],info[b][1]
        keys = da.keys() & db.keys()
        cross[a,b] = {
            "common_physical_array_positions":len(keys),
            "same_gsm":len(info[a][2] & info[b][2]),
            "matched_positions_with_equal_red_and_green_published_file_sizes":sum(
                all(da[k][color][1] == db[k][color][1] for color in ("Grn","Red")) for k in keys),
            "lower":max(0, counts[a] + counts[b] - (len(da) + len(db) - len(keys))),
            "upper":min(counts[a],counts[b],len(keys))}
    assert all(not (info[a][1].keys() & info[b][1].keys()) for a,b in itertools.combinations(test,2))
    by_test = []
    for g in test:
        d = cross[train,g]
        assert not d["same_gsm"]
        by_test.append({
            "archive":g, "archive_arrays":len(info[g][1]), "stated_used":counts[g],
            "with_training":d, "with_tuning":cross[tune,g]})
    logical_n = sum(counts[g] for g in test)
    lower = sum(x["with_training"]["lower"] for x in by_test)
    upper = sum(x["with_training"]["upper"] for x in by_test)
    assert logical_n == 1200

    root = ET.fromstring(files[XML_FILE])
    body = root.find("body")
    all_p = [" ".join("".join(p.itertext()).split()) for p in body.iter("p")]
    original_prose = ("there are 79 samples that were incorrectly classified",
                      "A total of 26 samples were misclassified",
                      "96.58%","99.2%","87.0%","independent test set")
    for k in original_prose:
        assert any(k.lower() in s.lower() for s in all_p), k
    tabs = dict((p.get("id"),p) for p in body.iter("table-wrap"))
    train_err, test_err = [[int("".join(tr.findall("td")[-1].itertext())) for tr in tabs[n].findall(".//tbody/tr")]
                           for n in ("T1","T2")]
    s2_rows = list(xlsx_rows(files["Table2.XLSX"]))[2:]
    assert all(len(row)==3 and isinstance(row[2],int) for row in s2_rows)
    assert len({tuple(row[:2]) for row in s2_rows}) == len(s2_rows)
    tune_err = [row[2] for row in s2_rows]
    return {
        "chen": {
            "archive_totals": {g:len(info[g][1]) for g in counts},
            "training_vs_tuning":cross[train,tune],
            "test_cohorts_pairwise_zero_physical_overlap_pairs":len(list(itertools.combinations(test,2))),
            "with_training_by_test_archives":by_test,
            "test_deduplicating_training_overlap_bound": {
                "n":logical_n, "lower":lower,"upper":upper,
                "lower_percent":pct(lower,logical_n), "upper_percent":pct(upper,logical_n),
                "possible_remaining_arrays_lower":logical_n-upper,"possible_remaining_arrays_upper":logical_n-lower},
            "error_arithmetic":{
                "train":reported_errors(counts[train],"99.2",train_err),
                "tuning":reported_errors(counts[tune],"87.0",tune_err,79),
                "test":reported_errors(logical_n,"96.58",test_err,26)},
            "conference_accession_check": {
                "conference_entry":"203, Development of a DNA methylation-Classification Model for Brain Tumors",
                "printed_n":1104, "printed_accession":wrong, "archived_title":bad_title, "archived_n":len(bad_ids),
                "journal_accession":tune,"journal_archive_n":len(info[tune][1])}},
        "hong_kong_med_j_2024_contrast":{
            "transcription": "pp.30–32, printed counts; 2023 Cancers 15:4880 §3.2",
            "laboratory_runs": 97+16+11,
            "main_n":97, "control_n":16, "technical_repeat_n":11,
            "strict_above_0_9":{"n":64,"domestic_printed_percent":65,"source_2023_printed_percent":66,
                                 "arithmetic_percent":pct(64,97)},
            "above_0_6":{"n":73,"arithmetic_percent":pct(73,97)},
            "informative_combined":{"n":65+8+12,"arithmetic_percent":pct(65+8+12,97)},
            "alternative_diagnosis":{"n":12,"of_all_percent":pct(12,97),"of_informative_percent":pct(12,85)}},
        "inputs-sha256":{k:sha256(v).hexdigest() for k,v in files.items()}}


if __name__ == "__main__":
    import sys
    sys.stdout.write(json.dumps(main(), indent=2, ensure_ascii=False, sort_keys=True)+"\n")
