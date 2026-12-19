#!/usr/bin/env python3
"""Revalidate local originals and printed locators; requires Python 3.9+ and Poppler."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import tempfile
import unicodedata
import xml.etree.ElementTree as ET

here = Path(__file__).resolve().parent
manifest = json.loads((here / "sources.json").read_text(encoding="utf-8"))
inputdata = json.loads((here / "inputs.json").read_text(encoding="utf-8"))
arg = argparse.ArgumentParser()
arg.add_argument("--source-dir", required=True, type=Path)
base = arg.parse_args().source_dir


def norm(s):
    return " ".join(unicodedata.normalize("NFKC", s).split())


def tx(e):
    return norm(" ".join(e.itertext()))


def parse(f):
    return ET.parse(base / f).getroot()


def hashfile(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tr_values(node):
    return [[tx(cell) for cell in row.findall("td")] for row in node.findall(".//tr")]


class CitationMeta(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.data = {}
    def handle_starttag(self, tag, attrs):
        d = dict(attrs)
        if tag == "meta" and "name" in d and "content" in d:
            self.data.setdefault(d["name"], []).append(norm(d["content"]))


out = {"snapshot_hash_matches": {}}
for d in manifest["documents"]:
    if d["local"] is None:
        continue
    path = base / d["local"]
    valid = hashfile(path) == d["sha256"]
    if not d.get("dynamic"):
        assert valid, path.name
    out["snapshot_hash_matches"][path.name] = valid

p = parse("petersen.xml")
pbase = p.find(".//table-wrap[@id='jad-55-jad160703-t001']")
pchange = p.find(".//table-wrap[@id='jad-55-jad160703-t002']")
assert "as mean (std)" in tx(pbase.find("caption"))
assert "as mean (stderr)" in tx(pchange.find("caption"))
assert re.search(r"Difference \(post [–-] pre\)", tx(pchange))
assert "Control ( n = 26) Treatment ( n = 35)" in tx(pbase)  # source order: control first
for key in ("RAID", "CSDD"):
    for label, element, fields in [
        ("Table_1_baseline", pbase, "sd"), ("Table_2_change_post_minus_pre", pchange, "se")
    ]:
        row = next(r for r in tr_values(element) if r and r[0] == key)
        pairs_control_first = [tuple(map(float, re.findall(r"[0-9.]+", value))) for value in row[1:3]]
        means, spread = tuple(zip(*pairs_control_first[::-1]))
        x = inputdata["petersen_2017"][label][key]
        assert list(means) == x["mean"] and list(spread) == x[fields], row
    assert float(row[3]) == inputdata["petersen_2017"]["Table_2_change_post_minus_pre"][key]["reported_p"]
out["petersen_Table1_Table2"] = "verified rows, arm order, scale, SD/SE headers and changes"

hsieh = parse("hsieh.xml")
xlink = "{http://www.w3.org/1999/xlink}href"
expected = {"F3": "ger-2023-0069-0008-529849_F03.jpg", "F5": "ger-2023-0069-0008-529849_F05.jpg"}
for label, name in expected.items():
    assert hsieh.find(f".//fig[@id='{label}']/graphic").attrib[xlink] == name
hsieh_text = tx(hsieh.find(".//body"))
assert "higher scores indicating more severe anxiety" in hsieh_text
assert re.search(r"MD\s*=\s*2\.80.*?2\.70,\s*2\.90", hsieh_text)
assert re.search(r"MD\s*=\s*5\.08.*?4\.88,\s*5\.29", hsieh_text)
assert "10.3233/JAD-160703" in tx(hsieh)
out["hsieh_JATS"] = {"fixed_figure_locators": expected, "pooled_figures": ["2.80 [2.70, 2.90]", "5.08 [4.88, 5.29]"]}
out["hsieh_study_figure_rows"] = "manual comparison with the publisher PDF page index, separate from PMC JATS"

du = parse("du.xml")
table = du.find(".//table-wrap")
rows = tr_values(table)
for k, where, how, n0, nc0, n1, nc1 in [
    ("Moyle et al. ( 2019 )", "Long-term care facilities", "Lifelike doll", "18", "18", "17", "15"),
    ("Olsen et al. ( 2016a )", "Nursing home", "Dog", "42", "41", "38", "38"),
    ("Olsen et al. ( 2016b )", "Day care center", "Dog", "30", "25", "28", "26"),
]:
    j = next(i for i,r in enumerate(rows) if r and re.sub(r"\s+", "", r[0]) == re.sub(r"\s+", "", k))
    assert rows[j][2:6] == [where, how, n0, nc0]
    assert rows[j+1][3:6] == ["Control", n1, nc1]
with tempfile.TemporaryDirectory() as work:
    prefix = Path(work) / "du-figure"
    subprocess.run(["pdfimages", "-f", "8", "-l", "9", "-j", str(base / "du.pdf"), str(prefix)], check=True)
    for name, digest in manifest["du_pdf_images_sha256"].items():
        assert hashfile(Path(work) / name) == digest, name
out["du_figure_check"] = "verified embedded image hashes of visually checked publisher PDF pages 8–9 and Table 1 XML"

moyle = tx(parse("moyle-nlm.xml").find(".//Abstract/AbstractText"))
assert "lifelike baby doll intervention" in moyle and "Thirty-five residents from five LTC facilities" in moyle
olsen = {i.findtext(".//PMID"): tx(i) for i in parse("olsen-nlm.xml").findall(".//PubmedArticle")}
assert "16 adapted day-care centers recruited respectively 42 (intervention group) and 38 (control group" in olsen["27155968"]
assert "Ten nursing homes" in olsen["26807956"] and "28 in the intervention group and 30 in the control group" in olsen["26807956"]
out["trial_abstracts"] = ["30474401 doll/35", "27155968 daycare/42/38", "26807956 nursing homes/28/30"]

mil = ET.fromstring(subprocess.check_output(["pdftotext", "-f", "3", "-l", "3", "-bbox-layout", str(base / "milnurs.pdf"), "-"]))
milv = [(float(n.attrib["xMin"]), float(n.attrib["yMin"]), tx(n)) for n in mil.findall(".//{http://www.w3.org/1999/xhtml}word")]
def row_at(y):
    selected = [(a,b,v) for a,b,v in milv if 185 < a < 275 and y < b < y + 2]
    return "".join(v for _,_,v in sorted(selected))
anxiety = row_at(306)
du_agitation = row_at(348)
assert anxiety == "2.80(2.70~2.90)61%", anxiety
assert du_agitation == "-0.35(-0.73~0.04)66%", du_agitation
out["military_nursing_table1_page3"] = {"Hsieh_anxiety": anxiety, "Du_agitation": du_agitation}

chen = CitationMeta()
chen.feed((base / "chen-doi.html").read_text(encoding="utf-8"))
assert chen.data["citation_doi"] == ["10.3760/cma.j.cn115682-20240709-03827"]
assert any("焦虑" in t and "2.80" in t and "2.70" in t and "2.90" in t for t in chen.data["citation_abstract"])
out["chen_publisher_abstract"] = "verified DOI and matching numeric triple in public citation_abstract metadata"
print(json.dumps(out, ensure_ascii=False, indent=2))
