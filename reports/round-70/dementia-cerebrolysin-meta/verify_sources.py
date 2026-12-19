#!/usr/bin/env python3
"""Validate pinned public article versions and machine-readable source locations."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree

p = argparse.ArgumentParser()
p.add_argument("--source-dir", type=Path, default=Path("raw"))
p.add_argument("--strict-bytes", action="store_true")
args = p.parse_args()
src = args.source_dir
meta = json.loads(Path(__file__).with_name("sources.json").read_text())
status, faults = {}, []

for name, item in meta["downloaded"].items():
    path = src / name
    if not path.is_file():
        faults.append(f"{name}: missing file")
        continue
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    status[name] = {"sha256": h, "bytes": path.stat().st_size,
                    "exact_version": h == item["sha256"]}
    if args.strict_bytes and not status[name]["exact_version"]:
        faults.append(f"{name}: byte fingerprint changed")


def pdf(name, first, last=None):
    return subprocess.check_output(
        ["pdftotext", "-layout", "-f", str(first), "-l", str(last or first),
         str(src / name), "-"], text=True)


def read(name):
    return (src / name).read_text()


def squish(s):
    return re.sub(r"\s+", "", s).replace(chr(4), "-").replace("−", "-").replace("¼", "=")


anchors = {}


def test(name, s, needles):
    s = squish(s)
    anchors[name] = list(needles)
    for n in needles:
        if squish(n) not in s:
            faults.append(f"{name}: missing anchor {n!r}")


test("wei2006 pp713–714", pdf("wei2006.pdf", 2, 3),
     ["672例病人参与Meta分析", "CGIC得分≤3", "1.801", "0.881", "1.862"])
test("wei2006 p715", pdf("wei2006.pdf", 4),
     ["27(70)轻2925", "重1313", "69(95)轻3434", "重119", "2(83)轻41",
      "重10", "101(242)98(248)轻6760", "中4051", "重1322", "627人"])
test("wei2007 p631", pdf("gauthier-mirror.pdf", 3),
     ["21(61.8)344(21.1)19", "68(76.4)8951(57.2)89", "47(63.5)7429(41.4)70",
      "37(61.7)6012(20.0)60", "53(71.6)7449(60.5)80", "39(60.0)6512(20.7)58",
      "772patients", "ADAS-cog850.04", "890.88", "Se=0.61"])
test("wei2007 p633", pdf("gauthier-mirror.pdf", 5),
     ["Panissetetal.(2002)0.920.87", "Fixedeffectestimate-1.600.54"])
test("Alsulaimani 2021 printed tables", pdf("als2021.pdf", 4, 5),
     ["Xiaoetal.(1999)China147", "213214", "402407"])
jats = ElementTree.fromstring(read("als2021.xml"))
test("Alsulaimani 2021 published text", " ".join(
     "".join(n.itertext()) for n in jats.findall(".//p")),
     ["with809participants", "with427participants",
      "with147participants", "with379participants"])
figlist = subprocess.check_output(["pdfimages", "-f", "7", "-l", "8", "-list",
                                   str(src / "als2021.pdf")], text=True)
test("Alsulaimani 2021 original image planes", figlist,
     ["70image15002014rgb", "81image15001300rgb"])
test("Alvarez and Gauthier primary abstracts", read("upstream-pm.xml"),
     ["16420392", "20500802", "25832905", "0.038", "0.0031", "0.1710", "4.98"])
test("Rüther publication identifiers", read("origin-parent-pm.xml"),
     ["11005546", "11552768", "12456069", "17318304", "101patients", "109patients"])
trial_text = pdf("nihr2017.pdf", 38, 52)
test("NIHR 2017 common primary cohort", trial_text,
     ["Alvarezetal.", "Alvarez", "201142", "279", "Placebo(69)"])
if (src / "ad2018-cma.html").is_file():
    test("2018 national guideline actual paragraph", read("ad2018-cma.html"),
         ["2项针对具有神经保护和神经修复功能的脑蛋白水解物", "10.1111/j.1468-1331.2006.01222.x",
          "Cerebrolysin in mild-to-moderate"])
else:
    test("2018 national guideline bibliography copy", read("ad2018.html"),
         ["A 24-week, double-blind, placebo-controlled study of three dosages of Cerebrolysin",
          "Cerebrolysin in mild-to-moderate"])

print(json.dumps({"verified_sources": status, "machine_readable_anchors": anchors,
                  "human_verification_locations": meta["manual"], "failures": faults},
                 ensure_ascii=False, indent=2))
if faults:
    raise SystemExit(1)
