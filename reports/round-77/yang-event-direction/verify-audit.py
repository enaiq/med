#!/usr/bin/env python3
"""Source terminal events, published risk-table transcription, and Fig 6 JPEG checks."""
from argparse import ArgumentParser
from collections import Counter
from csv import reader
from fractions import Fraction
from gzip import open as gzopen
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import json
from urllib.request import Request, urlopen
from shutil import copyfileobj
from PIL import Image

SOURCES = {
    "yang.pdf": ("https://jf2.hep.com.cn/c318a7e1d5064e78946bea7fac782919.pdf?response-content-disposition=attachment", "4dad6a010127900915ec3d951bfe129aef2dc4f4911e992e46612cf1a65eb2e4"),
    "GSE65858.gz": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE65nnn/GSE65858/matrix/GSE65858_series_matrix.txt.gz", "ff787eb1c3adc43aca01094d3bd9a83d120387f19a23c2b2afef3f3f715c9261"),
    "GSE41613.gz": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41613/matrix/GSE41613_series_matrix.txt.gz", "5ff6d4aa02979bb357b1baf54246280bc89f4312f32556aa4173d82d8c9d0548"),
    "GSE27020.gz": ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE27nnn/GSE27020/matrix/GSE27020_series_matrix.txt.gz", "07c4c02f7720ad21963bddc9370432fdcb580dbd83f24c58ee4f43f7275e6cda"),
}
JPG_SHA = "fc410f28b5b2b6d989596d6f129a03dc4dca6abf15644e1954c7c27cf525fecd"

# Published “number at risk”, rows High and Low, years 0 to 8 or 0 to 6.
TABLE = {
    "GSE41613": ([48,35,23,18,16,11,4,0,0], [49,44,42,39,36,25,10,0,0]),
    "GSE65858": ([135,116,83,23,5,3,0], [135,118,91,44,20,13,3]),
    "GSE27020": ([54,42,28,21,12,7,2,2,0], [55,51,43,31,16,9,1,0,0]),
}
WANTED = {
    "GSE41613": {"fu time", "vital"},
    "GSE65858": {"os", "os_event", "pfs", "pfs_event"},
    "GSE27020": {"dfs (months)", "dfs status (1 = recurred)"},
}

def digest(path):
    with path.open("rb") as f:
        return sha256(f.read()).hexdigest()

def geo(path, wanted):
    rows = {}
    with gzopen(path, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"): break
            if not line.startswith("!Sample_characteristics_ch1\t"): continue
            row = next(reader([line], delimiter="\t"))[1:]
            key = row[0].split(": ", 1)[0]
            if key in wanted:
                assert key not in rows and all(v.startswith(key + ": ") for v in row)
                rows[key] = [v.split(": ", 1)[1] for v in row]
    assert rows.keys() == wanted and len({len(v) for v in rows.values()}) == 1
    return rows

def tally(observed, flags, cutoffs):
    return {
        "first_event": float(min(t for t, e in zip(observed, flags) if e)),
        "first_censor": float(min(t for t, e in zip(observed, flags) if not e)),
        "N": len(flags), "total_events": sum(flags),
        "at_or_before_cutoff": {
            str(c): {"event":sum(t <= c and e for t,e in zip(observed,flags)),
                     "censor":sum(t <= c and not e for t,e in zip(observed,flags))}
            for c in cutoffs
        },
    }

def grid(times, step, count, inclusive=True):
    return [sum((t >= step*y if inclusive else t > step*y) for t in times)
            for y in range(count)]

def pixel_summary(jpg_path):
    out = {}
    with Image.open(jpg_path) as im:
        assert im.size == (1890,1738)
        rgb = im.convert("RGB")
        predicates = {
            "blue_km": lambda r,g,b:b>85 and r<150 and b-r>35 and b-g>20,
            "red_km": lambda r,g,b:r>170 and g<145 and b<155 and r-g>45,
            "blue_scatter": lambda r,g,b:b>120 and r<100 and g<100 and b-r>70,
            "gold_scatter": lambda r,g,b:r>170 and g>90 and b<135 and r-g>12 and g-b>35,
        }
        for name, box, cats in (
            ("E_one_year_at_unit_line", (786,619,799,627), ("blue_km","red_km")),
            ("E_one_year_expected_correct_KM", (786,648,799,663), ("blue_km","red_km")),
            ("F_early_status_scatter", (1315,682,1880,697), ("blue_scatter","gold_scatter")),
            ("F_later_status_scatter_positive_control", (1315,627,1880,677), ("blue_scatter","gold_scatter")),
        ):
            sub = list(rgb.crop(box).getdata())
            out[name] = {"box_xyxy_exclusive":box, "color_counts":
                         {cat:sum(predicates[cat](*rgb) for rgb in sub) for cat in cats}}
    return out

def audit(src, temp):
    for name,(url, expected) in SOURCES.items():
        p = src / name
        if not p.exists():
            if src != temp: raise FileNotFoundError(p)
            with urlopen(Request(url, headers={"User-Agent":"Mozilla/5.0"}), timeout=75) as f, p.open("wb") as w:
                copyfileobj(f,w)
        assert digest(p) == expected, f"Unexpected published bytes: {name}"
    run(["pdfimages","-f","7","-l","7","-j",str(src/"yang.pdf"),str(temp/"figure")], check=True)
    jpeg = temp/"figure-000.jpg"
    assert digest(jpeg) == JPG_SHA
    out = {"source_sha256": {**{n:v[1] for n,v in SOURCES.items()}, "fig6_embedded_jpeg":JPG_SHA},
           "figure_6_areas": pixel_summary(jpeg), "cohorts":{}}
    for series,(high,low) in TABLE.items():
        m = geo(src/(series+".gz"), WANTED[series])
        total = [a+b for a,b in zip(high,low)]
        n = len(total)
        item = {"published_high":high,"published_low":low,"published_total":total,
                "published_year_1_KM_if_all_pre_1yr_removals_events":[high[1]/high[0],low[1]/low[0]]}
        if series == "GSE65858":
            os = list(map(int,m["os"]))
            pfs = list(map(int,m["pfs"]))
            assert set(m["os_event"])==set(m["pfs_event"])=={"TRUE","FALSE"}
            e = [v=="TRUE" for v in m["os_event"]]
            item.update(os_fields=["os","os_event"], pfs_fields=["pfs","pfs_event"],
                        os_status_counts=Counter(m["os_event"]),
                        pfs_status_counts=Counter(m["pfs_event"]),
                        os_grid_day_365=grid(os,365,n), pfs_grid_day_365=grid(pfs,365,n),
                        os_grid_day_365_25=grid(os,Fraction(1461,4),n),
                        os_correct=tally(os,e,[365,545,546]), os_complement=tally(os,[not s for s in e],[365,545,546]))
            assert item["os_grid_day_365"]==total
        elif series == "GSE41613":
            t = list(map(Fraction,m["fu time"]))
            e = [v!="Alive" for v in m["vital"]]
            assert all(v == "Alive" or v.startswith("Dead") for v in m["vital"])
            item.update(fields=["fu time","vital"], event_counts=Counter(m["vital"]),
                        grid_calendar_year_30_day_month=grid(t,Fraction(487,40),n),
                        grid_twelve_months=grid(t,12,n),
                        events_all_cause=tally(t,e,[Fraction(487,40),12]))
            assert item["grid_calendar_year_30_day_month"]==total
        else:
            t = list(map(Fraction,m["dfs (months)"]))
            flags = m["dfs status (1 = recurred)"]
            assert set(flags)=={"0","1"}
            item.update(fields=["dfs (months)","dfs status (1 = recurred)"], recurrence_status=Counter(flags),
                        grid_calendar_year_30_day_month=grid(t,Fraction(487,40),n),
                        grid_twelve_months=grid(t,12,n),
                        area_summary=tally(t,[v=="1" for v in flags],[12]))
            assert item["grid_calendar_year_30_day_month"]==total
        out["cohorts"][series]=item
    return out

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path,help="Directory containing original PDF and three GEO matrices")
    p.add_argument("--work-dir",type=Path,help="Parent for temporary files if default /tmp is full")
    a=p.parse_args()
    with TemporaryDirectory(dir=a.work_dir) as tmp:
        temp=Path(tmp)
        print(json.dumps(audit(a.source_dir or temp,temp),sort_keys=True,indent=2))

if __name__=="__main__":
    main()
