#!/usr/bin/env python3
"""Recalculate the published CHARLS PAF arithmetic from repository cells.
python verify.py [--source-dir DIR | --refetch]
External modes re-extract both articles' versioned PMC XML; standard library only.
"""
from argparse import ArgumentParser
from decimal import Decimal as D, ROUND_HALF_UP
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import re
import sys
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

HERE=Path(__file__).resolve().parent
SOURCES=dict(chen="https://pmc-oa-opendata.s3.amazonaws.com/PMC10410793.1/PMC10410793.1.xml",
             zhou="https://pmc-oa-opendata.s3.amazonaws.com/PMC12329568.1/PMC12329568.1.xml")
PERCENT=D(100)

def xmltext(e):
    return " ".join(" ".join(e.itertext()).split())

def rows(root,table):
    wrap=root.find(".//table-wrap[@id='%s']"%table)
    return [[xmltext(cell) for cell in row] for row in wrap.findall(".//tbody/tr")]

def normalize(s):
    if s.startswith("Excessive alcohol"):
        return "alcohol abuse"
    if s.startswith("Air pollution"):
        return "air pollution"
    return s.lower()

def extract(blobs):
    c=ET.fromstring(blobs["chen"]); z=ET.fromstring(blobs["zhou"])
    formulas=["".join(c.find(".//disp-formula[@id='E%s']"%i).itertext()).strip() for i in (1,2,3)]
    assert "OverallweightedPAF=1−∏(1−wePAFe)" in formulas[1]
    assert "(1−communality)" in " ".join(xmltext(p) for p in c.findall(".//body//p"))
    zrr={normalize(r[0]):{"rr_china":r[3].split()[0] if r[3] else None,"rr_latest_meta_analysis":r[2].split("(")[0].strip()}
         for r in rows(z,"alz70542-tbl-0001") if len(r)==4}
    zp={normalize(r[0]):{"prevalence_pct":r[3],"communality_pct":r[4]}
        for r in rows(z,"alz70542-tbl-0002") if len(r)==5}
    zs={normalize(r[0]):{"chen_reprinted_weighted_paf_pct":r[3],"zhou_weighted_paf_pct":r[4]}
        for r in rows(z,"alz70542-tbl-0003") if len(r)==5}
    cz={}
    for r in rows(c,"T1"):
        if r[0]=="Overall":
            chen_total=r[5]
        if not re.match(r"\d",r[1]):
            continue
        name=normalize(r[0])
        a=dict(zip(("rr","prevalence_pct","communality_pct","unweighted_paf_pct","weighted_paf_pct"),[r[1].split()[0]]+r[2:6]))
        cz[name]={"chen":a,"zhou":zrr[name]|zp[name]|zs[name]}
    assert len(cz)==12 and len(zp)==12 and len(zrr)==12
    assert set(cz)==set(zp)==set(zrr)==set(zs)-{"weighted overall paf"}
    return {"chen_total_weighted_paf_pct":chen_total,
            "zhou_total_weighted_paf_pct":zs["weighted overall paf"]["zhou_weighted_paf_pct"],
            "zhou_reprinted_chen_total_weighted_paf_pct":zs["weighted overall paf"]["chen_reprinted_weighted_paf_pct"],
            "factors":cz}

def rounded(x,k="0.1"):
    return str(x.quantize(D(k),rounding=ROUND_HALF_UP))

def half_interval(shown):
    """Closed outer envelope of nearest-decimal display."""
    x=D(shown); h=D(5).scaleb(x.as_tuple().exponent-1)
    return (x-h,x+h)

def levi(p,rr):
    x=p/PERCENT*(rr-1); return PERCENT*x/(1+x)

def wtp(c,mode):
    return 1-c/PERCENT if mode=="1-c" else c/PERCENT

def aggregate(a):
    return PERCENT*(1-prod(1-p/PERCENT for p in a))

def from_points(us,cs,mode):
    return aggregate(wtp(c,mode)*u for u,c in zip(us,cs))

def outer_envelope(u_boxes, c_boxes, mode):
    weighted_bounds=[]
    for us, cs in zip(u_boxes,c_boxes):
        corner=[u*wtp(c,mode) for u,c in product(us,cs)]
        weighted_bounds.append((min(corner),max(corner)))
    return tuple(aggregate(b[i] for b in weighted_bounds) for i in (0,1))

def from_rr_envelope(d):
    u_boxes=[]
    for p,rr in d:
        possible=[levi(a,b) for a,b in product(half_interval(p),half_interval(rr))]
        u_boxes.append((min(possible),max(possible)))
    return u_boxes

def calculations(data):
    names=list(data["factors"]); c=[r["chen"] for r in data["factors"].values()]
    z=[r["zhou"] for r in data["factors"].values()]
    cs=[D(r["communality_pct"]) for r in c]
    us=[D(r["unweighted_paf_pct"]) for r in c]
    rrus=[levi(D(r["prevalence_pct"]),D(r["rr"])) for r in c]
    cbox=[half_interval(r["communality_pct"]) for r in c]
    ubox=[half_interval(r["unweighted_paf_pct"]) for r in c]
    part={mode:{"chen_total_using_printed_unweighted_paf_percent":rounded(from_points(us,cs,mode),"0.000001"),
                "chen_total_using_levin_paf_from_printed_prevalence_rr_percent":rounded(from_points(rrus,cs,mode),"0.000001"),
                "chen_printed_cells_rounding_envelope_percent":[rounded(x,"0.000001") for x in outer_envelope(ubox,cbox,mode)]}
          for mode in ("1-c","c")}
    assert part["1-c"]["chen_printed_cells_rounding_envelope_percent"]==["49.914488","50.371984"]
    # Existence witness: no inference about unpublished exact inputs.
    uw=us.copy()
    uw[names.index("smoking")]=D("12.19")
    assert [rounded(x) for x in uw]==[r["unweighted_paf_pct"] for r in c]
    witness_total=from_points(uw,cs,"c")
    joint=[witness_total*u/sum(uw) for u in uw]
    rr_w=[1+(u/(PERCENT-u))/(D(r["prevalence_pct"])/PERCENT) for u,r in zip(uw,c)]
    assert [rounded(x) for x in rr_w]==[r["rr"] for r in c]
    assert [rounded(x) for x in joint]==[r["weighted_paf_pct"] for r in c]
    assert rounded(witness_total)==data["chen_total_weighted_paf_pct"]
    col_losses=sum(D(r["weighted_paf_pct"]) for r in c)
    assert col_losses==D(data["chen_total_weighted_paf_pct"])
    same_c=all(a["communality_pct"]==b["communality_pct"] for a,b in zip(c,z))
    same_parts=all(a["weighted_paf_pct"]==b["chen_reprinted_weighted_paf_pct"] for a,b in zip(c,z))
    assert same_c and same_parts
    assert data["chen_total_weighted_paf_pct"]==data["zhou_reprinted_chen_total_weighted_paf_pct"]
    zpref=[(b["prevalence_pct"], b["rr_china"] or b["rr_latest_meta_analysis"]) for b in z]
    z_us=[levi(D(p),D(rr)) for p,rr in zpref]
    z_cbox=[half_interval(r["communality_pct"]) for r in z]
    z_t={mode:{"point_reconstructed_from_zhou_tables_1_and_2_percent":rounded(from_points(z_us,cs,mode),"0.000001"),
        "display_precision_envelope_percent":[rounded(y,"0.000001") for y in outer_envelope(from_rr_envelope(zpref),z_cbox,mode)]} for mode in ("1-c","c")}
    zshown=half_interval(data["zhou_total_weighted_paf_pct"])
    z0=[D(y) for y in z_t["1-c"]["display_precision_envelope_percent"]]
    z1=[D(y) for y in z_t["c"]["display_precision_envelope_percent"]]
    assert z0[0]<zshown[0]<zshown[1]<z0[1] and (zshown[1]<z1[0] or z1[1]<zshown[0])
    sum_c=sum(cs)/PERCENT
    sum_min=sum(l for l,h in cbox)/PERCENT
    sum_max=sum(h for l,h in cbox)/PERCENT
    delta=max(D(0),sum_max-5)
    return {"chen_2023":part,"reverse_weight_witness":{"total_percent":rounded(witness_total,"0.000001"),
            "smoking_unweighted_paf_percent":"12.19",
            "rr_backsolved":{name:rounded(rr,"0.000001") for name,rr in zip(names,rr_w)},
            "matches_all_12_displayed_chen_weighted_pafs":True,
            "factor_values_percent":{name:rounded(p) for name,p in zip(names,joint)}},
           "chen_table1_printed_12_unweighted_pafs_sum_percent":rounded(sum(us)),
           "chen_table1_printed_12_weighted_pafs_sum_percent":rounded(col_losses),
           "labeled_communalities_conditional_PCA_check":{"sum_of_12_from_table":rounded(sum_c,"0.000"),
                "sum_rounding_envelope":[rounded(sum_min,"0.000"),rounded(sum_max,"0.000")],
                "max_absolute_off_diagonal_correlation_if_standard_loadings_on_correlation_matrix":rounded(delta*D(11)/7,"0.000000001")},
           "zhou_2025":{"all_12_communalities_reused":same_c,
                "same_12_chen_weighted_pafs_reprinted":same_parts,
                "chen_reprinted_total_percent":data["zhou_reprinted_chen_total_weighted_paf_pct"],
                "zhou_reported_updated_total_percent":data["zhou_total_weighted_paf_pct"],"updated_total_arithmetic":z_t}}

def main():
    p=ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group()
    g.add_argument("--refetch",action="store_true");g.add_argument("--source-dir",type=Path);args=p.parse_args()
    data=json.loads((HERE/"cells.json").read_text(encoding="utf-8"))
    if args.source_dir or args.refetch:
        blobs={}
        for name,url in SOURCES.items():
            if args.source_dir:
                bs=(args.source_dir/("chen.xml" if name=="chen" else "contrast.xml")).read_bytes()
            else:
                with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0 (academic replication)"}),timeout=60) as r:
                    bs=r.read()
            print(name,sha256(bs).hexdigest(),file=sys.stderr)
            blobs[name]=bs
        assert extract(blobs)==data
    print(json.dumps(calculations(data),indent=2,ensure_ascii=False))
if __name__=="__main__":
    main()
