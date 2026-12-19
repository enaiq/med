#!/usr/bin/env python3
"""Public-record audit of the SYSUCC-001 secondary report. No patient-level data."""
import argparse
import csv
import hashlib
import io
import json
import math
from decimal import Decimal
from pathlib import Path
from statistics import NormalDist
from urllib.parse import unquote
from urllib.request import Request, urlopen

Z = NormalDist().inv_cdf(0.975)

def min_events(lo, hi, half_round=0.0):
    # With model-based SE for the unit contrast of a binary Cox regressor,
    # observed information cannot exceed d/4. Same lower bound for standard
    # one-parameter profile-LR intervals follows by integrating the curvature.
    assert lo > half_round >= 0 and hi > lo
    log_width = math.log((hi + half_round)/(lo - half_round))
    return math.ceil((4*Z/log_width)**2)

def fetch(url):
    req = Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urlopen(req, timeout=25) as stream:
        return stream.read()

def media_bytes(path, source):
    original = fetch(source["url"]) if path == "download" else Path(path).read_bytes()
    assert hashlib.sha256(original).hexdigest() == source["sha256"], "Unexpected asset hash"
    return original

def graph_masks(original, dims):
    """Optional figure recomputation. Requires Pillow and NumPy."""
    import numpy as np
    from PIL import Image
    im = Image.open(io.BytesIO(original)).convert("RGB")
    assert list(im.size) == dims
    a = np.array(im, dtype=np.int16)
    r, g, b = a.transpose(2, 0, 1)
    return np.stack(((r-g >= 28) & (r-b >= 22) & (r >= 140),
                     (g-r >= 30) & (b-r >= 20) & (g >= 80)))

def image_audit(data, path):
    import numpy as np
    img = data["image_check"]
    masks = graph_masks(media_bytes(path, data["sources"]["figure3"]), data["sources"]["figure3"]["dimensions_px"])
    shape = masks.shape
    shifted = np.pad(masks, ((0,0),(1,1),(1,1)))
    nearby = np.logical_or.reduce([shifted[:,i:i+shape[1],j:j+shape[2]]
                                   for i in range(3) for j in range(3)])
    def metric(crop, dx, dy):
        x0,y0,x1,y1 = crop
        left = masks[:,y0:y1,x0:x1]
        right = masks[:,y0+dy:y1+dy,x0+dx:x1+dx]
        nl = nearby[:,y0:y1,x0:x1]
        nr = nearby[:,y0+dy:y1+dy,x0+dx:x1+dx]
        la = left.sum(axis=(1,2))
        ra = right.sum(axis=(1,2))
        overlap = (left & right).sum(axis=(1,2))
        exact = 2*overlap/(la+ra)
        loose = ((left & nr).sum(axis=(1,2)) + (right & nl).sum(axis=(1,2)))/(la+ra)
        return [(int(l),int(r),int(n),float(d),float(v))
                for l,r,n,d,v in zip(la,ra,overlap,exact,loose)]
    for j,pair in enumerate(("ab","cd","ef")):
        crop=img["crop_left_"+pair]
        xa,xb=img["search_dx"]
        ya,yb=img["search_dy"]
        candidates=[]
        for dx in range(xa,xb+1):
            for dy in range(ya,yb+1):
                stats=metric(crop,dx,dy)
                candidates.append((sum(q[3] for q in stats),dx,dy,stats))
        score,dx,dy,stats=max(candidates)
        print(pair, "best translation", dx, dy,
              "pixels A/B, overlap, Dice, symmetric 1px matching:", stats)
        assert abs(score-img["maximum_per_pair_sum_dice"][j]) < 2e-6
        if pair=="ab":
            assert [dx,dy]==img["exact_translation"]
            for expected, actual in zip(img["ab_matched"].values(),stats):
                assert list(actual[:3])==expected[:3]
                assert abs(actual[3]-expected[3])<1e-6 and actual[4]==expected[4]

    def read_axis(y, y_pair):
        y100,y0=y_pair
        return (y0-y)/(y0-y100)
    x=img["axis_a_60mo_xpx"]
    ya=img["axis_a_100px_0px"]
    band_a=(43,267)
    left_y=[band_a[0]+int(np.median(np.flatnonzero(c[band_a[0]:band_a[1],x]))) for c in masks]
    right_y=[band_a[0]+int(np.median(np.flatnonzero(c[band_a[0]:band_a[1],x+389]))) for c in masks]
    print("A/B at month 60, high/low approximate:", *(round(100*read_axis(y,ya),2) for y in left_y), "|", *(round(100*read_axis(y,ya),2) for y in right_y))
    assert left_y == right_y == [img["measured_a_60mo_y_px"][x] for x in ("high","low")]

    x=img["axis_d_108mo_xpx"]
    yd=img["axis_d_100px_0px"]
    band=(425,665)
    obs=[band[0]+math.floor(np.median(np.flatnonzero(c[band[0]:band[1],x]))+0.5) for c in masks]
    print("D at month 108, capecitabine/observation approximate:", *(round(100*read_axis(y,yd),2) for y in obs))
    assert obs == [img["measured_d_108mo_y_px"][x] for x in ("capecitabine","observation")]
    assert all(read_axis(y,yd)>=img["d_min_survival_for_event_bound"] for y in obs)

def preprint_audit(data, path):
    import fitz
    src=data["sources"]["preprint"]
    spec=data["image_check"]["preprint"]
    doc=fitz.open(stream=media_bytes(path,src),filetype="pdf")
    # Identify the figure by page and xref from the unchanged original PDF.
    assert (src["figure_xref"], *spec["width_height"]) in [(z[0], z[2], z[3]) for z in doc[16].get_images(full=True)]
    raw=doc.extract_image(src["figure_xref"])["image"]
    m=graph_masks(raw,spec["width_height"])
    x,y,u,v=spec["crop"]
    a=m[:,y:v,x:u]
    counts=a.sum(axis=(1,2))
    cand=[]
    xa,xb=spec["search_dx"]
    ya,yb=spec["search_dy"]
    for dx in range(xa,xb+1):
        for dy in range(ya,yb+1):
            b=m[:,y+dy:v+dy,x+dx:u+dx]
            right=b.sum(axis=(1,2))
            overlaps=(a&b).sum(axis=(1,2))
            scores=2*overlaps/(counts+right)
            cand.append((float(scores.sum()),dx,dy,scores.tolist(),right.tolist(),overlaps.tolist()))
    _,dx,dy,scores,right,overlap=max(cand)
    assert [dx,dy]==spec["best_translation"]
    pixel_counts=[list(map(int,c)) for c in zip(counts,right,overlap)]
    assert pixel_counts==list(spec["pixel_counts"].values())
    assert all(abs(a-b)<1e-6 for a,b in zip(scores,spec["scores"]))
    print("Preprint Figure 3 A/B",dx,dy,"red/cyan Dice:",scores)
    print("Extracted figure SHA (depends on PyMuPDF encoder):",hashlib.sha256(raw).hexdigest())

def verify_catalogs(data):
    matched = False
    for tag,spec in data["novelty_catalogs"].items():
        b = fetch(spec["url"])
        digest = hashlib.sha256(b).hexdigest()
        rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        field=[unquote(row.get(spec["field"]) or "").lower() for row in rows]
        hits = [x for x in data["scope_dois"] if any(x.lower() in f for f in field)]
        print(tag,len(rows),digest,"matches",hits)
        matched=matched or bool(hits)
    return matched

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input",type=Path,default=Path(__file__).with_name("evidence.json"))
    ap.add_argument("--image",nargs="?",const="download",help="Recompute overlays from official JPEG or local unmodified copy; requires NumPy and Pillow.")
    ap.add_argument("--preprint",nargs="?",const="download",help="Recompute overlays in Research Square PDF, page 17; additionally requires PyMuPDF.")
    ap.add_argument("--catalogs",action="store_true")
    args=ap.parse_args()
    data=json.loads(args.input.read_text(encoding="utf-8"))
    rs=data["at_risk"]
    assert rs["A"] == rs["B"]
    band = ("low","high")
    ag = lambda p:[a+b for a,b in zip(rs[p]["capecitabine"],rs[p]["observation"])]
    for s,dp,op in zip(band,("C","E"),("D","F")):
        assert ag(dp)==rs["A"][s]
        delta=[a-b for a,b in zip(ag(op),rs["B"][s])]
        assert delta[0]==0 and sum(n!=0 for n in delta)==(7 if s=="low" else 8)
        print("Risk counts, OS components minus Figure 3B",s,delta)
    st=data["posthoc_stats"]
    assert st["development_dfs_events"]+st["validation_dfs_events"]==st["total_dfs_events"]
    j=rs["months"].index(108)
    d=rs["D"]
    survival_floor=Decimal(str(data["image_check"]["d_min_survival_for_event_bound"]))
    # Standard KM with n initial and d failures by t: S(t) <= (n-d)/n.
    # For each arm, any additional deaths occur among people at risk at t.
    upper=sum(int((1-survival_floor)*v[0])+v[j] for v in d.values())
    assert upper==66
    print("Publication bounds low-risk OS events by",upper,"using the two Panel D curves.")
    for idx,row in enumerate(st["results"]):
        at_display=min_events(row["l"],row["u"])
        floor=min_events(row["l"],row["u"],0.005)
        incompatible=floor>row["maximum_events"]
        assert incompatible == (idx<4)
        print(row["stratum"],row["endpoint"],"minimum events without/with rounding:",at_display,floor,
              "vs reported-data upper bound",row["maximum_events"],"incompatible =",incompatible)
    tr=data["trial"]
    assert [a-b for a,b in zip(tr["randomized_arms"],tr["withdrew_before_initiation"])]==tr["fas_arms"]==tr["long_fas_arms"]
    assert sum(tr["randomized_arms"])==443 and sum(tr["fas_arms"])==434
    assert sum(tr["biomarker_strata"]) == tr["biomarker_evaluable"]
    print("randomized -> full analysis -> available 2025 follow-up:",sum(tr["randomized_arms"]),sum(tr["fas_arms"]),tr["long_followup_available"])
    cx=data["reference_trials"]["create_x"]
    for name in ("overall","tnbc"):
        a,b=(Decimal(str(x)) for x in cx[name+"_dfs_5y"])
        print("CREATE-X",name,"5-year DFS difference (percentage points):",a-b)
        assert a-b != Decimal(str(cx["citing_lancet_absolute_dfs_pp"]))
    if args.image:
        image_audit(data,args.image)
    if args.preprint:
        preprint_audit(data,args.preprint)
    return int(verify_catalogs(data)) if args.catalogs else 0

if __name__=="__main__":
    raise SystemExit(main())
