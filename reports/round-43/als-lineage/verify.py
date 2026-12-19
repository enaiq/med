#!/usr/bin/env python3
"""Aggregate-only verification. Requires Python 3.10+, Poppler, NumPy, Pillow and SciPy."""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import zipfile
from decimal import Decimal
from xml.etree import ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
import numpy as np
from PIL import Image
from scipy.ndimage import find_objects, label
from scipy.optimize import linear_sum_assignment

here=Path(__file__).resolve().parent
platforms=("GPL24676","GPL16791")
PB=("GPL6947","GPL10558")
IDS=("GSE112676","GSE112680","GSE112681")
labels=("ALS","CON","MIM")

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(4<<20),b""):
            h.update(chunk)
    return h.hexdigest()

def get_sources(cache, offline):
    m=json.loads((here/"sources.json").read_text(encoding="utf-8"))
    for k,item in m["files"].items():
        p=cache/k
        if not p.exists():
            if offline: raise FileNotFoundError(k)
            temp=p.with_suffix(p.suffix+".part")
            with urlopen(Request(item["url"],headers={"User-Agent":"Med/1.0 public-data research"}),timeout=90) as response, temp.open("wb") as f:
                for chunk in iter(lambda:response.read(4<<20),b""):
                    f.write(chunk)
            temp.replace(p)
        if p.stat().st_size!=item["bytes"] or sha(p)!=item["sha256"]:
            raise ValueError(f"Source changed: {k}; verify with publisher, do not silently substitute.")
    return m

def read_matrix(path):
    metadata={}
    with gzip.open(path,"rt",encoding="utf-8",errors="replace") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"): break
            if not l.startswith("!Sample_"): continue
            name,*v=next(csv.reader([l.rstrip("\r\n")],delimiter="\t"))
            if name=="!Sample_characteristics_ch1":
                name+="/"+v[0].partition(": ")[0].casefold()
                v=[x.partition(": ")[2] for x in v]
            metadata.setdefault(name.removeprefix("!Sample_"),v)
    n=len(metadata["geo_accession"])
    assert all(len(v)==n for v in metadata.values())
    return metadata

def characteristics(m,key):
    return m[f"characteristics_ch1/{key}"]

def workbook_profiles(cache):
    # Use the exact numbers stored in the publisher's OOXML rather than binary float approximations.
    ns={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "r":"http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    with zipfile.ZipFile(cache/"gong2026.supp.xlsx") as z:
        shared=ET.fromstring(z.read("xl/sharedStrings.xml"))
        texts=["".join(x.itertext()) for x in shared.findall("m:si",ns)]
        rels={x.attrib["Id"]:x.attrib["Target"] for x in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        refs={s.attrib["name"]:rels[s.attrib["{"+ns["r"]+"}id"]]
              for s in ET.fromstring(z.read("xl/workbook.xml")).findall("m:sheets/m:sheet",ns)}
        out={}
        expected_cols=["NFE2L2","FDX1","LIPT1","GLS","DLST"]
        paper_series={"Table S5":"GSE112681","Table S6":"GSE112680","Table S7":"GSE112676"}
        locations={}
        for name in paper_series:
            dest=refs[name]
            dest=dest.lstrip("/") if dest.startswith("/") else "xl/"+dest
            sheet=ET.fromstring(z.read(dest))
            result=Counter()
            for row in sheet.findall("m:sheetData/m:row",ns):
                no=int(row.attrib["r"])
                vals={}
                for cell in row.findall("m:c",ns):
                    col=re.match(r"^[A-Z]+",cell.attrib["r"]).group()
                    if col not in "ABCDEF" or len(col)!=1: continue
                    val=cell.findtext("m:v",None,ns)
                    if val is None: continue
                    kind=cell.attrib.get("t","n")
                    vals[col]=texts[int(val)] if kind=="s" else val if kind=="str" else Decimal(val)
                if no==1: assert paper_series[name] in vals["A"]
                if no==3: assert [vals[c] for c in "BCDEF"]==expected_cols
                if no>=4 and vals.get("A") in {"ALS","CTRL"}:
                    assert all(isinstance(vals[c],Decimal) for c in "BCDEF")
                    result[tuple(vals[c] for c in "ABCDEF")]+=1
            out[name]=result
            locations[name]=dest
    P,A,B=(out[name] for name in ("Table S5","Table S6","Table S7"))
    def by_group(x):
        return {g:sum(n for r,n in x.items() if r[0]==g) for g in ("ALS","CTRL")}
    return {"source":"Supplementary Table S5 (training), S6 and S7 (validation) in Gong & Wei",
            "definition":"row 4 onward, group in A and five exact stored decimal values in B:F, multiset equality without row order",
            "worksheet_ooxml":locations,
            "counts_by_table":{name:by_group(v) for name,v in out.items()},
            "repeated_profiles_within_table":{name:v.total()-len(v) for name,v in out.items()},
            "training_intersection_with_S6":by_group(P&A),"training_intersection_with_S7":by_group(P&B),
            "validation_intersection":(A&B).total(),"train_minus_two_validations":(P-(A+B)).total(),
            "two_validations_minus_train":((A+B)-P).total()}

def km_med(vals,event):
    times=defaultdict(Counter)
    for t,c in vals:
        times[t][c]+=1
    n=len(vals)
    s=1.0
    for t,c in sorted(times.items()):
        s*=1-c[event]/n
        if s<=0.5: return round(t,6)
        n-=c.total()
    return None

def blood(cache):
    memberships={}
    relations={}
    for series in IDS:
        t=(cache/(series+".txt")).read_text(encoding="utf-8")
        memberships[series]=set(re.findall(r"^!Series_sample_id = (GSM\d+)\s*$",t,re.M))
        relations[series]=sorted(re.findall(r"^!Series_relation = (?:SubSeries of: |SuperSeries of: )(GSE\d+)\s*$",t,re.M))
    assert relations["GSE112681"]==["GSE112676","GSE112680"]
    assert all(relations[c]==["GSE112681"] for c in IDS[:2])
    assert memberships[IDS[0]]|memberships[IDS[1]]==memberships[IDS[2]]
    groups={}
    values={}
    for child,p in zip(IDS[:2],PB):
        m=read_matrix(cache/f"GSE112681-{p}.matrix.gz")
        gs=m["geo_accession"]
        assert set(gs)==memberships[child]
        assert len(gs)==len(set(gs))
        assert set(m["platform_id"])=={p}
        g,t,c=[characteristics(m,k) for k in ("diagnosis","survival_yr","censored")]
        groups[child]=Counter(g)
        values[child]=[(float(t_),c_) for g_,t_,c_ in zip(g,t,c) if g_=="ALS" and c_ in {"0","1"} and t_!="NA"]
    groups[IDS[2]]=groups[IDS[0]]+groups[IDS[1]]
    values[IDS[2]]=values[IDS[0]]+values[IDS[1]]
    result={
        "accession_membership": {
            "children_shared":len(memberships[IDS[0]]&memberships[IDS[1]]),
            "parent_equals_child_union":True,
            "parent_minus_child_union":len(memberships[IDS[2]]-(memberships[IDS[0]]|memberships[IDS[1]])),
            "child_counts_shared_with_parent":{k:len(memberships[k]&memberships[IDS[2]]) for k in IDS[:2]},
        },
        "source_diagnosis_counts": {k:{g:groups[k][g] for g in labels} for k in IDS},
        "published_training_normal_or_ALS_counts_Gong":{
            "total":groups[IDS[2]]["ALS"]+groups[IDS[2]]["CON"],
            "overlap_with_each_published_test_at_GSM_level":{k:{g:groups[k][g] for g in ("ALS","CON")} for k in IDS[:2]},
        },
        "all_available_ALS_followup_in_sources": {
            k:{"n":len(v),"risk_at_0_4_8_12_16":[sum(t>=z for t,c in v) for z in (0,4,8,12,16)],
               "censored_field_counts":dict(sorted(Counter(c for t,c in v).items())),
               "pooled_km_median_if_event_is_0_or_1":{str(e):km_med(v,str(e)) for e in range(2)}}
            for k,v in values.items()
        },
    }
    return result,values

def png_array(p):
    with Image.open(p) as im:
        return np.asarray(im.convert("RGB"),dtype=np.int16)

def color_group_split(a, box):
    x0,y0,x1,y1=box
    red,green,blue=np.moveaxis(a[y0:y1,x0:x1],-1,0)
    low=np.where(np.any((green-red>65)&(blue-red>65)&(green>135),axis=0))[0]+x0
    high=np.where(np.any((red-green>65)&(red-blue>65)&(red>165),axis=0))[0]+x0
    x=float((int(low[-1])+int(high[0]))/2)
    return {"first_last_low_x":[int(low[0]),int(low[-1])],
            "first_last_high_x":[int(high[0]),int(high[-1])],
            "transition_x":x, "axis_fraction_from_low_side":round((x-x0)/(x1-1-x0),6)}

def marker_centers(a,box):
    x0,y0,x1,y1=box
    r,g,b=np.moveaxis(a[y0:y1,x0:x1],-1,0)
    colors={"0":(g-r>46)&(g-b>13)&(g>65)&(r<125),
            "1":(b-g>24)&(b-r>37)&(g<110)&(r<100)}
    by_color={}
    for code,mask in colors.items():
        ls,_=label(mask)
        centers=[]
        for j,sl in enumerate(find_objects(ls),1):
            yy=np.where(ls[sl]==j)[0]
            if len(yy)>=6:
                centers.append(y0+sl[0].start+float(yy.mean()))
        by_color[code]=sorted(centers)
    return by_color

def pdf_text(pdf,p):
    return " ".join(subprocess.check_output(["pdftotext","-f",str(p),"-l",str(p),str(pdf),"-"],text=True).split())

def figure_analysis(cache, values):
    assert "GSE112676" in pdf_text(cache/"PMC10628000.pdf",6)
    assert "0.95" in pdf_text(cache/"PMC10628000.pdf",9)
    assert "GSE112681" in pdf_text(cache/"PMC10628000.pdf",10)
    assert "primary training dataset" in pdf_text(cache/"gong2026.pdf",2)
    assert "External dataset validation" in pdf_text(cache/"gong2026.pdf",5)
    assert "external validation cohort" in pdf_text(cache/"PMC8119763.pdf",3)
    assert "546 ALS" in pdf_text(cache/"liu-ferro.pdf",2)
    assert "tracheostomy" in pdf_text(cache/"van2018.pdf",2)
    with TemporaryDirectory(prefix="als-med-plot-",dir=cache.parent) as tmp:
        prefix=Path(tmp)/"native"
        subprocess.run(["pdfimages","-f","10","-l","10","-png",str(cache/"PMC10628000.pdf"),str(prefix)],check=True)
        p=Path(str(prefix)+"-000.png")
        raster=png_array(p)
        image_hash=sha(p)
    assert raster.shape==(2462,1986,3)
    starts={"D":{"L":236,"H":161},"G":{"L":205,"H":28}}
    t4={"D":{"L":49,"H":30},"G":{"L":49,"H":7}}
    # Risk curves and scatter plots are separate panels in the same publisher object.
    settings={
        "C":{"score_box":[175,442,834,587],"obs_box":[174,593,836,683],"y0":730},
        "F":{"score_box":[175,983,834,1130],"obs_box":[174,1135,836,1224],"y0":1274},
    }
    checks={}
    for name,s in settings.items():
        result={"positions":s, "risk_curve_split":color_group_split(raster,s["score_box"]),
                "observed_color_counts":Counter(), "source_assignment":{}}
        obs=marker_centers(raster,s["obs_box"])
        result["observed_color_counts"]={"green":len(obs["0"]),"blue":len(obs["1"])}
        for source, vals in values.items():
            settings_out={}
            for flip in (False,True):
                out={}
                for bit, color in (("0","green"),("1","blue")):
                    obs_y=obs[bit]
                    y0=s["y0"]
                    y1=s["obs_box"][1]
                    y2=s["obs_box"][3]
                    # Retain mark centers above the lower crop edge. Axis calibration fixed from ticks, before candidate assignment.
                    exp_y=sorted(y0-8.22*t for t,c in vals if (c==bit)!=flip and y1<y0-8.22*t<y2-1)
                    if exp_y and obs_y:
                        m=np.abs(np.array(obs_y)[:,None]-np.array(exp_y)[None,:])
                        i,j=linear_sum_assignment(m)
                        dist=m[i,j]
                    else: dist=np.array([])
                    out[color]={"expected_centers":len(exp_y),"observed_centers":len(obs_y),
                        "one_to_one_within_2px":int(np.sum(dist<=2)),
                        "median_error_px":round(float(np.median(dist)),4) if len(dist) else None,
                        "max_error_px":round(float(np.max(dist)),4) if len(dist) else None}
                settings_out["as_drawn" if not flip else "swapped_colors"]=out
            result["source_assignment"][source]=settings_out
        checks[name]=result
    return {"printed_risk_table_first_2_columns_at_0_and_4_years":{k:[v,t4[k]] for k,v in starts.items()},
            "native_pdf_page":10,"native_object_dimensions_xy":[1986,2462],"pdfimages_png_sha256":image_hash,
            "aggregate_followup_color_checks":checks}

def platform_records(cache, s):
    m=read_matrix(cache/f"GSE153960-{s}.matrix.gz")
    return [{"gsm":a,"key":k,"person":d,"category":g,"region":t,"platform":s}
            for a,k,d,g,t in zip(m["geo_accession"],*(characteristics(m,f) for f in ("sample id alt","subject id","group","tissue")))]

def groups(db,category,platform,broad):
    d=[r for r in db if r["platform"]==platform]
    if category=="control": return [r for r in d if r["category"]=="Non-Neurological Control"]
    return [r for r in d if (r["category"].split(", ")[0]=="ALS Spectrum MND" if broad else r["category"]=="ALS Spectrum MND")]

def joined_sets(L,R):
    result={}
    for fields,name in [(("gsm",),"same_gsm"),(("key",),"same_recorded_assay_id"),
                        (("person",),"same_donor"),(("person","region"),"same_donor_and_region")]:
        def key(r): return tuple(r[f] for f in fields)
        a={key(r) for r in L if r["person"] not in {"","NA"}}
        b={key(r) for r in R if r["person"] not in {"","NA"}}
        result[name]=len(a&b)
    return result

def overlap_lower_bound(L,R,reported):
    """Exact minimum common donor IDs under exclusions from each eligible stratum.
    For a common person, drop every eligible record on either side to eliminate overlap.
    Distinct donors have disjoint deletion cost; the DP enumerates two independent budgets.
    """
    quota=(len(L)-reported[0],len(R)-reported[1])
    if min(quota)<0: return None
    counts=[Counter(r["person"] for r in data) for data in (L,R)]
    shared=sorted(set(counts[0])&set(counts[1]))
    states={(0,0):0}
    for d in shared:
        updated=dict(states)
        for (a,b),n in states.items():
            x,y=counts[0][d],counts[1][d]
            for aa,bb in ((a+x,b),(a,b+y)):
                if aa<=quota[0] and bb<=quota[1]:
                    updated[(aa,bb)]=max(updated.get((aa,bb),0),n+1)
        states=updated
    return {"maximum_discarded_eligible_libraries_by_platform":list(quota),
            "shared_donors_lower_bound":len(shared)-max(states.values())}

def autopsy(cache):
    all_records=sum([platform_records(cache,p) for p in platforms],[])
    idx=defaultdict(list)
    for r in all_records:
        idx[r["key"]].append(r)
    with gzip.open(cache/"GSE153960.processed.gz","rt") as f:
        name,*header=f.readline().rstrip("\r\n").split("\t")
    assert name=="EnsemblID"
    good=[idx[x][0] for x in header if len(idx[x])==1]
    result={"platform_order":list(platforms),"reported_as_cases_controls_by_both_papers":[[684,190],[546,90]],
            "public_geo_matrix_entries":len(all_records),"processed_expression_header":{
                "columns":len(header),"unique_exact_key_matches":len(good),
                "no_exact_key":sum(len(idx[x])==0 for x in header),
                "ambiguous_exact_key":sum(len(idx[x])>1 for x in header)},
            "strata":{},"exact_donor_overlap_lower_bound_on_full_geo":{}}
    for panel,db in (("official_full_metadata",all_records),("official_processed_exact_unique_map",good)):
        result["strata"][panel]={}
        for category,broad,label_ in (("case",False,"ALS_strict"),("case",True,"ALS_including_combined_label"),("control",False,"control")):
            pair=[groups(db,category,p,broad) for p in platforms]
            counts=[len(p) for p in pair]
            assert all(all(r["person"] not in {"","NA"} for r in p) for p in pair)
            donors=[len({x["person"] for x in p}) for p in pair]
            result["strata"][panel][label_]={"libraries":counts,"distinct_donors":donors,"overlap":joined_sets(*pair)}
            if panel=="official_full_metadata" and label_!="ALS_strict":
                result["exact_donor_overlap_lower_bound_on_full_geo"][label_]=overlap_lower_bound(*pair,(684,546) if category=="case" else (190,90))
    return result

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--offline",action="store_true")
    args=parser.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    get_sources(args.cache,args.offline)
    b,val=blood(args.cache)
    f=figure_analysis(args.cache,val)
    r={"blood_parent_child":b,"gong_author_workbook":workbook_profiles(args.cache),"shi_fig6":f,"nygc_autopsy_cross_platform":autopsy(args.cache)}
    args.out.write_text(json.dumps(r,indent=2,ensure_ascii=False,sort_keys=True)+"\n",encoding="utf-8")

if __name__=="__main__":
    main()
