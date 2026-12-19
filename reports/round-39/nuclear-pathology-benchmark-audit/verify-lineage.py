"""Recompute MoNuSeg version and organ comparisons from published de-identified archives."""
import argparse, json, hashlib, io, collections, urllib.request, urllib.parse, zipfile, xml.etree.ElementTree as ET
from pathlib import Path, PurePosixPath
import numpy as np
from PIL import Image, ImageDraw
import pyarrow.parquet as pq

ARCHIVES={
 "native-train.zip":"https://drive.usercontent.google.com/download?id=1ZgqFJomqQGNnsx7w7QBzQQMVA16lbVCA&export=download&confirm=t&authuser=0",
 "native-test.zip":"https://drive.usercontent.google.com/download?id=1NKkSQ5T0ZNQ8aUhh0a8Dt2YKYCQXIViw&export=download&confirm=t&authuser=0",
 "embed.zip":"https://github.com/juglab/EmbedSeg/releases/download/v0.1.0/monuseg-2018.zip",
}
RAT_PINS={"ms":("MoNuSeg","4812ea499ff8f6fad2df7af0c9aa459773e22459"),
          "ma":("MoNuSAC","4b753420f303688301557f8adbc875755c11996b")}
for p,(d,h) in RAT_PINS.items():
    for s in ("train","test"):
        ARCHIVES[f"{p}-{s}.parquet"]=f"https://huggingface.co/datasets/RationAI/{d}/resolve/{h}/data/{s}-00000-of-00001.parquet"

ORG={"Bronchus and lung":"lung","Brain":"brain","Liver and intrahepatic bile ducts":"liver","Breast":"breast",
     "Kidney":"kidney","Prostate gland":"prostate","Bladder":"bladder","Colon":"colon","Stomach":"stomach",
     "Cervix uteri":"cervix"}
CHALLENGE_TABLE_II={
    "train":{"breast":6,"liver":6,"kidney":6,"prostate":6,"bladder":2,"colon":2,"stomach":2},
    "test":{"breast":2,"kidney":3,"prostate":2,"bladder":2,"colon":1,"lung":2,"brain":2},
}
def sha(b):return hashlib.sha256(b).hexdigest()
def src(path):
    with open(path,"rb") as f:s=hashlib.file_digest(f,"sha256").hexdigest()
    return {"bytes":path.stat().st_size,"sha256":s}
def read(u):
    return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=65).read()

def gdc(endpoint, fields, filters):
    return "https://api.gdc.cancer.gov/"+endpoint+"?"+urllib.parse.urlencode(
        {"fields":fields,"size":600,"filters":json.dumps(filters,separators=(",",":"))})
def get_json(name,path,url):
    p=path/name
    raw=p.read_bytes() if p.exists() else read(url)
    return json.loads(raw)["data"]["hits"]

def zipped(file,part=None):
    images={}; xmls={}
    with zipfile.ZipFile(file) as z:
        for item in z.namelist():
            k=PurePosixPath(item); ext=k.suffix.lower()
            if "__MACOSX" in k.parts or not k.name.startswith("TCGA-"): continue
            if part is not None and f"/{part}/images/" not in item:continue
            if ext in (".tif",".tiff"):
                im=Image.open(io.BytesIO(z.read(item))).convert("RGB")
                assert im.size==(1000,1000) and k.stem not in images
                images[k.stem]=sha(im.tobytes())
            if ext==".xml":
                assert k.stem not in xmls
                xmls[k.stem]=z.read(item)
    return images,xmls

def masks(xml_data):
    old=[]; patch=[]; regions=0
    for v in xml_data.values():
        im=Image.new("1",(1000,1000))
        d=ImageDraw.Draw(im)
        for r in ET.fromstring(v).findall(".//Region"):
            if r.get("NegativeROA","0")!="0": continue
            pts=[(float(n.attrib["X"]),float(n.attrib["Y"])) for n in r.findall("Vertices/Vertex")]
            if len(pts)>=2:
                regions+=1;d.polygon(pts,fill=True)
        a=np.asarray(im,dtype=bool)
        old.append(int(np.count_nonzero(a)))
        patch.extend(int(np.count_nonzero(a[y:y+512,x:x+512])) for x in [0,488] for y in [0,488])
    return {"annotated_regions_rasterized":regions,"whole_foreground":sum(old),"whole_pixels":len(old)*1000**2,
            "whole_foreground_fraction":sum(old)/(len(old)*1000**2),
            "four_corner_patch_foreground":sum(patch),"four_corner_patch_pixels":len(patch)*512**2,
            "four_corner_patch_foreground_fraction":sum(patch)/(len(patch)*512**2),
            "overlapping_repeat_pixel_positions":len(patch)*512**2-len(old)*1000**2}

def main(path):
    nt,xt=zipped(path/"native-train.zip");ne,xe=zipped(path/"native-test.zip")
    h0,_=zipped(path/"embed.zip","train");h1,_=zipped(path/"embed.zip","test")
    assert len(nt)==37 and len(ne)==14 and len(h0)==30 and len(h1)==14
    assert nt.keys()==xt.keys() and ne.keys()==xe.keys() and ne==h1 and all(nt[k]==h0[k] for k in h0)
    assert len(set(nt.values())|set(ne.values()))==51 and not ({k[:12] for k in nt}&{k[:12] for k in ne})
    ks=sorted({k[:12] for k in nt|ne})
    c0={"op":"in","content":{"field":"submitter_id","value":ks}}
    cf={"op":"and","content":[{"op":"in","content":{"field":"cases.submitter_id","value":ks}},
                             {"op":"in","content":{"field":"data_type","value":["Slide Image"]}}]}
    patients={x["submitter_id"]:x for x in get_json("gdc-all-cases.json",path,gdc("cases","submitter_id,project.project_id,primary_site",c0))}
    slides=collections.defaultdict(list)
    for x in get_json("gdc-all-slides.json",path,gdc("files","file_name,cases.submitter_id,cases.project.project_id",cf)):
        slides[x["file_name"].split(".")[0]].append(x)
    assert set(patients)==set(ks)
    org={k:ORG[patients[k[:12]]["primary_site"]] for k in nt|ne}
    prj={k:patients[k[:12]]["project"]["project_id"] for k in nt|ne}
    def hist(ss):
        return {"organs":dict(collections.Counter(org[x] for x in ss)),
                "projects":dict(collections.Counter(prj[x] for x in ss)),
                "rows":len(ss),"gdc_exact_slide_prefix_rows":sum(
                 any(any(p["submitter_id"]==x[:12] and p["project"]["project_id"]==prj[x] for p in t["cases"])
                            for t in slides.get(x,[])) for x in ss)}
    rx={}
    for s,g in (("train",nt),("test",ne)):
        rr=pq.read_table(path/f"ms-{s}.parquet",columns=["patient","image","tissue"]).to_pylist()
        field={x["patient"]:x["tissue"] for x in rr}
        mirror={x["patient"]:sha(Image.open(io.BytesIO(x["image"]["bytes"])).convert("RGB").tobytes()) for x in rr}
        assert mirror==g and len(rr)==len(g)
        tx=collections.defaultdict(collections.Counter)
        for k,v in field.items(): tx[v][org[k]]+=1
        rx[s]={"matches_native_pixels":len(g),"dataset_class_values_by_gdc_organ":{k:dict(v) for k,v in tx.items()}}
        if s=="train":
            al=[k for k,t in field.items() if t==3]
            assert len(al)==6 and {org[k] for k in al}=={"lung"} and set(al)<=h0.keys()
            assert hist(al)["gdc_exact_slide_prefix_rows"]==6
    cp={s:collections.Counter(x["patient"] for x in pq.read_table(path/f"ma-{s}.parquet",columns=["patient"]).to_pylist()) for s in ("train","test")}
    overlap=cp["train"].keys()&cp["test"].keys()
    assert len(cp["train"])==46 and len(cp["test"])==25 and len(overlap)==2
    cross={}
    for label,g in (("MoNuSeg_30_train",h0),("MoNuSeg_37_train",nt),("MoNuSeg_14_test",ne)):
        ks0={k[:12] for k in g}
        cross[label]={s:{"shared_patients":len(p.keys()&ks0),"other_corpus_crops_for_shared_patients":sum(p[x] for x in ks0&p.keys())}
                    for s,p in cp.items()}
    group_versions={k:hist(p) for k,p in (("historical_train",h0),("current_train",nt),("additional_train",nt.keys()-h0.keys()),("test",ne))}
    unseen={key:sum(org[k] not in {org[j] for j in subset} for k in ne) for key,subset in (("historical_30",h0),("current_37",nt))}
    assert unseen=={"historical_30":2,"current_37":0}
    return {
        "sources":{n:src(path/n) for n in ARCHIVES},"challenge_printed_train_and_test":CHALLENGE_TABLE_II,
        "gdc_data_snapshots":{n:src(path/n) for n in ("gdc-all-cases.json","gdc-all-slides.json") if (path/n).exists()},
        "native_counts":{"train":len(nt),"test":len(ne),"distinct_rgb_cross_both":51,"train_test_patient_overlap":0,
                         "old_train_pixels_equal_native":len(h0),"old_test_pixels_equal_native":len(h1)},
        "group_histograms":group_versions,"test_crops_by_nominal_unseen_organ":4,
        "test_crops_by_gdc_unseen_organ":unseen,"mirror_cross_tabs":rx,
        "mo_nu_sac_comparison":{"cross":cross,"within_patient_union":len(cp["train"].keys()|cp["test"].keys()),
                                "within_patient_overlap":len(overlap),
                                "within_training_test_rois_per_shared_patient":sorted([cp["train"][k],cp["test"][k]] for k in overlap),
                                "source_sample_sizes":{s:{"patients":len(v),"tiles":sum(v.values())} for s,v in cp.items()}},
        "raw_test_mask_raster_and_corner_crop_controls":masks(xe),
    }
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--source-dir",type=Path,required=True);a.add_argument("--fetch-missing",action="store_true")
    z=a.parse_args()
    if z.fetch_missing:
        z.source_dir.mkdir(parents=True, exist_ok=True)
        for k,u in ARCHIVES.items():
            f=z.source_dir/k
            if not f.exists(): f.write_bytes(read(u))
    print(json.dumps(main(z.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
