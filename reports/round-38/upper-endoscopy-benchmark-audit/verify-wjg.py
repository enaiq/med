from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
from io import BytesIO
from pathlib import Path, PurePosixPath
import argparse, base64, hashlib, json, re, subprocess, tarfile, zlib
from urllib.request import Request, urlopen
from html.parser import HTMLParser

SOURCES={
"wjg-tables.htm":"https://bpgweb.azurewebsites.net/1007-9327/tables/v31/i41/111184.htm",
"wjg.pdf":"https://f6publishing.blob.core.windows.net/e675d596-bb28-4559-92d8-b93720ba0527/WJG-31-111184.pdf",
"edd-org.pdf":"https://eprints.whiterose.ac.uk/id/eprint/190507/1/1-s2.0-S1361841521000487-main.pdf",
"edd-mirror.tar":"https://raw.githubusercontent.com/dataset-ninja/edd2020/91f77d7f0c4a62e649b75809eb62918294955566/DOWNLOAD.md",
}
def get(name, where):
    if where: return (where / name).read_bytes()
    def fetch(url):
        return urlopen(Request(url, headers={"User-Agent":"Mozilla/5.0"}), timeout=120).read()
    b=fetch(SOURCES[name])
    if name=="edd-mirror.tar":
        match=re.search(rb'\[Download\]\((https://assets\.supervisely\.com/[^)]+)\)',b)
        assert match
        b=fetch(match.group(1).decode())
    return b

class Tables(HTMLParser):
    def __init__(self,txt):
        super().__init__(convert_charrefs=True)
        self.in_table=False; self.in_row=False; self.in_cell=False; self.in_sup=False
        self.tables=[]; self.rows=[]; self.cells=[]; self.words=[]
        self.feed(txt)
    def handle_starttag(self, tag, attrs):
        if tag=="table" and dict(attrs).get("class")=="table-container":
            self.in_table=True; self.rows=[]
        if not self.in_table: return
        if tag=="tr": self.in_row=True; self.cells=[]
        if tag in ("td","th") and self.in_row:
            self.in_cell=True; self.words=[]
        if tag=="sup": self.in_sup=True
    def handle_endtag(self, tag):
        if not self.in_table: return
        if tag=="sup": self.in_sup=False
        if tag in ("td","th") and self.in_cell:
            self.in_cell=False
            self.cells.append(re.sub(r"\s+"," "," ".join(self.words)).strip())
        if tag=="tr" and self.in_row:
            self.in_row=False; self.rows.append(self.cells)
        if tag=="table":
            self.in_table=False; self.tables.append(self.rows)
    def handle_data(self, s):
        if self.in_cell and not self.in_sup: self.words.append(s)

def pair(s):
    m=re.fullmatch(r"([0-9.]+)\s*±\s*([0-9.]+)",s)
    return [m[1],m[2]] if m else None

def div(a,b):
    return (Decimal(100)*Decimal(a)/Decimal(b)).quantize(Decimal(".01"),rounding=ROUND_HALF_UP)

def read_mirror(b):
    from PIL import Image
    with tarfile.open(fileobj=BytesIO(b),mode="r:*") as t:
        aa={PurePosixPath(m.name).name[:-5]:json.load(t.extractfile(m)) for m in t if m.isfile() and "/ann/" in m.name}
        obs={x:{o["classTitle"] for o in a["objects"] if not o["classTitle"].endswith("_bbox")} for x,a in aa.items()}
        files=[m for m in t.getmembers() if m.isfile() and "/img/" in m.name]
        assert len(aa)==len(files)==386
        hashes={}; tags=Counter(); by_prefix={}
        for m in files:
            fn=PurePosixPath(m.name).name
            rgb=Image.open(BytesIO(t.extractfile(m).read())).convert("RGB")
            size=aa[fn]["size"]
            assert rgb.size==(size["width"],size["height"])
            key=(rgb.size,hashlib.sha256(rgb.tobytes()).hexdigest())
            hashes.setdefault(key,[]).append(fn)
            tag=re.sub(r"\d.*","",fn.split("_")[1])
            by_prefix.setdefault(tag,Counter()).update(["frames",*obs[fn]])
        for a in aa.values(): tags.update(o["classTitle"] for o in a["objects"])
    same=[x for x in hashes.values() if len(x)>1]
    def masks(x):
        import numpy as np
        a=aa[x]; out={}
        for o in a["objects"]:
            if o["geometryType"]!="bitmap": continue
            ox,oy=o["bitmap"]["origin"]
            png=Image.open(BytesIO(zlib.decompress(base64.b64decode(o["bitmap"]["data"])))).convert("RGBA")
            z=np.zeros((a["size"]["height"],a["size"]["width"]),dtype=bool)
            z[oy:oy+png.height,ox:ox+png.width]=np.asarray(png)[:,:,3]>0
            out[o["classTitle"]]=z
        return out
    import numpy as np
    assert len(same)==1 and len(same[0])==2
    first,second=sorted(same[0])
    m,n=masks(first),masks(second)
    agreement={c:{"xor_pixels":int(np.count_nonzero(m[c]^n[c])),
                    "dice":float(2*np.count_nonzero(m[c]&n[c])/(np.count_nonzero(m[c])+np.count_nonzero(n[c])))}
               for c in sorted(m.keys() & n.keys())}
    with tarfile.open(fileobj=BytesIO(b),mode="r:*") as t:
        x,y=(t.extractfile("ds0/img/"+f).read() for f in (first,second))
        assert x==y
    assert set(agreement)=={"BE","cancer"}
    assert [agreement[k]["xor_pixels"] for k in ("BE","cancer")]==[3913,1378]
    return {
        "image_records":len(files),"pixel_payloads":len(hashes),
        "duplicate_groups":len(same),"images_in_duplicate_groups":sum(map(len,same)),
        "duplicate_groups_with_different_mask_class_sets":sum(len({frozenset(obs[x]) for x in xs})>1 for xs in same),
        "duplicate_pair_bytes_sha256":hashlib.sha256(x).hexdigest(),
        "duplicate_pair_mask_agreement":agreement,
        "annotations":dict(sorted(tags.items())),
        "per_image_mask_class_count":dict(sorted(Counter(map(len,obs.values())).items())),
        "per_record_prefix_aggregate_not_patient":{k:dict(sorted(v.items())) for k,v in sorted(by_prefix.items())},
    }

def pdf_text(b):
    return subprocess.check_output(["pdftotext","-layout","-","-"],input=b,stderr=subprocess.DEVNULL).decode()

def main(where):
    with ThreadPoolExecutor(max_workers=4) as p:
        bs=dict(zip(SOURCES, p.map(lambda n:get(n, where), SOURCES)))
    h=Tables(bs["wjg-tables.htm"].decode()).tables
    assert len(h)==9, len(h)
    t3=[(r[0],list(map(int,r[1:]))) for r in h[2] if len(r)==5 and all(s.isdecimal() for s in r[1:])]
    assert len(t3)==6,t3
    count2={c:n for c,n in re.findall(r"(Barrett’s esophagus|suspicious precancerous lesions|high-grade dysplasia|cancer|polyps): (\d+) masks",
                                       " ".join(c for row in h[1] for c in row))}
    p5=[(r[0],list(map(pair,r[2:]))) for r in h[4] if len(r)==8 and pair(r[2])]
    p9=[(r[0],list(map(pair,r[1:7])),r[7]) for r in h[8] if len(r)==8 and pair(r[1])]
    assert len(p5)==len(p9)==17,(p5,p9)
    rows=[]
    for (m,a),(mm,b,grr) in zip(p5,p9,strict=True):
        assert re.sub(r"\s+","",m.lower())==re.sub(r"\s+","",mm.lower()) or (m,mm)==("EMCAD","PVTV2 + EMCAD"),(m,mm)
        assert a[:3]==b[:3]
        glo=lambda q: q[0]==q[2]
        rr=div(b[4][0],b[1][0]); I=Decimal(b[4][0]); D=Decimal(b[5][0])
        # Rounding interval of ratio of displayed IoUs.
        e=Decimal(".005"); p=Decimal(grr)
        lo=100*(I-e)/(Decimal(b[1][0])+e); hi=100*(I+e)/(Decimal(b[1][0])-e)
        rows.append({"model":mm,"in_house":b[:3],"within_edd":a[3:],
                     "cross_edd":b[3:],"same_accuracy_dice_pair":[glo(b[:3]),glo(a[3:]),glo(b[3:])],
                     "grr_printed":grr,"grr_calc":str(rr),"grr_rounding_feasible":lo<=p+e and hi>=p-e,
                     "cross_max_dice_same_per_image_weights":str((200*I/(100+I)).quantize(Decimal(".0001"))),
                     "cross_mean_iou_le_dice_le_max":I<=D<=200*I/(100+I)})
    pp=pdf_text(bs["wjg.pdf"])
    a=pp.index("Table 9 Performance comparison")
    pdf_table=pp[a:a+8500]
    for r in rows:
        vals=[*sum(r["cross_edd"],[]),r["grr_printed"]]
        s=r"\s+".join(re.escape(x) if i%2==0 or i==len(vals)-1 else r"±\s*"+re.escape(x)+r"1?" for i,x in enumerate(vals))
        assert re.search(s,pdf_table),(r["model"],s)
    baseline=pdf_text(bs["edd-org.pdf"])
    assert re.search(r"EDD2020\s+Detection task\s+5\s+386\s+43\s+749\s+68",baseline)
    edd=read_mirror(bs["edd-mirror.tar"])
    return {
        "sources":{k:{"bytes":len(v),"sha256":hashlib.sha256(v).hexdigest()} for k,v in bs.items()},
        "table3_printed":dict(t3),
        "table3_suspicious_row_total_recomputed":sum(dict(t3)["Suspicious"][:3]),
        "table3_column_sums_from_rows":[sum(x[i] for n,x in t3[:-1]) for i in range(4)],
        "table2_masks":count2,"challenge_native_train_and_test_images":[386,43],
        "challenge_native_train_and_test_annotations":[749,68],
        "edd_archive":edd,
        "pair_duplicate_counts_in_house_edd_internal_edd_external":[sum(x["same_accuracy_dice_pair"][i] for x in rows) for i in range(3)],
        "grr_exact_after_print_round":sum(x["grr_printed"]==x["grr_calc"] for x in rows),
        "grr_within_displayed_input_rounding_bounds":sum(x["grr_rounding_feasible"] for x in rows),
        "table9_rows":rows,
    }

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--source-dir",type=Path);o=a.parse_args()
    print(json.dumps(main(o.source_dir),ensure_ascii=False,indent=2,sort_keys=True))
