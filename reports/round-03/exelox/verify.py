#!/usr/bin/env python3
"""EXELOX Table 2: exact alternative and standard patient-level tables."""
import argparse, concurrent.futures, csv, hashlib, io, json, math, re, time
import urllib.error, urllib.request, xml.etree.ElementTree as ET, zipfile
from pathlib import Path


def fisher(a,b,c,d):
    # Two-sided Fisher: sum fixed-margin table probabilities <= observed.
    # Integer combinatorial weights allow ties to be included exactly.
    r=a+b; n=r+c+d; k=a+c
    def weight(i): return math.comb(r,i)*math.comb(n-r,k-i)
    observed=weight(a)
    xs=range(max(0,k-n+r),min(r,k)+1)
    return sum(v for v in map(weight,xs) if v<=observed)/math.comb(n,k)


def pearson(a,b,c,d):
    den=(a+b)*(c+d)*(a+c)*(b+d)
    if not den: return None
    return math.erfc(math.sqrt((a+b+c+d)*(a*d-b*c)**2/den/2))


def match(label,p):
    if p is None: return False
    return p<float(label[1:]) if label.startswith("<") else format(p,".3f")==label


def parse_article(b):
    root=ET.fromstring(b)
    table=root.find('.//*[@id="cac212278-tbl-0002"]')
    fields=[]
    for row in table.findall(".//tr"):
        cells=[" ".join("".join(c.itertext()).split()) for c in row]
        if len(cells)!=7 or not re.match(r"\d",cells[1]): continue
        for i,grade in [(1,"all"),(4,"grade3_4")]:
            x,y=[int(re.match(r"\d+",z).group()) for z in cells[i:i+2]]
            fields.append((cells[0],grade,x,213,y,215,cells[i+2].replace(" ","")))
    return fields


def sources(manifest,folder):
    def get(v):
        if folder:
            b=(folder/v["url"].rsplit("/",1)[-1]).read_bytes()
        else:
            for i in range(4):
                try:
                    with urllib.request.urlopen(v["url"],timeout=45) as res: b=res.read()
                    break
                except (urllib.error.URLError,TimeoutError):
                    if i==3: raise
                    time.sleep(i+1)
        assert len(b)==v["bytes"] and hashlib.sha256(b).hexdigest()==v["sha256"],v["url"]
        return b
    items=manifest["primary_artifacts"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: data=dict(zip(items,pool.map(get,items.values())))
    assert "Fisher" in data["protocol"].decode("utf-16le",errors="ignore")
    with zipfile.ZipFile(io.BytesIO(data["supplement_s4"])) as z: t=ET.fromstring(z.read("word/document.xml"))
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    words=["".join(y.text or "" for y in p.iter(w+"t")) for p in t.iter(w+"p")]
    i=words.index("Complete response")
    assert words[i+1:i+3]==["3 (1.4)","1 (0.4)"] and words[i+4:i+6]==["80 (37.6)","101 (47.0)"]
    return parse_article(data["xml"])


def audit(rows,scipy_check=False):
    matches=[0,0,0]; diffs=[]; nond=0; seen=[]
    if scipy_check:
        from scipy.stats import fisher_exact
    for row in rows:
        event=row["event"]; grade=row["severity"]; label=row["published_p"]
        x,n,y,m=[int(row[k]) for k in ("x_XELOX","n_XELOX","x_EOX","n_EOX")]
        tables=[(x,n,y,m),(x,n-x,y,m-y)]
        f1,f2=[fisher(*table) for table in tables]; cp=pearson(*tables[1])
        if scipy_check:
            for a,b,c,d in tables:
                ref=fisher_exact([[a,b],[c,d]],alternative="two-sided").pvalue
                assert math.isclose(fisher(a,b,c,d),ref,rel_tol=2e-10,abs_tol=1e-40)
        for j,(col,v) in enumerate(zip(("fisher_events_vs_full_n","fisher_events_vs_non_events","pearson_events_vs_non_events"),(f1,f2,cp))):
            if v is None:
                nond+=1; assert row[col]==""
            else: assert math.isclose(float(row[col]),v,rel_tol=1e-10,abs_tol=1e-40)
            matches[j]+=int(match(label,v))
        published_below=label.startswith("<") or float(label)<.05
        if published_below!=(f2<.05): diffs.append([event,grade,label,f2,cp])
        seen.append((event,grade,x,n,y,m,label))
    assert len(seen)==40 and matches==[40,19,3] and nond==3 and len(diffs)==3
    return seen,{"raw_rows":len(seen),"printed_p_matches":{"events_full_n_Fisher":matches[0],
            "events_nonevents_Fisher":matches[1],"events_nonevents_Pearson":matches[2],
            "defined_Pearson_instances":len(seen)-nond},"crossings_of_nominal_.05":diffs,
            "response_PP":{"CR_plus_PR":[3+80,1+101],"rates":[83/213,102/215],
                           "fisher_events_full_n":fisher(83,213,102,215),
                           "fisher_events_nonevents":fisher(83,130,102,113)},
            "response_ITT":{"rates":[83/222,102/226],"fisher_events_nonevents":fisher(83,139,102,124)},
            "asco_dose_reduction":{"events":[75,120],"fisher_events_full_n":fisher(75,213,120,215),
                                    "fisher_events_nonevents":fisher(75,138,120,95)}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",action="store_true");p.add_argument("--scipy",action="store_true",help="also check exact p-values using scipy.stats.fisher_exact")
    p.add_argument("--directory",type=Path,help="verify local files named as in sources.json")
    args=p.parse_args();d=Path(__file__).resolve().parent
    with (d/"comparisons.csv").open() as f: rows=list(csv.DictReader(f))
    seen,result=audit(rows,args.scipy)
    if args.sources or args.directory:
        assert seen==sources(json.loads((d/"sources.json").read_text()),args.directory)
        result["source_hashes_and_extracted_fields_verified"]=True
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__=="__main__": main()
