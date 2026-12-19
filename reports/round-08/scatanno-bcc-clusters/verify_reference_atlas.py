import argparse, csv, gzip, io, json, re, subprocess, sys
from pathlib import Path
from urllib.request import Request, urlopen
from collections import Counter
from hashlib import sha256
from verify import INPUTS, SAMPLES
SOURCE='https://www.dropbox.com/s/ky4jezsj3pf2qwi/BCC_TIL_reference_atlas_final.h5ad?dl=1'
SIZE=1105010700
UNIT=512*1024
CERTIBLE_RETRY = {5, 6, 7, 18, 28, 47, 52, 55, 56, 92}
CURL=['curl','--silent','--show-error','--fail','--connect-timeout','5','--max-time','22']

def effective():
    for attempt in range(3):
        p=subprocess.run([*CURL,'-I','-L','-o','/dev/null','-w','%{url_effective}',SOURCE],
                         capture_output=True,text=True)
        if not p.returncode:
            break
        if p.returncode not in CERTIBLE_RETRY:
            raise ValueError(f'Public source redirect request returned curl status {p.returncode}')
        print('transient redirect',attempt,p.returncode,file=sys.stderr,flush=True)
    else: raise ValueError('Public source redirect timed out')
    url=p.stdout.strip()
    if not re.fullmatch(r'https://[^/]+\.dropboxusercontent\.com/.+',url):
        raise RuntimeError('public download redirect unavailable')
    return url

class PublicRange(io.RawIOBase):
    def __init__(self):
        self.url=effective()
        self.pos=0
        self.blocks={}
        self.bytes=0
        self.etags=set()
        super().__init__()
    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        p=n if whence==0 else self.pos+n if whence==1 else SIZE+n
        if p<0:raise ValueError(p)
        self.pos=p;return p
    def fetch(self,start):
        if start in self.blocks:return self.blocks[start]
        end=min(start+UNIT,SIZE)-1
        if self.bytes+end-start+1>64*1024*1024:raise ValueError('metadata transfer cap')
        for attempt in range(3):
            p=subprocess.run([*CURL,'--max-filesize',str(UNIT),'-r',f'{start}-{end}','-D','-',self.url],
                             capture_output=True)
            if not p.returncode:
                break
            if p.returncode not in CERTIBLE_RETRY:
                raise ValueError(f'Public download returned non-read result; curl status {p.returncode}')
            print('transient',attempt,start,p.returncode,file=sys.stderr,flush=True)
        else: raise ValueError(f'Public source timed out reading range starting {start}')
        raw=p.stdout
        m=re.search(rb'content-range: bytes (\d+)-(\d+)/(\d+)\r?\n',raw[:2000],re.I)
        if not m or tuple(map(int,m.groups()))!=(start,end,SIZE):
            raise ValueError('Unexpected response range')
        b=raw[-(end-start+1):]
        if len(b)!=end-start+1:raise ValueError('Truncated block')
        etag=re.search(rb'etag: *([^\r\n]+)',raw[:2000],re.I)
        if etag:self.etags.add(etag.group(1).decode())
        self.blocks[start]=b;self.bytes+=len(b)
        print('range',start,end,'readers fetched',len(self.blocks),file=sys.stderr,flush=True)
        return b
    def read(self,n=-1):
        stop=SIZE if n<0 else min(self.pos+n,SIZE)
        out=[]
        while self.pos<stop:
            start=self.pos//UNIT*UNIT
            b=self.fetch(start)
            p=min(stop,start+len(b))
            out.append(b[self.pos-start:p-start])
            self.pos=p
        return b''.join(out)
    def readinto(self,buffer):
        b=self.read(len(buffer))
        buffer[:len(b)]=b
        return len(b)

def upstream(path):
    relpath, url, expected = INPUTS["upstream_GEO_metadata"]
    if path:
        raw = path.read_bytes()
    else:
        with urlopen(Request(url, headers={"User-Agent":"Reproducibility audit/1.0"}),
                     timeout=40) as resp:
            raw=resp.read(4*1024*1024)
    if sha256(raw).hexdigest() != expected:
        raise ValueError("Public GEO metadata SHA-256 mismatch")
    with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)), encoding="utf-8", newline="") as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        all_rows={}
        for row in rows:
            key=(row["Group"],row["Barcodes"])
            if key in all_rows:
                raise ValueError("Non-unique group/barcode in upstream GEO")
            all_rows[key]=row["Clusters"]
    return all_rows

def digest_tokens(xs):
    h=sha256()
    for eid in xs:
        h.update(eid.encode("utf-8"))
        h.update(b"\x00")
    return h.hexdigest()

def compare_first_read(first_path, geo):
    raw=first_path.read_bytes()
    obj=json.loads(raw)
    assert obj["source"]==SOURCE and obj["size"]==SIZE and obj["obs_count"]==22008
    assert obj["etag"]==["1715452207096102d"] and obj["bytes_read"]==2957324
    observed=Counter(obj["aggregate_matches"]["_index"])
    upstream_immune=Counter(group for (group,_),cluster in geo.items()
                            if int(cluster.removeprefix("Cluster"))<=14)
    independently_matched={sample:upstream_immune[sample] for sample in observed}
    same_donor_visit="SU010_Total_Post"
    assert sum(observed.values())==22008 and len(observed)==17 and observed==independently_matched
    assert observed[same_donor_visit]==38 and all(observed[s]==0 for s in SAMPLES)
    donors=Counter()
    for visit,count in observed.items():
        donors[visit.split("_")[0]]+=count
    th1_by_query=Counter(group for (group,_),cluster in geo.items()
                         if cluster=="Cluster6" and group in SAMPLES)
    by_visit={}
    for visit in SAMPLES:
        n=upstream_immune[visit]
        unknown=th1_by_query[visit]
        by_visit[visit]={"test_stage2_total":n,"test_Th1_unknown":unknown,
                         "matched_class":n-unknown,"cell_accuracy":(n-unknown)/n,
                         "reference_other_visits_from_same_donor":donors[visit.split("_")[0]]}
    assert [(v["matched_class"],v["test_stage2_total"]) for v in by_visit.values()]==[(601,618),(182,188)]
    assert len(donors)==5
    return {
        "author_atlas_public_url":SOURCE,
        "author_atlas_observation_count":obj["obs_count"],
        "author_atlas_etag":obj["etag"],
        "relevant_public_bytes_read":obj["bytes_read"],
        "first_read_aggregate_sha256":sha256(raw).hexdigest(),
        "upstream_public_metadata_url":INPUTS["upstream_GEO_metadata"][1],
        "upstream_public_metadata_sha256":INPUTS["upstream_GEO_metadata"][2],
        "atlas_visit_counts":dict(sorted(observed.items())),
        "upstream_visit_counts_in_clusters_1_to_14_for_the_observed_atlas_visits":independently_matched,
        "exact_group_level_matches":len(observed),
        "reference_donor_counts":dict(sorted(donors.items())),
        "per_query_accuracy_from_GEO_counts_and_published_full_Th1_cluster_as_unknown":by_visit,
        "query_visits_absent_from_reference":list(SAMPLES),
        "participant_other_visit":same_donor_visit,
        "participant_other_visit_reference_count":observed[same_donor_visit],
        "participant_other_visit_upstream_GEO_count_in_clusters_1_to_14":upstream_immune[same_donor_visit],
    }


def analyze(he, geo):
    import h5py
    ob=he["obs"]
    fields=list(ob)
    idx=ob.attrs.get("_index","_index")
    print("obs keys",fields,idx,ob[idx].shape,file=sys.stderr,flush=True)
    index=ob[idx].asstr()[:]
    groups=Counter()
    intersections=Counter()
    accurate_records=Counter()
    errors=Counter()
    group_re=re.compile(r"SU[0-9]{3}_[A-Za-z_]*?(?:Pre|Post[0-9]*)")
    barcode_re=re.compile(r"[ACGT]{16}-[0-9]+")
    label_ds=ob["celltypes"]
    if isinstance(label_ds,h5py.Dataset):
        labels=label_ds.asstr()[:]
    else:
        label_names=label_ds["categories"].asstr()[:]
        labels=[label_names[i] for i in label_ds["codes"][:]]
    assert len(index)==len(labels)==22008
    upstream_legend=("Naive CD4 T","Th17","Tfh","Treg","Naive CD8 T","Th1","Memory CD8 T",
                     "CD8 TEx","Effector CD8 T","NK1","NK2","B","Plasma B","Myeloid")
    cluster_to_type={f"Cluster{i}":t for i,t in enumerate(upstream_legend,1)}
    found=set()
    for cell,label in zip(index,labels):
        m=group_re.search(cell)
        if not m:
            errors["missing_sample_id"]+=1
            continue
        sample=m.group(0)
        groups[sample]+=1
        b=barcode_re.search(cell)
        if not b:
            errors["missing_cell_barcode"]+=1
            continue
        key=(sample,b.group(0))
        if key in found:
            errors["nonunique_sample_barcode"]+=1
        found.add(key)
        cluster=geo.get(key)
        if cluster is None:
            errors["missing_in_GEO"]+=1
            continue
        intersections[sample]+=1
        if cluster_to_type.get(cluster)==label:
            accurate_records[sample]+=1
        else:
            errors["atlas_type_differs_from_GEO_cluster_type"]+=1
    assert sum(groups.values())==22008 and len(groups)==17
    assert groups["SU010_Total_Post"]==38
    assert all(groups[s]==0 for s in SAMPLES)
    report = {
        "published_reference_url": SOURCE,
        "upstream_metadata_url": INPUTS["upstream_GEO_metadata"][1],
        "upstream_metadata_sha256": INPUTS["upstream_GEO_metadata"][2],
        "atlas_n_obs": len(index),
        "atlas_obs_columns": fields,
        "atlas_index_digest_nul_delimited": digest_tokens(index),
        "sample_counts": dict(sorted(groups.items())),
        "published_query_sample_counts_in_atlas": {s:groups[s] for s in SAMPLES},
        "query_donor_other_visit": {"sample": "SU010_Total_Post", "atlas_count": 38,
                                    "GEO_cell_record_matches": intersections["SU010_Total_Post"],
                                    "GEO_cluster_type_matches": accurate_records["SU010_Total_Post"]},
        "GEO_record_matches_aggregate": sum(intersections.values()),
        "GEO_cluster_label_matches_aggregate": sum(accurate_records.values()),
        "check_exceptions_aggregate": dict(errors),
        "reference_type_counts": dict(sorted(Counter(labels).items()))
    }
    return report

def main():
    p=argparse.ArgumentParser(description="Read only public BCC atlas observation metadata and output aggregates.")
    p.add_argument("--h5ad",type=Path,help="Optional locally retrieved author atlas; otherwise use HTTP byte ranges.")
    p.add_argument("--first-counts",type=Path,help="Compare the archived successful HDF5 first-read aggregate to GEO.")
    p.add_argument("--geo",type=Path,help="Optional locally retrieved public GSE129785 gzip; otherwise use NCBI.")
    args=p.parse_args()
    geo=upstream(args.geo)
    if args.first_counts:
        print(json.dumps(compare_first_read(args.first_counts,geo),ensure_ascii=False,indent=2))
        return
    import h5py
    if args.h5ad:
        if args.h5ad.stat().st_size!=SIZE:
            raise ValueError("Unexpected author atlas size")
        with h5py.File(args.h5ad,"r") as he:
            report=analyze(he,geo)
    else:
        with PublicRange() as stream,h5py.File(stream,"r",rdcc_nbytes=4*1024*1024) as he:
            report=analyze(he,geo)
            report["public_data_provenance"]={
                "content_length":SIZE,"etag":sorted(stream.etags),"bytes_read":stream.bytes,
                "public_range_sha256":{
                    f"{start}-{start+len(block)-1}":sha256(block).hexdigest()
                    for start,block in sorted(stream.blocks.items())}}
    print(json.dumps(report,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
