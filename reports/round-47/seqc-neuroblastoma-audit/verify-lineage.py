#!/usr/bin/env python3
"""Audit accession lineage at the public data level; publish aggregate values only."""
import argparse,collections,csv,gzip,hashlib,json,re,concurrent.futures,io,urllib.request
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu, rankdata

ap=argparse.ArgumentParser()
ap.add_argument("folder")
ap.add_argument("--verify-raw", action="store_true", help="Cross-check GEO supplementary source arrays for the sampled matches and two mismatch controls")
args=ap.parse_args()
base=Path(args.folder)

def geopath(n):
    return base/(n+".matrix.gz")

def meta(n):
    out=collections.defaultdict(list)
    with gzip.open(geopath(n),"rt",encoding="utf-8",errors="replace",newline="") as g:
        for s in g:
            if s.startswith("!series_matrix_table_begin"): break
            if s.startswith(("!Sample_","!Series_")):
                r=next(csv.reader([s],delimiter="\t"))
                out[r[0]].append(r[1:])
    out=dict(out)
    nrow=len(out["!Sample_title"][0])
    descr=[{} for _ in range(nrow)]
    for row in out.get("!Sample_characteristics_ch1",[]):
        assert len(row)==nrow
        for idx,v in enumerate(row):
            if ": " in v:
                k,x=v.rsplit(": ",1)
                descr[idx][k.lower()]=x
    return out,descr

def seqc_key(t):
    m=re.fullmatch(r"(?:SEQC[ _-]*)?NB(?:[ _-]*patient)?[ _-]*(\d{3})(?:[ _-]*(?:\[\d+\])?)",t.strip(),re.I)
    assert m is not None,t
    return int(m[1])

def role_set(arr,k,v):
    return {i for i,r in enumerate(arr) if r.get(k)==v}

names=["GSE49710","GSE62564","GSE45547","GSE16476","GSE16475","GSE85047","GSE73517"]
names.append("GSE49711")
met={n:meta(n) for n in names}
def index(n):
    a,b=met[n]
    keys=list(map(seqc_key,a["!Sample_title"][0]))
    assert len(set(keys))==len(keys)
    return dict(zip(keys,b)),dict(zip(keys,a["!Sample_geo_accession"][0]))

def abstamp(geo):
    h=hashlib.sha256()
    with open(geopath(geo),'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()

def compare(li,ri,d):
    out={}
    for k1,k2 in d.items():
        hit=[(l.get(k1),r.get(k2)) for l,r in zip(li,ri)]
        valid=[(l,r) for l,r in hit if l not in ("N/A","","n.a.",None) and r not in ("N/A","","n.a.",None)]
        out[k1+" vs "+k2]={"comparable":len(valid),"equal":sum(l==r for l,r in valid),
                           "missing_side":len(hit)-len(valid)}
    return out

m,mi=index("GSE49710")
s,si=index("GSE62564")
keys=sorted(m.keys()&s.keys())
a=[m[k] for k in keys]; b=[s[k] for k in keys]
e={"common_original_sample_keys":len(keys),"different_geo_sample_accessions":sum(mi[k]!=si[k] for k in keys),
   "array_designation_counts":dict(collections.Counter(r.get("dataset","missing") for r in a)),
   "rna_clinical_tag_counts":dict(collections.Counter(x for r in b for x in r)),
   "endpoint_compare":compare(a,b,{"progression":"efs bin","death from disease":"os bin","class label":"d_fav_all"}),
   "rna_redundant_endpoint_alias_compare":compare(b,b,{"efs bin":"a_efs_all","os bin":"b_os_all"}),
   "explicit_498_training_498_test_roles":{"training":len(m),"test":len(s),"shared":len(keys),"test_after_excluding_training_ids":len(s)-len(keys)}}
hr=collections.Counter((r.get("high risk"),"high risk" in q) for r,q in zip(a,b))
e["hr_designation_cross_counts"]={str(k):v for k,v in hr.items()}
e["rna_title_suffix_equals_array_training_validation_group"]=sum(
    met["GSE62564"][0]["!Sample_title"][0][j].endswith("["+m[k]["dataset"]+"]")
    for j,k in enumerate(map(seqc_key,met["GSE62564"][0]["!Sample_title"][0])))
e["rna_explicit_group_vs_array_dataset_counts"]={str(k):v for k,v in collections.Counter(
    (r.get("dataset"),q.get("training/validation")) for r,q in zip(a,b)).items()}

e["zero_rna_survival_durations"]={k:sum(r.get(k)=="0" for r in b) for k in ("efs day","os day")}
for label in ("efs bin","os bin"):
    e["rna_total_"+label]=dict(collections.Counter(r.get(label,"missing") for r in b))
if "GSE49711" in met:
    rr,rri=index("GSE49711")
    rk=sorted(rr.keys()&s.keys())
    e["GSE49711_original_seq_vs_GSE62564_reanalysis"]={"common_keys":len(rk),
         "equal_sample_GSM_label":sum(rri[k]==si[k] for k in rk),
         "field_compare":compare([rr[k] for k in rk],[s[k] for k in rk],
                                {"progression":"efs bin","death from disease":"os bin","class label":"d_fav_all"})}

def probe_table(n, divisor=7, mod=4, target=None):
    out={}
    with gzip.open(geopath(n),"rb") as g:
        for s in g:
            if s.startswith(b"!series_matrix_table_begin"):break
        next(g)
        for s in g:
            if s.startswith(b"!"): break
            k,_,r=s.partition(b"\t")
            try:idx=int(k.strip(b'"'))
            except ValueError:continue
            if ((target is None and idx%divisor!=mod) or (target is not None and idx not in target)) or r.startswith(b"\t"):continue
            d=np.fromstring(r.strip().decode().replace('"',''),dtype=float,sep="\t")
            if len(d)!=len(met[n][1]) or not np.isfinite(d).all():continue
            out[idx]=d
    return out

def ncols(x):
    x=x-x.mean(axis=0)
    return x/np.linalg.norm(x,axis=0)
def src_raw(url):
    req=urllib.request.Request(re.sub(r"^ftp:", "https:", url),headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(req,timeout=25) as r: packed=r.read()
    hd,features,positions=[hashlib.sha256() for i in range(3)]
    md={}
    param_keys=None
    order=None
    medians=[]
    fields=(b"FeatureNum",b"Row",b"Col",b"gMedianSignal",b"gProcessedSignal",b"gMeanSignal",
            b"gBGMedianSignal",b"gBGMeanSignal",b"gIsSaturated")
    with gzip.GzipFile(fileobj=io.BytesIO(packed)) as g:
        for line in g:
            hd.update(line)
            kind,sep,rest=line.rstrip(b"\r\n").partition(b"\t")
            if kind==b"FEPARAMS":
                param_keys=rest.decode("utf-8",errors="replace").split("\t")
            elif kind==b"DATA" and param_keys:
                md=dict(zip(param_keys,rest.decode("utf-8",errors="replace").split("\t")))
                param_keys=None
            elif kind==b"FEATURES":
                kk={x:i for i,x in enumerate(rest.split(b"\t"))}
                order=[kk[k] for k in fields if k in kk]
                assert all(x in kk for x in fields[:4])
            elif kind==b"DATA" and order:
                row=rest.split(b"\t")
                selected=[row[i] for i in order]
                features.update(b"\t".join(selected)+b"\n")
                positions.update(b"\t".join(selected[:3])+b"\n")
                medians.append(float(selected[3]))
    return (hashlib.sha256(packed).hexdigest(),hd.hexdigest(),md,features.hexdigest(),
            positions.hexdigest(),np.asarray(medians))

def raw_compare(left,right):
    lp,lu,lm,lf,lc,lmedian=left
    rp,ru,rm,rf,rc,rmedian=right
    assert len(lmedian) and len(lmedian)==len(rmedian)
    same_meta={k for k in lm.keys()&rm.keys() if lm[k]==rm[k]}
    show=[k for k in sorted(lm.keys()&rm.keys()) if re.search(r"barcode|scan.*date|scan.*file|scan.*time|scan.*name|scan.*guid|grid.*file|array.*position|grid.*array",k,re.I)]
    return {"byte_equal":lu==ru,"compressed_byte_equal":lp==rp,
        "selected_feature_fields_byte_equal":lf==rf,
        "same_coordinate_sequence":lc==rc,
        "same_gMedianSignal_field_rows":int(np.sum(lmedian==rmedian)),
        "n_features":[len(lmedian),len(rmedian)],"tested_header_field_agreement":{k:k in same_meta for k in show}}

def marker_sensitivity(n1,n2,pairs):
    symbols={"ZNF695":[42097],"CHEK1":[32116],"C15orf42":[26470,37823,38462]}
    targets={p for ps in symbols.values() for p in ps}
    x,y=probe_table(n1,target=targets),probe_table(n2,target=targets)
    mycn="mycn (1: not amplified; amp: amplified; n.a.:not available)"
    a=np.array([{"0":0,"1":1}.get(r.get("mycn status"),-1) for r in met[n1][1]])
    b=np.array([{"1":0,"Amp":1}.get(r.get(mycn),-1) for r in met[n2][1]])
    drop_x=np.ones(len(a),dtype=bool)
    drop_y=np.ones(len(b),dtype=bool)
    for i,j in pairs:
        # Preserve the other source's phenotype when this row has the only known label.
        if a[i]!=-1 and b[j]!=-1: drop_x[i]=False; drop_y[j]=False
    def calc(score, label):
        hi=score[label==1]; lo=score[label==0]
        stat=mannwhitneyu(hi,lo,method="asymptotic",alternative="two-sided")
        return {"n_pos":len(hi),"n_neg":len(lo),"auc_increase":round(float(stat.statistic/(len(hi)*len(lo))),8),
                "two_sided_mann_whitney_p":round(float(stat.pvalue),80)}
    result={}
    for g,ps in symbols.items():
        ax=np.median([rankdata(x[p])/len(a) for p in ps],axis=0)
        by=np.median([rankdata(y[p])/len(b) for p in ps],axis=0)
        result[g]={"probes":ps,
            "combined":calc(np.r_[ax,by],np.r_[a,b]),
            "one_per_pair_prefer_gse45547":calc(np.r_[ax[drop_x],by],np.r_[a[drop_x],b]),
            "one_per_pair_prefer_gse49710":calc(np.r_[ax,by[drop_y]],np.r_[a,b[drop_y]]),
            "gse49710":calc(ax,a),"gse45547":calc(by,b)}
    return result

def fingerprint(n1,n2):
    data1=probe_table(n1);data2=probe_table(n2)
    sk=sorted(data1.keys()&data2.keys())
    x=np.array([data1[i] for i in sk])
    y=np.array([data2[i] for i in sk])
    r1=rankdata(x,axis=0)
    r2=rankdata(y,axis=0)
    raw_r=ncols(r1).T@ncols(r2)
    residual=ncols(r1-r1.mean(axis=1,keepdims=True)).T@ncols(r2-r2.mean(axis=1,keepdims=True))
    amax=raw_r.argmax(axis=1)
    bmax=raw_r.argmax(axis=0)
    xi=np.arange(len(amax))
    good=bmax[amax]==xi
    vals=raw_r[xi,amax]
    med=met[n1][1]; other=met[n2][1]
    ix=np.where(good & (vals>=.97))[0]
    def quant(w):
        return [round(float(u),8) for u in np.quantile(w,[0,.10,.50,.90,1])] if len(w) else []
    # Numeric near-match categories are clues; they are not anonymized linkage proof by themselves.
    b_compare={}
    for tag,pred in {
        "sex_known":lambda p,q:(p.get("sex"),q.get("sex")),
        "inss_stage_collapsed_2":lambda p,q:(p.get("inss stage"),re.sub(r"^2[ab]$","2",q.get("stage",""))),
        "MYCN_known":lambda p,q:(p.get("mycn status"),{"1":"0","Amp":"1"}.get(q.get("mycn (1: not amplified; amp: amplified; n.a.:not available)"))),
    }.items():
        res=[pred(med[ii],other[amax[ii]]) for ii in ix]
        valid=[(l,r) for l,r in res if l not in ("N/A",None,"") and r not in ("N/A",None,"")]
        b_compare[tag]={"comparable":len(valid),"matches":sum(l==r for l,r in valid)}
    # No GSM pairs or participant fields are written. Public source URLs are re-derived at runtime.
    pairs=[(int(i),int(amax[i])) for i in ix if vals[i]>=.9999]
    extras={"chen_marker_sensitivity":marker_sensitivity(n1,n2,pairs)}
    if args.verify_raw:
        ordered=sorted(ix,key=lambda i:(float(vals[i]),int(i)))
        levels=np.linspace(0,len(ordered)-1,11,dtype=int)
        probe_pairs=[(int(ordered[j]),int(amax[ordered[j]])) for j in levels]
        control=(probe_pairs[0][0],probe_pairs[-1][1]),(probe_pairs[-1][0],probe_pairs[0][1])
        def url(n,j):
            return met[n][0]["!Sample_supplementary_file"][0][j]
        pairs=[(url(n1,i),url(n2,j)) for i,j in probe_pairs+list(control)]
        unique=sorted({u for pair in pairs for u in pair})
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            found=dict(zip(unique,ex.map(src_raw,unique)))
        def raw_agg(comps):
            return {"n_pairs":len(comps),"complete_gzip_bytes_equal_n":sum(a["compressed_byte_equal"] for a in comps),
                "decoded_file_bytes_equal_n":sum(a["byte_equal"] for a in comps),
                "selected_feature_fields_equal_n":sum(a["selected_feature_fields_byte_equal"] for a in comps),
                "equal_feature_coordinate_sequence_n":sum(a["same_coordinate_sequence"] for a in comps),
                "equal_gMedianSignal_rows_range":[min(a["same_gMedianSignal_field_rows"] for a in comps),max(a["same_gMedianSignal_field_rows"] for a in comps)],
                "feature_n_range":[min(x for a in comps for x in a["n_features"]),max(x for a in comps for x in a["n_features"])],
                "agreed_header_values_n":{k:sum(a["tested_header_field_agreement"].get(k,False) for a in comps)
                                          for k in sorted({k for a in comps for k in a["tested_header_field_agreement"]})}}
        extras["raw_source_matched_sample"]=raw_agg([raw_compare(found[a],found[b]) for a,b in pairs[:len(probe_pairs)]])
        extras["raw_source_swapped_controls"]=raw_agg([raw_compare(found[a],found[b]) for a,b in pairs[len(probe_pairs):]])
        extras["raw_stratification"]="11 equally indexed positions from sorted matched ranks; paired negatives exchange destination at the 2 endpoints"
    return {**extras,"selected_common_finite_probes":len(sk),"same_probe_formula":"integer GPL16876 probe ID mod 7 equals 4",
            "mutual_max_count":int(good.sum()),
            "mutual_by_raw_rank_r_ge":{str(c):int(np.sum(good&(vals>=c))) for c in (.90,.95,.97,.99,.995,.999,.9999,.99999)},
            "case_best_rank_correlation_quantiles":quant(vals),
            "mutual_rank_r_ge_0_97_residual_correlation_quantiles":quant(residual[ix,amax[ix]]),
            "mutual_rank_r_ge_0_97_numeric_closest_r_quantiles":quant(vals[ix]),
            "mutual_rank_r_ge_0_97_metadata_agreement":b_compare,
            "full_GSM_intersection":len(set(met[n1][0]["!Sample_geo_accession"][0])&
                                        set(met[n2][0]["!Sample_geo_accession"][0])),
            "nearest_excluded_nonbest_max_quantiles":quant(np.partition(raw_r,-2,axis=1)[:,-2])}
tcr_meta=met["GSE85047"]
tcr_source=tcr_meta[0]["!Sample_source_name_ch1"][0]
tcr_inss=collections.Counter(x.get("inss") for x in tcr_meta[1])
tcr={"source_labels":dict(collections.Counter(tcr_source)),"registry_inss_counts":dict(tcr_inss),
     "gao_stage_rules":{"high":sum(tcr_inss[x] for x in ("st3","st4")),
                       "low":sum(tcr_inss[x] for x in ("st1","st2","st4s")),
                       "missing":tcr_inss["NA"]}}
hstage=collections.Counter(x.get("inss stage") for x in met["GSE73517"][1])
henrich={"registry_inss_counts":dict(hstage),"gao_stated_gse73517_rule":{"low":sum(hstage[k] for k in ("1","2.1","2.2","4S")),
        "high_stage_4_or_5":hstage["4"]+hstage["5"],"stage_3_unclassified_by_stated_rule":hstage["3"],
        "high_stage_3_or_4_alternative":hstage["3"]+hstage["4"]}}
res={"GSE73517_Gao_TCR_staging":henrich,"GSE85047_Gao_TCR_staging_and_tissue":tcr,"sources":{n:{"n":len(mm[1]),"platform":mm[0].get("!Series_platform_id"),
                         "title":mm[0].get("!Series_title"),
                         "sample_organisms":dict(collections.Counter(mm[0].get("!Sample_organism_ch1",[[]])[0])),
                         "matrix_sha256":abstamp(n)} for n,mm in met.items()},
     "same_case_compare":e,"GSE49710_GSE45547_expression_fingerprints":fingerprint("GSE49710","GSE45547")}
print(json.dumps(res,indent=2,sort_keys=True,allow_nan=False))
