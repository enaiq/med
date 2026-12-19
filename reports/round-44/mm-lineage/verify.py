#!/usr/bin/env python3
"""Reproducible, aggregate-only public-source audit. Python 3.11+, NumPy, SciPy, xlrd, Poppler."""
import argparse,csv,gzip,hashlib,json,re,subprocess,zipfile
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request,urlopen
from xml.etree import ElementTree
import numpy as np
import xlrd
from scipy.optimize import brentq
from scipy.special import digamma,polygamma
from scipy.stats import t as tdist

HERE=Path(__file__).resolve().parent
SERIES=(24080,2658,4204,4581,136324,136337)
def req(url):
    return urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0 (public scholarly source verification)"}),timeout=100)
def sha(path,gz=False):
    with (gzip.open(path,"rb") if gz else path.open("rb")) as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def get_manifest(cache, offline):
    obj=json.loads((HERE/"sources.json").read_text())
    for name,src in obj["files"].items():
        p=cache/name
        if not p.exists():
            if offline: raise FileNotFoundError(name)
            tmp=p.with_suffix(p.suffix+".part")
            with req(src["url"]) as f,tmp.open("wb") as out:
                for v in iter(lambda:f.read(4<<20),b""):
                    out.write(v)
            tmp.replace(p)
        if not src.get("dynamic_html") and (p.stat().st_size!=src["bytes"] or sha(p)!=src["sha256"]):
            raise ValueError("Source snapshot changed: "+name)
    return obj
def open_matrix(cache,num):
    f=gzip.open(cache/f"GSE{num}.matrix.gz","rt",encoding="utf-8",errors="replace")
    d={}
    for line in f:
        if line.startswith("!series_matrix_table_begin"): break
        if line.startswith("!Sample_"):
            k,*v=next(csv.reader([line.rstrip("\r\n")],delimiter="\t"))
            if k.endswith("characteristics_ch1"):
                key=v[0].partition(": ")[0].casefold()
                if not key.startswith("[") and ": " in v[0]:
                    k+="/"+key
                    v=[x.partition(": ")[2] for x in v]
            d.setdefault(k.removeprefix("!Sample_"),v)
    header=next(csv.reader([f.readline().rstrip("\r\n")],delimiter="\t"))
    assert header[0]=="ID_REF" and header[1:]==d["geo_accession"]
    return d,f
def meta(cache,num):
    d,f=open_matrix(cache,num)
    f.close()
    return d
def char(m,key): return m["characteristics_ch1/"+key]
def pcode(v):
    k=re.search(r'(?<![A-Z0-9])P0*(\d{1,5})(?=\D|$)',v.upper())
    return int(k[1]) if k else None
def celkey(v):
    v=re.sub(r'^(WBM[, ]+|AMP[.\-_]+)',"",str(v).upper().strip().split("/")[-1])
    for suf in (".GZ",".CEL"): v=v.removesuffix(suf)
    return re.sub(r"[^A-Z0-9]","",v)
def ps(m):
    return {pcode(t):i for i,t in enumerate(m["title"]) if pcode(t) is not None}
def cols(m,label):
    return list(zip(*(char(m,k) for k in label)))
def digits(seq):
    j=np.fromstring(seq.replace("null","nan").replace("NA","nan"),sep="\t")
    return j
def lines(f,n):
    for row in f:
        if row.startswith("!series_matrix_table_end"): break
        k,v=row.split("\t",1)
        x=digits(v)
        if len(x)!=n:
            a=v.rstrip("\r\n").split("\t")
            assert len(a)==n
            x=np.array([float(t) if t not in {"","NA","N/A","NaN","null"} else float("nan") for t in a])
        yield k.strip('"'),x
def ancestry(M):
    S={n:set(m["geo_accession"]) for n,m in M.items()}
    ids={n:ps(m) for n,m in M.items()}
    d0,d1=[M[n] for n in (24080,136337)]
    aliases=[{celkey(x) for x in z["title"]} for z in [d0,d1]]
    pairs=sorted(set(ids[24080])&set(ids[136337]))
    sp1,sp2=char(d0,"sex"),char(d1,"gender")
    return {"library_counts":{n:len(s) for n,s in S.items()},
            "older_GSM_intersections":{f"{a}_{b}":len(S[a]&S[b]) for a,b in ((2658,4204),(2658,4581),(4204,4581))},
            "new_vs_old_baseline_GSM_intersections":{n:len(S[24080]&S[n]) for n in (2658,4204,4581)},
            "new_vs_old_normalized_P_alias_intersections":{n:len(set(ids[24080])&set(ids[n])) for n in (2658,4204,4581,136337)},
            "GSE24080_GSE136337_complete_normalized_CEL_names":len(aliases[0]&aliases[1]),
            "GSE24080_GSE136337_common_P_alias_sex_equal":sum(sp1[ids[24080][r]].casefold()==sp2[ids[136337][r]].casefold() for r in pairs)}
def wbm(M):
    a,b=M[136324],M[136337]
    fs=("fnpatid","pointgroup","monthsos","monthspfs","censorforosdate","censorforpfsdate","datesamplernbx","celfilernas")
    al=cols(a,fs)
    b0={p:(os,pfs,co,cp,d,t) for (p,os,pfs,co,cp,d),t in zip(cols(b,("fnpatid","monthsos","monthspfs","censorforosdate","censorforpfsdate","datesamplernbx")),b["title"])}
    w=Counter(r[0] for r in al)
    rr=[r for r in al if r[0] in b0]
    confirm=[r for r in rr if celkey(r[-1])==celkey(b0[r[0]][-1])]
    return {"all_licenced_WBM_records":len(al),"individuals":len(w),
            "WBM_subject_library_multiplicity":dict(sorted(Counter(w.values()).items())),
            "repeat_sample_subjects":sum(i>1 for i in w.values()),
            "WBM_phase_counts":dict(sorted(Counter(v[1] for v in al).items())),
            "shared_Cd138_WBM_subjects":len(w.keys()&b0.keys()),"shared_subject_WBM_columns":len(rr),
            "shared_WBM_baseline_columns":sum(r[1]=="A_BeforeTreatment" for r in rr),
            "WBM_records_with_matching_Cd138_CEL_alias":len(confirm),
            "matched_WBM_records_with_all_same_OS_PFS_censor_date_fields":sum(r[2:6]==b0[r[0]][:4] for r in confirm),
            "same_reference_biopsy_date_from_metadata_among_matched_WBM_records":sum(r[6]==b0[r[0]][4] for r in confirm)}
def clinical(cache,m):
    with gzip.open(cache/"GSE24080-clinical.xls.gz","rb") as f:
        wb=xlrd.open_workbook(file_contents=f.read())
    t=wb.sheet_by_name("ClinInfo"); h=t.row_values(0)
    ic=h.index("CELfilename")
    d={celkey(r[ic]):r for r in (t.row_values(i) for i in range(1,t.nrows))}
    join=[d[celkey(title)] for title in m["title"] if celkey(title) in d]
    j=h.index("PROT")
    q={}
    ticks=[0,10,20,25,30,40,50,75,100]
    for k in sorted({r[j] for r in join}):
        sel=[r for r in join if r[j]==k]; z={}
        for kind in ("OS","EFS"):
            c=h.index(kind+" TIME JUN2008")
            z[kind]={"valid":sum(isinstance(r[c],(int,float)) for r in sel),
                     "risk_counts_at_0_10_20_25_30_40_50_75_100_months":[sum(isinstance(r[c],(float,int)) and r[c]>=x for r in sel) for x in ticks]}
        q[str(k)]={"records":len(sel),"outcomes":z}
    return {"source":"ClinInfo, CELfilename, PROT", "expression_columns_with_exact_normalized_CEL_match":len(join),
            "official_cohort_files_all_records":t.nrows-1,"protocol_strata_for_expression_columns":q}
def array_audit(cache,M):
    nv={n:len(M[n]["geo_accession"]) for n in SERIES}
    S0,F0=open_matrix(cache,24080)
    F={}
    for n in (2658,4581): F[n]=open_matrix(cache,n)[1]
    I={}
    base=ps(S0)
    for n in F:
        v=ps(M[n]); shared=sorted(base.keys()&v.keys())
        I[n]={"n":len(shared),"i":np.array([base[k] for k in shared]),"j":np.array([v[k] for k in shared]),
              "s":np.zeros(len(shared)),"d":np.zeros(len(shared)),"v":np.zeros(len(shared),dtype=int),
              "bad_count":np.zeros(len(shared),dtype=int)}
    oldidx={g:j for j,g in enumerate(M[2658]["geo_accession"])}
    oldloc=np.array([oldidx[g] for g in M[4581]["geo_accession"]])
    exact_cached=np.ones(nv[4581],dtype=bool)
    sample_matrix=np.empty((54675,nv[24080]),dtype=np.float64)
    pp=0
    try:
        for (probe,A),r_old,r_ext in zip(lines(F0,nv[24080]),lines(F[2658],nv[2658]),lines(F[4581],nv[4581]),strict=True):
            assert probe==r_old[0]==r_ext[0]
            exact_cached&=(r_old[1][oldloc]==r_ext[1])|(np.isnan(r_old[1][oldloc])&np.isnan(r_ext[1]))
            for n,t,r in [(2658,I[2658],r_old[1]),(4581,I[4581],r_ext[1])]:
                a=A[t["i"]]; raw=r[t["j"]]
                b=np.log2(np.where(raw>0,raw,np.nan))
                diff=a-b; neg=a-np.roll(b,1)
                t["s"]+=np.nan_to_num(diff**2);t["d"]+=np.nan_to_num(neg**2);t["v"]+=np.isfinite(diff)
                t["bad_count"]+=np.isfinite(neg)
            sample_matrix[pp]=A
            pp+=1
    finally:
        F0.close()
        for f in F.values(): f.close()
    assert pp==54675
    out={"full_common_GPL570_probes":pp,
         "GSE4581_columns_equal_to_old_GSE2658_for_every_probe_same_GSM":int(sum(exact_cached)),
         "comparisons_24080_log2_vs_old_transformed":{}}
    for n,t in I.items():
        pos=np.sqrt(t["s"]/t["v"]); neg=np.sqrt(t["d"]/t["bad_count"])
        out["comparisons_24080_log2_vs_old_transformed"][n]={
            "common_p_aliases":t["n"],"usable_probes_min":int(t["v"].min()),
            "rms_log2_difference_min_median_max":[round(float(v),8) for v in [min(pos),np.median(pos),max(pos)]],
            "cutoffs_and_counts_for_matched_pairs":{str(c):int(sum(pos<=c)) for c in (.03,.05,.1,.2,.5)},
            "one_column_rotated_negative_pairs_at_rms_le_0.05":int(sum(neg<=.05)),
            "one_column_rotated_negative_min_rms":round(float(min(neg)),8)}
    return out,sample_matrix
def random_labels(m,A):
    def bh(p):
        j=np.argsort(p); n=len(p); q=np.empty(n)
        q[j]=np.minimum(1.,np.minimum.accumulate((p[j]*n/np.arange(1,n+1))[::-1])[::-1])
        return q
    def fit(groups,use):
        a=groups&use; b=(~groups)&use; n1=int(a.sum()); n0=int(b.sum()); df=n1+n0-2
        d=A[:,a].mean(1)-A[:,b].mean(1)
        v=(A[:,a].var(1,ddof=1)*(n1-1)+A[:,b].var(1,ddof=1)*(n0-1))/df
        u=np.log(np.maximum(v,1e-14))+np.log(df/2)-digamma(df/2)
        excess=np.var(u,ddof=1)-polygamma(1,df/2)
        df0=2*brentq(lambda a:polygamma(1,a)-excess,1e-6,1e8)
        prior=np.exp(np.mean(u)-np.log(df0/2)+digamma(df0/2))
        vm=(df*v+df0*prior)/(df+df0)
        q=bh(2*tdist.sf(np.abs(d)/np.sqrt(vm*(1/n1+1/n0)),df+df0))
        return {"n_group_1_0":[n1,n0],"significant_BH_q_lt_0.05":int(sum(q<.05)),
                "minimum_BH_q":round(float(min(q)),8),"maximum_absolute_mean_diff_log2":round(float(max(abs(d))),8)}
    r=np.array(char(m,"randomly assigned class label"))=="1"
    sex=np.array(char(m,"sex"))=="male"
    strata=np.array(char(m,"maqc_distribution_status"))
    ms={k.split(" (",1)[0].split("/")[-1]:dict(Counter(x.rsplit(": ",1)[-1] for x in m[k])) for k in m if "milestone outcome" in k}
    return {"probes":len(A),"source_tissues":dict(Counter(m["source_name_ch1"])),
            "negative_label_case_counts_by_collection_partition":{
                s:{"1":int(sum((strata==s)&r)),"0":int(sum((strata==s)&~r))}
                for s in ("Training","Validation","MAQC_Remove")},
            "clinical_24_month_labels":ms,"tests":{
                "official_random_all":fit(r,np.ones(len(r),dtype=bool)),
                "official_random_training_only":fit(r,strata=="Training"),
                "official_random_validation_only":fit(r,strata=="Validation"),
                "official_sex_positive_control":fit(sex,np.ones(len(r),dtype=bool)),
            }}
def raw(cache,M,offline):
    mats=[M[n] for n in (24080,136337)]
    look=[{celkey(t):i for i,t in enumerate(d["title"])} for d in mats]
    keys=sorted(look[0].keys()&look[1].keys())
    indices=[round(i*(len(keys)-1)/11) for i in range(12)]
    loc=cache/"cel_audit"; loc.mkdir(exist_ok=True)
    def get(j,k,side):
        p=loc/f"{j}-{side}.cel.gz"
        if not p.exists():
            if offline: raise FileNotFoundError(f"raw pair {j} side {side}")
            u=mats[side]["supplementary_file"][look[side][keys[k]]].replace("ftp://","https://")
            tmp=p.with_suffix(p.suffix+".part")
            with req(u) as f,tmp.open("wb") as out:
                for chunk in iter(lambda:f.read(1 << 20),b""): out.write(chunk)
            tmp.replace(p)
        return sha(p,gz=True)
    jobs=[(j,k,x) for j,k in enumerate(indices) for x in range(2)]
    with ThreadPoolExecutor(4) as e: v=list(e.map(lambda args:get(*args),jobs))
    return {"common_normalized_CEL_names":len(keys),"sampling_rule_zero_based":indices,
            "exact_decoded_sha256_pair_count":sum(v[2*j]==v[2*j+1] for j in range(12)),
            "shifted_negative_pair_count":sum(v[2*j]==v[2*((j+1)%12)+1] for j in range(12))}
def article_markers(cache):
    def pd(file, page):
        return " ".join(subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),str(cache/file),"-"],text=True).split())
    stuff={}
    s=(cache/"jin.html").read_text(encoding="utf-8")
    stuff["publisher_abstract_325_234"]=bool(re.search(r"325 MM patients,\s*234 healthy controls",s))
    assert stuff["publisher_abstract_325_234"] and "0.979" in s
    stuff["csu_figure_source"]={}
    with zipfile.ZipFile(cache/"csu-supp-1.docx") as z:
        doc=ElementTree.fromstring(z.read("word/document.xml"))
        t="".join(U.text or "" for U in doc.iter() if U.tag.endswith("}t"))
        img="word/media/image1.tiff"
        with z.open(img) as f:
            decoded_hash=hashlib.file_digest(f,"sha256").hexdigest()
        assert "GSE4581" in t and "0.0015" in t
        stuff["csu_figure_source"]={"archive_member":img,"source_image_tiff_sha256":decoded_hash,
                                  "caption_reports_GSE4581_log_rank_p":0.0015}
    assert all(x in " ".join(pd("ju-full.pdf",p) for p in (3,4,11)) for x in ("relapsed","GSE24080"))
    assert any("GSE136337" in pd("PMC9468480.pdf",p) for p in (2,3,4))
    assert "randomly assigned" in " ".join(pd("maqcii-author.pdf",p) for p in (2,3,4))
    stuff["ju_supplement_Fig_S3E_manual_risk_table_at_time_zero"]={"EFS":[173,39],"OS":[166,48]}
    stuff["csu_supplement_Fig1C_manual_risk_table_at_time_zero"]={"high":207,"low":207}
    return stuff
def main():
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--offline",action="store_true")
    a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    get_manifest(a.cache,a.offline)
    M={n:meta(a.cache,n) for n in SERIES}
    m,A=array_audit(a.cache,M)
    negative=random_labels(M[24080],A)
    del A
    res={"articles":article_markers(a.cache),"accession_ancestry":ancestry(M),
         "CEL_cross_archive_raw_deterministic_subsample":raw(a.cache,M,a.offline),
         "official_age_blind_TT_protocol_source":clinical(a.cache,M[24080]),"matrix_comparison":m,
         "random_negative_control":negative,"whole_marrow_CD138_pairing":wbm(M)}
    a.out.write_text(json.dumps(res,indent=2,ensure_ascii=False,sort_keys=True)+"\n",encoding="utf-8")
if __name__=="__main__": main()
