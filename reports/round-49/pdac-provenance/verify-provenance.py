#!/usr/bin/env python3
"""Reproduce public PDAC cohort lineage from archived sample metadata; outputs counts only."""
import argparse,collections,concurrent.futures,csv,gzip,hashlib,json,math,re,tarfile,time,urllib.parse,urllib.request,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import ttest_rel,wilcoxon
from scipy.optimize import minimize_scalar
from scipy.stats import norm,chi2

ap=argparse.ArgumentParser()
ap.add_argument("input")
ap.add_argument("--raw",action="store_true")
a=ap.parse_args()
d=Path(a.input)
def source(n):
    with (d/n).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def xmlmeta(n):
    fn=d/(n+".matrix.gz")
    head=collections.defaultdict(list)
    with gzip.open(fn,"rt",encoding="utf-8-sig") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):break
            if line.startswith(("!Sample_","!Series_")):
                rr=next(csv.reader([line],delimiter="\t"))
                head[rr[0]].append(rr[1:])
    col=head["!Sample_geo_accession"][0]
    sli={}
    for i,g in enumerate(col):
        q={}
        for k,rows in head.items():
            if k.startswith("!Sample_") and k!="!Sample_characteristics_ch1":
                q[k[8:]]=rows[0][i]
        for row in head.get("!Sample_characteristics_ch1",[]):
            if ": " in row[i]:
                k,v=row[i].split(": ",1);q[k.lower()]=v
        sli[g]=q
    return head,sli
def take_probes(n, probes):
    expr={}
    with gzip.open(d/(n+".matrix.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
        keys=next(csv.reader([next(f)],delimiter="\t"))[1:]
        for l in f:
            if l.startswith("!"):break
            k,_,rest=l.rstrip("\n").partition("\t")
            k=k.strip('"')
            if k in probes:
                values=np.fromstring(rest.replace('"',''),sep="\t")
                assert len(values)==len(keys)
                expr[k]=dict(zip(keys,map(float,values)))
    return expr
def aff2299(name):
    m=re.search(r"A2299[_-](\d+)",name,re.I)
    return int(m[1]) if m else None
def num(x):
    try: z=float(x)
    except (ValueError,TypeError): return None
    return z if math.isfinite(z) else None
def index_clinic(gh):
    c={}
    for g,r in gh.items():
        k=aff2299(r["supplementary_file"])
        assert k is not None and k not in c
        c[k]=(g,num(r.get("os.year")),num(r.get("death")))
    return c
with (d/"E-MTAB-6134.sdrf.txt").open(encoding="utf-8-sig",newline="") as f:
    e=list(csv.DictReader(f,delimiter="\t"))
assert len({x["Source Name"] for x in e})==len(e)
belg={aff2299(x["Array Data File"]):x for x in e if x["Characteristics[clinical center]"]=="Belgium"}
assert None not in belg and len(belg)==sum(x["Characteristics[clinical center]"]=="Belgium" for x in e)
gh,gg=xmlmeta("GSE85916")
gk=index_clinic(gg)
k=belg.keys()&gk.keys()
eligible_r={j for j,(_,t,y) in gk.items() if y in (0,1) and t is not None and t*365.25>=30}
eligible_k={j for j,x in belg.items() if num(x["Characteristics[os.event]"]) in (0,1)
          and (t:=num(x["Characteristics[os.delay]"])) is not None and t*365.25/12>=30}
full_surv=[x for x in e if num(x["Characteristics[os.event]"]) in (0,1)
          and (t:=num(x["Characteristics[os.delay]"])) is not None and t*365.25/12>=30]
both=eligible_r&eligible_k
time_err=[abs(gk[j][1]*12-num(belg[j]["Characteristics[os.delay]"])) for j in both]
brussels={
 "gse85916_public_arrays":len(gg),"e_mtab_6134_raw_source_rows":len(e),
 "e_mtab_6134_center_counts":dict(collections.Counter(x["Characteristics[clinical center]"] for x in e)),
 "A2299_complete_array_code_matches":len(k),
 "survival_30_day_rule_parent_all":len(full_surv),"survival_30_day_rule_parent_brussels":len(eligible_k),
 "survival_30_day_rule_gse85916":len(eligible_r),"survival_eligible_overlap":len(both),
 "identical_event_values":sum(gk[j][2]==num(belg[j]["Characteristics[os.event]"]) for j in both),
 "identical_time_after_month_year_conversion_tolerance1e_7":sum(x<1e-7 for x in time_err),
 "time_max_absolute_difference_in_months":max(time_err),"box_age_or_other_attributes_not_used_as_linkage":True,
 "eligible_e_mtab_after_removing_all_79_shared_codes":len(full_surv)-len(both),
 "TCR_if_reported_GSE85916_78_with_OS_subset_of_public_eligible":min(78,len(both)),
}
if a.raw:
    ordered=sorted(k); chosen=[ordered[(len(ordered)-1)*i//10] for i in range(11)]
    files={}
    with tarfile.open(d/"GSE85916.raw.tar","r:*") as f:
        for x in f:
            if x.isfile() and x.name.lower().endswith(".cel.gz") and (z:=aff2299(x.name)) in chosen:
                assert z not in files
                with f.extractfile(x) as gr,gzip.GzipFile(fileobj=gr) as u:
                    files[z]=hashlib.file_digest(u,"sha256").digest()
    def read_raw(z):
        nam=belg[z]["Array Data File"]
        assert nam==Path(nam).name, "expected a public registered array filename only"
        req=urllib.request.Request("https://www.ebi.ac.uk/biostudies/files/E-MTAB-6134/"+
                                   urllib.parse.quote(nam),headers={"User-Agent":"Mozilla/5.0"})
        for i in range(2):
            try:
                with urllib.request.urlopen(req,timeout=18) as ff:
                    content=ff.read()
                    if len(content)<5000000: raise OSError("unexpected raw file length")
                    return hashlib.sha256(content).digest()
            except (OSError,TimeoutError):
                if i==0:time.sleep(.5)
        return None
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        eb=dict(zip(chosen,pool.map(read_raw,chosen)))
    av={z for z,v in eb.items() if v is not None and z in files}
    swap=[(chosen[0],chosen[-1]),(chosen[-1],chosen[0])]
    brussels["raw_CEL"]={"deterministic_sample_positions_n":len(chosen),"geo_files":len(files),"ebi_files_read":len(av),
                         "decoded_bytes_sha256_identical":sum(files[z]==eb[z] for z in av),
                         "swapped_comparable_n":sum(u in files and v in av for u,v in swap),
                         "swapped_sha256_identical":sum(u in files and v in av and files[u]==eb[v] for u,v in swap),
                         "geo_archive_sha256":source("GSE85916.raw.tar")}
nci_names=["GSE28735","GSE62452","GSE78229","GSE183795"]
met={n:xmlmeta(n)[1] for n in nci_names}
def gnums(x):
    return int(x.removeprefix("GSM"))
cg={gnums(g):g for g in met["GSE62452"]}
pairs={g:cg[gnums(g)+815201] for g in met["GSE28735"] if gnums(g)+815201 in cg}
assert len(pairs)==90
aa,bb=met["GSE28735"],met["GSE62452"]
def st(r):
    y=r.get("tissue","").casefold()
    if y in ("n","normal","non-tumor") or "non-tumor" in y or "normal" in y:return "normal"
    if y=="t" or y.startswith("tumor") or "tumor" in y:return "tumor"
    return y
def os624(r):
    t=num(r.get("survival months"))
    j=r.get("survival status","").strip().casefold()
    return (t, {"dead":1,"alive":0,"deceased":1,"living":0,"1":1,"0":0,"censor":0}.get(j))
def os287(r):
    t=num(r.get("survival_month"))
    j=r.get("cancer_death","").strip().casefold()
    return (t,{"yes":1,"no":0,"1":1,"0":0,"alive":0,"dead":1}.get(j))
def os782(r):
    return os624(r)
a287={g for g,x in aa.items() if st(x)=="tumor" and (z:=os287(x))[0] is not None and z[1] is not None}
a624={g for g,x in bb.items() if st(x)=="tumor" and (z:=os624(x))[0] is not None and z[1] is not None}
a782={g for g,x in met["GSE78229"].items() if st(x)=="tumor" and (z:=os782(x))[0] is not None and z[1] is not None}
h=met["GSE183795"]
def astem(u):
    return re.sub(r"^GSM\d+_", "", u.rsplit("/",1)[-1],flags=re.I).casefold()
bfile={astem(r["supplementary_file"]):g for g,r in bb.items()}
hfile={astem(r["supplementary_file"]):g for g,r in h.items()}
assert len(bfile)==len(bb) and len(hfile)==len(h)
shared_183795=bfile.keys()&hfile.keys()

nci={"sample_counts":{n:len(v) for n,v in met.items()},"known_GSE28735_pair_count":len(pairs),
     "NCI_tissue_matches":sum(st(aa[x])==st(bb[y]) for x,y in pairs.items()),
     "GSE78229_direct_GSE62452_GSM_overlap":len(set(met["GSE78229"])&bb.keys()),
     "GSE183795_direct_GSE62452_GSM_overlap":len(h.keys()&bb.keys()),
     "GSE183795_direct_GSE28735_GSM_overlap":len(h.keys()&aa.keys()),
     "GSE183795_complete_original_file_stem_GSE62452_matches":len(shared_183795),
     "GSE183795_complete_original_file_stem_tissue_agreement":sum(st(bb[bfile[j]])==st(h[hfile[j]]) for j in shared_183795),
     "GSE183795_complete_original_file_stem_tumor":sum(st(bb[bfile[j]])=="tumor" for j in shared_183795),
     "known_OS_labeled_counts":dict(GSE28735=len(a287),GSE62452=len(a624),GSE78229=len(a782)),
     "known_GSE78229_OS_with_parent":len(a782&a624),
     "known_GSE28735_OS_with_parent":sum(pairs[g] in a624 for g in a287),
     "known_survival_union_in_parent_GSM_namespace":len(a624|a782|{pairs[g] for g in a287})}
def groupn(r):
    s=r["title"]
    m=re.search(r"patient sample (\d+)",s,re.I)
    return int(m[1]) if m else None
npair={}
for g,r in aa.items():
    j=groupn(r);assert j is not None
    npair.setdefault(j,{})[st(r)]=g
assert all(z.keys()=={"tumor","normal"} for z in npair.values())
u287=take_probes("GSE28735",{"8100615"})["8100615"]
u624=take_probes("GSE62452",{"8100615"})["8100615"]
def pair_summary(pairs,v):
    b=np.array([v[n] for n,t in pairs]);c=np.array([v[t] for n,t in pairs]);rr=c-b
    return {"n_pairs":len(b),"median_tumor_minus_normal":float(np.median(rr)),
            "positive_diff_n":int(np.sum(rr>0)),"paired_t_p":float(ttest_rel(c,b).pvalue),
            "signed_rank_p":float(wilcoxon(rr,method="approx").pvalue)}
qknown=[(v["normal"],v["tumor"]) for v in npair.values()]
qparent=[(pairs[n],pairs[t]) for n,t in qknown]
nci["tcr_uba6_pdac_vs_normal_same_paired_cases"]={
            "GSE28735_in_its_series":pair_summary(qknown,u287),
            "GSE62452_same_45_pairs_only":pair_summary(qparent,u624),
            "Pearson_between_paired_differences":float(np.corrcoef([u287[t]-u287[n] for n,t in qknown],
                [u624[t]-u624[n] for n,t in qparent])[0,1])}
def cox(x,t,d):
    x=np.asarray(x); t=np.asarray(t);d=np.asarray(d)
    uq=sorted(set(t[d==1]))
    risk_masks=[np.flatnonzero(t>=j) for j in uq]
    event_masks=[np.flatnonzero((t==j)&(d==1)) for j in uq]
    def ll(b, order=0):
        y=x*b
        out=0.0
        ww=np.exp(y-np.max(y))
        for rs,es in zip(risk_masks,event_masks):
            k=len(es)
            rv=ww[rs].sum();ee=ww[es].sum()
            if order==0:
                out+=y[es].sum()-k*np.max(y)-sum(np.log(rv-ee*j/k) for j in range(k))
            if order==2:
                b1,b2=(x[rs]*ww[rs]).sum(),(x[rs]**2*ww[rs]).sum()
                k1,k2=(x[es]*ww[es]).sum(),(x[es]**2*ww[es]).sum()
                for j in range(k):
                    den=rv-ee*j/k
                    out+=(b2-k2*j/k)/den-((b1-k1*j/k)/den)**2
        return out
    res=minimize_scalar(lambda b:-ll(b),bounds=(-10,10),method="bounded",options={"xatol":1e-10})
    beta=float(res.x); se=1/math.sqrt(ll(beta,2));p=2*norm.sf(abs(beta/se))
    return {"hr":round(math.exp(beta),8),"ci95":[round(math.exp(beta-1.95996398454*se),8),round(math.exp(beta+1.95996398454*se),8)],
      "p":round(float(p),10),"n":len(x),"events":int(d.sum())}
def lgr(x,t,d):
    y=np.array(x,dtype=bool);t=np.array(t);d=np.array(d)
    k0=v0=0.0
    for u in sorted(set(t[d==1])):
        ns=(t>=u);ev=(t==u)&(d==1);n=ns.sum();ee=ev.sum();aa=(y&ns).sum()
        k0+=(y&ev).sum()-aa*ee/n
        if n>1:v0+=ee*aa/n*(1-aa/n)*(n-ee)/(n-1)
    return round(float(chi2.sf(k0*k0/v0,1)),10) if v0>0 else None
def xrs(part, expr, os):
    ordered=sorted(part)
    xx=np.array([expr[g] for g in ordered]);tt=np.array([os(g)[0] for g in ordered]);yy=np.array([os(g)[1] for g in ordered],dtype=int)
    return xx,tt,yy
p859=["11730893_a_at","11730894_a_at","11730895_at","11762649_at"]
aex=take_probes("GSE85916",set(p859))
v79={gk[z][0]:gk[z][1:] for z in eligible_r}
vals={**aex}
vals["average_four_UBA6_probes"]={j:float(np.mean([aex[p][j] for p in aex])) for j in v79.keys()}
risk={}
for p,ee in vals.items():
    x,t,y=xrs(v79.keys(),ee,lambda z:v79[z])
    h=cox(x,t,y)
    o=np.argsort(x)
    hi=np.ones(len(x),dtype=bool);hi[o[:9]]=False
    risk[p]={"continuous":h,"top_70_vs_low_9_logrank":lgr(hi,t,y),
             "median_split_logrank":lgr(x>np.median(x),t,y),
             "n_new_if_e_mtab_6134_fits_to_parent":len(set(eligible_r)-eligible_k)}
    if p=="average_four_UBA6_probes":
        hs=[]
        for i in range(len(x)):
            kk=np.arange(len(x))!=i
            h1=cox(x[kk],t[kk],y[kk])
            hs.append(h1)
        risk[p]["remove_any_one_from_79_continuous_hazard_range"]=[min(z["hr"] for z in hs),max(z["hr"] for z in hs)]
        risk[p]["remove_any_one_matches_published_rounded_HR_CI"]=[z for z in hs if round(z["hr"],2)==3.64 and [round(v,2) for v in z["ci95"]]==[1.20,11.12]]
nci_ge={g:os624(bb[g]) for g in a624}
def np_os(vals):
    x,t,y=xrs(vals.keys(),u624,lambda j:vals[j])
    oo=np.argsort(x);ht=np.zeros(len(x),dtype=bool);ht[oo[-21:]]=True
    cutoff=(x[oo[-21]]+x[oo[-22]])/2
    keep=np.array([g not in set(pairs.values()) for g in sorted(vals)])
    return {"published_number_high_fixed":21,
            "all_eligible_continuous":cox(x,t,y),"all_top_21_logrank":lgr(ht,t,y),
            "source_nonoverlap_after_GSE28735_tumors_only":int(np.sum(keep)),
            "remaining_fixed_cutoff_logrank":lgr(x[keep]>cutoff,t[keep],y[keep]),
            "remaining_continuous":cox(x[keep],t[keep],y[keep])}
nci["uba6_parent_OS_sensitivity"]={"use_all_complete_source_OS":np_os(nci_ge),
                                 "apply_result_survival_at_least_30_days":np_os({k:v for k,v in nci_ge.items() if v[0]*365.25/12>=30}),
                                 "minimum_published_source_OS_months":min(v[0] for v in nci_ge.values())}
xp,tp,yp=xrs(nci_ge.keys(),u624,lambda j:nci_ge[j])
z=np.argsort(xp); cut0=(xp[z[-21]]+xp[z[-22]])/2
active=tp*365.25/12>=30
nci["tcr_figure_1f_same_cutoff_after_excluding_lt_30_days"]={"retained_patients":int(np.sum(active)),
    "retained_high":int(np.sum((xp>cut0)&active)),"p_logrank":lgr(xp[active]>cut0,tp[active],yp[active]),
    "all_65_p_logrank":lgr(xp>cut0,tp,yp),"removed_events":int(yp[~active].sum())}
results={"brussels":brussels,"tcr_uba6_gse85916_probe_sensitivity":risk,"nci":nci,
 "source_hashes":{f:source(f) for f in ["E-MTAB-6134.sdrf.txt","GSE85916.matrix.gz"]+[n+".matrix.gz" for n in nci_names]}}
print(json.dumps(results,indent=2,sort_keys=True,allow_nan=False))
