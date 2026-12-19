#!/usr/bin/env python3
"""Audit native GEO cohorts and fixed five-gene BCR score. Python 3, numpy, scipy.
Usage: OPENBLAS_NUM_THREADS=1 python verify.py > results.json
Optional --ids PATH writes expression-series/candidate flags for the public GSM identifiers.
"""
import argparse,csv,gzip,hashlib,io,json,math,re,urllib.request
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.stats import chi2,ttest_ind,mannwhitneyu

FTP="https://ftp.ncbi.nlm.nih.gov/geo/"
P={
 "cam":("GSE70768",None),"st":("GSE70769",None),"parent":("GSE70770","GPL10558"),
 "snp1":("GSE70770","GPL16104"),"snp2":("GSE70770","GPL20641"),"snp3":("GSE70770","GPL6801"),
 "benB":("GSE6608","GPL92"),"benC":("GSE6608","GPL93"),"benA":("GSE6608","GPL8300"),
 "pcB":("GSE6919","GPL92"),"pcC":("GSE6919","GPL93"),"pcA":("GSE6919","GPL8300"),
 "kuner":("GSE32571",None),
}
SHA={
 "cam":"3e8b8796af39d5fa65429e4ca867450cc6fecc0da9ae0ec58e6103d9127c9131",
 "st":"af36625dc15124ee0b529654bf50f1b29fe9e2d4e78306ebc99b7c4f0a3a902d",
 "parent":"56857eef31ec0735680d70b83f8909408207997c3c1725bc001ebcec19b018f9",
 "snp1":"fd0e11c1dfef37b0e44ebb168e880a1edda019f33ae43a10d07c1c09c4d3d2f8",
 "snp2":"72ee36fe72fd13b3e3c00d5e3d9e4d3379677dfcc847e0552d8d825f92bcb13c",
 "snp3":"47b6fba0fcf526b80003686ab31c3f3fcd6e64a9828a17cedbae30cff36e02d9",
 "pcB":"3807edc1558edb740d31308edd9d4e10907319a83b6c2c8ef5eb246e24bae2af",
 "pcC":"ceda217909bf5d377ffd218ce4f8ed3e4be28610f2c205917138ccfc8699ab17",
 "pcA":"7b89ba6e04d87d3085b8380c8ee16d76b9497bc5d822a97ac6ed994d1ac670ed",
 "benB":"9160f6b8b574010ff8e6c7674181725e52c0296d6b918bfa793b15ed7e18fca7",
 "benC":"aefbecc21e03043d015beeaa49eec89291eef87c614f866b4edbaacf551c9070",
 "benA":"f52a0bee73262a2f582e93f671389cd1b59d4dc40949918d9bff8798ab69c2f6",
 "kuner":"2721f828947be39a96eafcaf1727f356eb1b299a89adfc00048c7d6091df639c",
}
COEF={"B4GALNT4":.4339,"FAM83D":.2942,"COL1A1":.2342,"MYBPC1":-.1351,"CHRM3":-.4798}
TARGET=set(COEF)|{"RNF187","CBX3","ITM2B","TGFB1","EMD","COMP","MYOCD","ACTC1"}

def mdurl(g,p=None):return FTP+f"series/{g[:-3]}nnn/{g}/matrix/{g}{'-'+p if p else ''}_series_matrix.txt.gz"
def download(url):
    request=urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"})
    with urllib.request.urlopen(request,timeout=90) as f:return f.read()
def gz(b):return gzip.open(io.BytesIO(b),"rt",encoding="latin1",newline="")
def nt(a):
    try:return float(a)
    except (ValueError,TypeError):return np.nan
def annot(g):
    url=FTP+f"platforms/{g[:-3] if len(g)>6 else "GPL"}nnn/{g}/annot/{g}.annot.gz"
    b=download(url); out=defaultdict(list)
    with gz(b) as r:
        for l in r:
            z=l.split("\t",4)
            if len(z)>3 and z[2] in TARGET:out[z[2]].append(z[0])
    return dict(out), {"url":url,"sha256":hashlib.sha256(b).hexdigest()}
def matrix(k,g,p,probes):
    url=mdurl(g,p);b=download(url);h=hashlib.sha256(b).hexdigest()
    if k in SHA:assert h==SHA[k],(k,h)
    d,info=defaultdict(list),defaultdict(list)
    ex={}
    with gz(b) as f:
        for l in f:
            if l.startswith("!Sample_"):
                z=next(csv.reader([l],delimiter="\t"));d[z[0][8:]].append(z[1:])
            elif l.startswith("!Series_"):
                z=next(csv.reader([l],delimiter="\t"));info[z[0][8:]].extend(z[1:])
            elif l.startswith("!series_matrix_table_begin"):break
        ids=d["geo_accession"][0]
        if probes:
            hdr=next(csv.reader([next(f)],delimiter="\t"));assert hdr[1:]==ids
            for l in f:
                p0=l.split("\t",1)[0].strip('"')
                if p0 in probes:
                    z=next(csv.reader([l],delimiter="\t"))
                    ex[p0]=np.array([nt(x) for x in z[1:]],dtype=float)
    rows={}
    for i,s in enumerate(ids):
        chars={}
        for v in d["characteristics_ch1"]:
            p0=v[i].split(':',1)
            if len(p0)==2:chars[p0[0].lower().strip()]=p0[1].strip()
        rows[s]=(d["title"][0][i],d["source_name_ch1"][0][i],chars)
    return rows,ex,{"url":url,"sha256":h,"columns":len(ids),
                    "molecules":dict(Counter(d.get("molecule_ch1",[[]])[0])),
                    "series_titles":info["title"],"relations":info["relation"],
                    "types":dict(Counter(d.get("type",[[]])[0]))}
def entry(x):
    a=x[2]; b=a.get("biochemical relapse (bcr)","");f=nt(a.get("total follow up (months)"))
    t=nt(a.get("time to bcr (months)")) if b=="Y" else f if b=="N" else np.nan
    return a.get("sample type","Tumour").lower(),t,b,f,a.get("tumour gleason","")
def good(q):return q[0]=="tumour" and q[2] in ("Y","N") and math.isfinite(q[1]) and q[1]>0
def logrank(t,e,g):
    z=v=0.
    for u in np.unique(t[e]):
        R=t>=u;D=(t==u)&e; n=R.sum();d=D.sum();h=(g&R).sum()
        z+=(g&D).sum()-d*h/n
        if n>1:v+=d*(n-d)*h*(n-h)/(n*n*(n-1))
    s=float(z*z/v) if v>0 else None
    return {"n_hi":int(g.sum()),"n_lo":int((~g).sum()),"ev_hi":int((e&g).sum()),
            "ev_lo":int((e&~g).sum()),"logrank_p":float(chi2.sf(s,1)) if s is not None else None}
def censored_auc(t,e,x,day):
    ca=(t<=day)&e;co=t>day
    if not (ca.any() and co.any()):return None
    G={};g=1.
    for u in np.unique(t[t<=day]):
        G[u]=g
        g*=1-((t==u)&~e).sum()/(t>=u).sum()
    w=np.array([1/G[u] for u in t[ca]])
    a=x[ca,None]-x[None,co]
    return float(w@((a>0)+.5*(a==0)).mean(1)/w.sum())
def maxcut(t,e,x,permutations=1999):
    n=len(x);a=e.astype(float)
    for u in np.unique(t[e]):a[t>=u]-=((t==u)&e).sum()/(t>=u).sum()
    a-=a.mean();ix=np.argsort(x,kind='stable');s=x[ix]
    j=np.where(np.diff(s)>0)[0]+1; j=j[(j>=math.ceil(n*.1))&(j<=math.floor(n*.9))]
    v=np.sqrt(j*(n-j)*np.sum(a*a)/(n*(n-1)))
    z=np.abs(np.cumsum(a[ix])[j-1]/v)
    if not len(z):return None
    p=int(np.argmax(z));cut=float(s[j[p]-1]);rng=np.random.default_rng(142026)
    hi=sum(float(np.max(np.abs(np.cumsum(rng.permutation(a))[j-1]/v))) >= z[p]-1e-12
           for _ in range(permutations))
    return {"cut":cut,"number_cutpoints":len(j),"permutation_p":(int(hi)+1)/(permutations+1),
            **logrank(t,e,x>cut)}
def rnf_label(k,q):
    l,s,a=q
    if k=="kuner":return "tumour" if "_Tumor" in s else "benign"
    if k=="parent":return entry(q)[0]
    sn=s.lower()
    if "adjacent to tumor" in sn:return "adjacent"
    if "normal prostate" in sn:return "donor"
    if "metastatic" in sn:return "metastasis"
    if re.match(r"^pt\d+, tumor samples from patient",sn) or "prostate tumor" in sn or "primary" in sn:return "tumour"
    return "other"
def run(args):
    with ThreadPoolExecutor(5) as p:
        A=dict(zip(("GPL10558","GPL92","GPL93","GPL8300","GPL6947"),
                   p.map(annot,("GPL10558","GPL92","GPL93","GPL8300","GPL6947"))))
        def task(k):
            g,a=P[k];m=(a if a in A else "GPL6947" if k=="kuner" else "GPL10558")
            klist={} if k.startswith("snp") else A[m][0]
            return matrix(k,g,a,{x for y in klist.values() for x in y})
        D=dict(zip(P,p.map(task,P)))
    C={k:{i:entry(q) for i,q in D[k][0].items()} for k in ("cam","st","parent")}
    eligible={k:{i:x for i,x in q.items() if good(x)} for k,q in C.items()}
    assert not set(C["cam"])&set(C["st"])
    assert set(C["cam"])|set(C["st"])==set(C["parent"])
    assert set(eligible["cam"])|set(eligible["st"])==set(eligible["parent"])
    N={k:{"rna_rows":len(rows),"tissue_groups":dict(Counter(x[0] for x in rows.values())),
          "bcr_eligible":len(eligible[k]),"bcr_events":sum(x[2]=="Y" for x in eligible[k].values()),
          "bcr_duration_le84m":int(sum(x[1]<=84 for x in eligible[k].values())),
          "followup_le84m":int(sum(x[3]<=84 for x in eligible[k].values())),
          "bcr_metadata_keys":sorted(set().union(*(set(q[2]) for q in D[k][0].values())))}
          for k,rows in C.items()}
    matching={}
    for k in ("cam","st"):
        ix={i:n for n,i in enumerate(C[k])};jx={i:n for n,i in enumerate(C["parent"])}
        common=sorted(set(D[k][1])&set(D["parent"][1]))
        I=[ix[i] for i in eligible[k]];J=[jx[i] for i in eligible[k]]
        L=np.stack([D[k][1][p][I] for p in common]);R=np.stack([D["parent"][1][p][J] for p in common])
        matching[k]={"same_GSM":len(C[k]), "same_bcr_complete_GSM":len(I),
          "identical_endpoint_time":int(sum(v[1:3]==eligible["parent"][i][1:3] for i,v in eligible[k].items())),
          "tested_annotated_probes":len(common),"values_compared":int(L.size),
          "exact_expression_values":int((L==R).sum()),"max_absolute_expression_difference":float(np.nanmax(abs(L-R)))}
    models={}
    for mode in ("native","log2p","z_pooled"):
        by={};cam_cut=None
        # All cohorts use the same manifest and gene rule (within-gene median of directly mapped probes).
        px=A["GPL10558"][0];pe=D["parent"][1];parent_ix={i:n for n,i in enumerate(C["parent"])}
        G=np.stack([np.nanmedian(np.stack([pe[p] for p in px[g] if p in pe]),axis=0) for g in COEF]).T
        gi=np.array([parent_ix[i] for i in eligible["parent"]])
        if mode=="log2p":G=np.log2(np.maximum(G,0)+1)
        if mode=="z_pooled":G=(G-G[gi].mean(0))/G[gi].std(0)
        X=G@np.array(list(COEF.values()))
        for k in ("cam","st","parent"):
            v=eligible[k];t=np.array([u[1] for u in v.values()]);e=np.array([u[2]=="Y" for u in v.values()]);x=X[[parent_ix[i] for i in v]]
            med=float(np.median(x))
            if k=="cam":cam_cut=med
            outcome={"n":len(v),"events":int(e.sum()),"median":med,
              "IPCW_AUC_1_3_5":[censored_auc(t,e,x,i) for i in (12,36,60)],
              "cohort_median":logrank(t,e,x>med),"cam_median_frozen":logrank(t,e,x>cam_cut),
              "optimized_within_cohort":maxcut(t,e,x)}
            if k=="parent":
                outcome["incorrectly_stack_children_and_mother_same_endpoint_406_rows"]={
                  **logrank(np.tile(t,2),np.tile(e,2),np.tile(x>med,2))}
            by[k]=outcome
        models[mode]=by
    rnf={}; subset_rows=[]
    for k in ("benA","benB","benC","pcA","pcB","pcC","kuner","parent"):
        R,X,_=D[k];lab=np.array([rnf_label(k,q) for q in R.values()])
        platform=P[k][1] if P[k][1] in A else "GPL6947"
        out={"native_labels":dict(Counter(lab)),"rnF187_probes":{}}
        for probe in A[platform][0].get("RNF187",[]):
            if probe not in X:continue
            v=X[probe];g=(lab=="tumour")|(lab=="metastasis");n=(lab=="adjacent")|(lab=="donor")|(lab=="benign")
            out["rnF187_probes"][probe]={"tumour_n":int(g.sum()), "normal_n":int(n.sum())}
            if g.sum()>1 and n.sum()>1:
                a,b=v[g],v[n]
                a=a[np.isfinite(a)];b=b[np.isfinite(b)]
                if len(a)>1 and len(b)>1:
                    out["rnF187_probes"][probe].update({"tumour_mean":float(a.mean()),"normal_mean":float(b.mean()),
                        "welch_p_two_sided":float(ttest_ind(a,b,equal_var=False).pvalue),
                        "Mann_Whitney_p_two_sided":float(mannwhitneyu(a,b,alternative="two-sided").pvalue)})
        if k.startswith("ben"):
            pref="pc"+k[-1]; H,Y,_=D[pref]
            joint=set(R)&set(H)
            assert len(joint)==len(R) and set(lab)=={"adjacent"}
            out["subset_of_GSE6919_matching_platform_GSM"]=len(joint)
            ri={i:j for j,i in enumerate(R)};hi={i:j for j,i in enumerate(H)}
            I=sorted(joint)
            common=sorted(set(X)&set(Y))
            out["same_native_annotated_probe_values"]=int(sum((X[z][[ri[i] for i in I]]==Y[z][[hi[i] for i in I]]).sum() for z in common))
            out["native_annotated_probe_values_compared"]=len(I)*len(common)
            subset_rows.extend((i,platform,"adjacent_normal") for i in I)
        rnf[k]=out
    if args.ids:
        with args.ids.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f,lineterminator="\n");w.writerow(["GSM","source_series","in_super_series_mRNA","public_tissue_type","eligible_BCR"])
            for k in ("cam","st"):
                for i,v in sorted(C[k].items()):w.writerow([i,P[k][0],int(i in C["parent"]),v[0],int(good(v))])
    if args.subset_ids:
        with args.subset_ids.open("w",newline="",encoding="utf-8") as f:
            w=csv.writer(f,lineterminator="\n");w.writerow(["GSM","platform","label","parent","child"])
            for i,p,lab in sorted(subset_rows): w.writerow([i,p,lab,"GSE6919","GSE6608"])
    result={"sources":{k:q[2] for k,q in D.items()},"GPL_annotation":{k:q[1] for k,q in A.items()},
        "public_endpoint_counts":N,"cross_series":matching,"gene_probes":A["GPL10558"][0],
        "published_CRR_coefficients":COEF,"fixed_CRR_BCR_sensitivity":models,"RNF187":rnf}
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False,default=lambda o:o.item()))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--ids",type=Path);p.add_argument("--subset-ids",type=Path);run(p.parse_args())
