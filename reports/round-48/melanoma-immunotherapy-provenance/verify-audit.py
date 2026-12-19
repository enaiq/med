#!/usr/bin/env python3
"""Recompute public biopsy/patient counts and fixed-paper prediction metrics; output aggregates."""
import argparse,collections,csv,gzip,hashlib,json,re,sys,math
from pathlib import Path
import numpy as np
from scipy.stats import beta
from scipy.stats import rankdata

pa=argparse.ArgumentParser()
pa.add_argument("input")
args=pa.parse_args()
d=Path(args.input)
def source(path):
    h=hashlib.sha256()
    with (d/path).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def series(acc):
    m={}
    p={}
    with gzip.open(d/(acc+".matrix.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):break
            if l.startswith("!Sample_"):
                u=next(csv.reader([l],delimiter="\t"))
                if u[0] not in m:m[u[0]]=[]
                m[u[0]].append(u[1:])
    fields={k[8:]:v[0] for k,v in m.items()}
    for k,v in fields.items():
        assert len(v)==len(fields["title"]),k
    for j,(g,t) in enumerate(zip(fields["geo_accession"],fields["title"])):
        p[g]={"title":t}
        for row in m.get("!Sample_characteristics_ch1",[]):
            if ": " in row[j]:
                k,x=row[j].split(": ",1);p[g][k.lower()]=x
        if "description" in fields:p[g]["description"]=fields["description"][j]
    return p
def soft(acc):
    m={}
    p=None
    with gzip.open(d/(acc+".soft.gz"),"rt",encoding="utf-8-sig") as f:
        for l in f:
            l=l.rstrip("\r\n")
            if l.startswith("^SAMPLE = "):
                g=l.partition(" = ")[2]
                m[g]=p={}
            if l.startswith("!Sample_") and p is not None:
                a,_,v=l.partition(" = ")
                if a=="!Sample_characteristics_ch1" and ": " in v:
                    k,x=v.split(": ",1);p[k.lower()]=x
                elif a=="!Sample_relation" and ": " in v:
                    k,x=v.split(": ",1);p[k.lower()]=x
                else:p[a[8:]]=v
    return m
def canon(x):
    if x is None:return None
    mk=re.fullmatch(r"(?:MGH\s*)?(?:patient\s*)?([A-Za-z0-9]+)",x.strip(),re.I)
    if mk is None:return None
    return mk[1].upper()
classmap={"PRCR":1,"PD":0}
m=series("GSE91061")
rna={}
for g,r in m.items():
    k,time=r["title"].split("_")[:2]
    assert time.lower()==r["visit (pre or on treatment)"].lower()
    rna[g]=(k,time,r["response"],r["title"])
def riaz_partition(t,restricted=True):
    return sorted((k,rr,g,tt) for g,(k,v,rr,tt) in rna.items() if t==v and (not restricted or rr in classmap))
def by_phase(part):
    a=collections.Counter(z[0] for z in part)
    return {"biopsies":len(part),"patients":len(a),"label_counts":dict(collections.Counter(z[1] for z in part)),
            "within_phase_repeated_biopsies":sum(v-1 for v in a.values())}
PAIRS=[("ABCC5","ARID1B"),("ZNF577","MAP3K7CL"),("IFT46","PHF3"),("TXNDC17","DNPEP"),
           ("NSG1","SOAT1"),("KNOP1","NCBP1"),("KNOP1","NUP43"),("KNOP1","THOC2"),
           ("AACS","HIVEP2"),("TMPRSS2","GPR88"),("ZNF211","PPP1R16B"),("ELMOD2","AFF1"),
           ("KMT5A","MED22"),("ZNF577","PHLPP2"),("TTLL4","AHCTF1")]
def gaodata(path):
    pairs=PAIRS
    symbols={k for a in pairs for k in a}
    with gzip.open(d/"hg-gene-info.gz","rt",encoding="utf-8") as f:
        next(f)
        ent={p[1]:p[2] for line in f if (p:=line.split("\t"))[0]=="9606" and p[2] in symbols and p[1].isdigit()}
    with gzip.open(d/path,"rt",encoding="utf-8-sig") as f:
        hd=next(csv.reader(f))[1:]
        assert len(set(hd))==len(hd)
        vals={}
        for line in f:
            k,sep,r=line.rstrip().partition(",")
            if k in ent:
                assert ent[k] not in vals
                vals[ent[k]]=np.fromstring(r,sep=",")
    assert vals.keys()==symbols, sorted(symbols-vals.keys())
    assert all(len(x)==len(hd) for x in vals.values())
    votes=np.sum([vals[k]>vals[j] for k,j in pairs],axis=0)
    return hd,vals,pairs,dict(zip(hd,map(int,votes)))
def auc_p(y,s):
    y=np.asarray(y);s=np.asarray(s)
    nr=int(np.sum(y==0));pr=int(np.sum(y==1))
    if not nr or not pr:return None
    return round(float((rankdata(s)[y==1].sum()-pr*(pr+1)/2)/(nr*pr)),12)
def eval_scores(y,s,patient_n):
    y=list(y);s=list(s)
    tp=sum(a==1 and b>=8 for a,b in zip(y,s))
    tn=sum(a==0 and b<8 for a,b in zip(y,s))
    fp=sum(a==0 and b>=8 for a,b in zip(y,s))
    fn=sum(a==1 and b<8 for a,b in zip(y,s))
    return {"n":len(y),"patients":patient_n,
            "tp":tp,"tn":tn,"fp":fp,"fn":fn,"auc":auc_p(y,s),
            "accuracy":round((tp+tn)/len(y),12) if y else None}
def eval_votes(rows,votes):
    return eval_scores([classmap[r] for _,r,_,a in rows],[15-votes[a] for _,r,_,a in rows],len({a for a,_,_,_ in rows}))
def eval_person_votes(rows,votes):
    grouped=collections.defaultdict(list)
    lab={}
    for k,r,_,a in rows:
        grouped[k].append(15-votes[a])
        assert k not in lab or lab[k]==classmap[r]
        lab[k]=classmap[r]
    vals=[sum(v)/len(v) for v in grouped.values()]
    return eval_scores(lab.values(),vals,len(lab))
def name_norm(t):
    return re.sub(r"(?:[_.-])?bam$","",t.strip(),flags=re.I).lower()
def mghexpr(acc):
    fn=acc+".counts.csv.gz"
    with gzip.open(d/fn,"rt",encoding="utf-8-sig",newline="") as f:
        c=csv.reader(f)
        head=next(c)
        if acc=="GSE115821":
            n=6;j=[i for i in range(n,len(head)) if head[i].casefold().endswith(".bam")]
        else:
            n=1;j=[i for i in range(n,len(head)) if head[i] and head[i].casefold() not in ("gene","geneid")]
        sub=dict(zip((name_norm(head[i]) for i in j),j))
        assert len(sub)==len(j)
        genes={}
        for rr in c:
            if rr[0] not in {x for pair in PAIRS for x in pair}:continue
            if rr[0] in genes:
                raise ValueError("duplicate marker gene")
            length=float(rr[5]) if n==6 else 1
            genes[rr[0]]={k:float(rr[i])/length for k,i in sub.items()}
    return genes,sub

def mgh_obj(acc):
    s=soft(acc)
    m={}
    for g,r in s.items():
        k=canon(r.get("patient id") or r.get("description"))
        assert k is not None,r.get("description")
        m[g]=(k,r.get("response",r.get("response immune checkpoint blockade therapy")),r["treatment state"],r["antibody"],r["title"])
    return m
out={}
p=riaz_partition("Pre");q=riaz_partition("On")
all_p=riaz_partition("Pre",False);all_q=riaz_partition("On",False)
pkeys={a for a,_,_,_ in p};qkeys={a for a,_,_,_ in q}
intersect=pkeys&qkeys
p_resp={a:b for a,b,_,_ in p}
q_resp={a:b for a,b,_,_ in q}
h,v,pairs,votes=gaodata("GSE91061.fpkm.csv.gz")
assert set(h)=={k[-1] for k in rna.values()}
selection_swap=collections.Counter((r[1],p_resp[r[0]]) for r in q if r[0] in pkeys and r[1]!=p_resp[r[0]])
a_sup=[]
for fn in ("gao-s7.csv","gao-s8.csv"):
    with (d/fn).open(encoding="utf-8-sig",newline="") as f:
        csvsh=csv.DictReader(f)
        rr=[(row["ID_REF"],row["Response"],row["Sample_title"].replace(".","-")) for row in csvsh]
    a_sup.append(set(rr))
clinical_expected={z[2:]+(z[1],) for z in p}
clinical_actual={(g,t,r) for k in a_sup for g,r,t in k}
actual_training_alignment={"author_s7_and_s8_unique_rows":len(clinical_actual),
    "official_pre_responders_and_nonresponders":len(clinical_expected),
    "exact_gsm_title_response_links":len(clinical_actual&clinical_expected)}

out["riaz"]={"published_matrix_total_biopsies":len(rna),"distinct_patients":len({k[0] for k in rna.values()}),
    "all_phases":{"pre":by_phase(all_p),"on":by_phase(all_q),
                  "shared_patients":len({r[0] for r in all_p}&{r[0] for r in all_q})},
    "gao_PRCR_vs_PD":{"train":by_phase(p),"test":by_phase(q),"shared_Pt_keys":len(intersect),
              "source_author_supplement_training_alignment":actual_training_alignment,
              "share_of_test_biopsy_rows":sum(z[0] in pkeys for z in q),
              "nonoverlap_test":by_phase([z for z in q if z[0] not in pkeys]),
              "within_patient_label_changes":{str(k):v for k,v in selection_swap.items()},
              "aggregate_fixed_15_pairs":{"training":eval_votes(p,votes),"test_all":eval_votes(q,votes),
                  "test_excluding_all_training_people":eval_votes([z for z in q if z[0] not in pkeys],votes),
                  "test_same_people":eval_votes([z for z in q if z[0] in pkeys],votes),
                  "one_mean_score_per_patient_test_all":eval_person_votes(q,votes),
                  "one_mean_score_per_patient_excluding_training":eval_person_votes([z for z in q if z[0] not in pkeys],votes),
                  "always_predict_NR_baseline":{"test_all":sum(z[1]=="PD" for z in q)/len(q),
                        "nonoverlap_test":sum(z[1]=="PD" and z[0] not in pkeys for z in q)/sum(z[0] not in pkeys for z in q)}},
              "table2_a_gt_b":{a+" > "+b:{"R":sum(v[a][h.index(z[-1])]>v[b][h.index(z[-1])] for z in p if z[1]=="PRCR"),
                                          "NR":sum(v[a][h.index(z[-1])]>v[b][h.index(z[-1])] for z in p if z[1]=="PD")} for a,b in pairs}}}
for a in ("GSE115821","GSE168204"):
    mm=mgh_obj(a)
    if a=="GSE115821":aobj=mm
    else:bobj=mm
    gs=soft(a)
    out[a]={"raw_count":len(mm),"distinct_mgh_patient_keys":len({v[0] for v in mm.values()}),
            "response":dict(collections.Counter(v[1] for v in mm.values())),
            "time_drug_recode":{str(k):v for k,v in collections.Counter((v[2],v[3],v[1]) for v in mm.values()).items()},
            "biosample_keys":len({g.get("biosample") for g in gs.values() if g.get("biosample")})}
ka={v[0] for v in aobj.values()};kb={v[0] for v in bobj.values()}
mgh_models={}
for acc,mo,drug in [("GSE115821",aobj,"anti-PD-1"),("GSE168204",bobj,"anti-PD1+anti-CTLA4")]:
    rows=[v for v in mo.values() if v[3]==drug]
    def mstate(r):
        return r[2].split()[0].upper()
    try:
        bv,avail=mghexpr(acc)
        fp={"common_title_keys":len(set(avail)&{name_norm(x[-1]) for x in mo.values()}),
            "required_genes":len(bv),"observed_profiles":len(avail)}
        scorey={}
        if acc=="GSE115821":
            # Count/feature length gives the same pair ordering as FPKM when lengths are valid.
            scorey={v[-1]:15-sum(bv[a][name_norm(v[-1])]>bv[b][name_norm(v[-1])] for a,b in PAIRS)
                    for v in rows if name_norm(v[-1]) in avail}
    except (KeyError,ValueError) as e:
        fp={"input_format_detail":str(e)}
        scorey={}
    groups={"all_drug":rows,"pre":[v for v in rows if mstate(v)=="PRE"],"on":[v for v in rows if mstate(v)=="ON"],
            "as_in_gao_labels_and_phase_pre":[v for v in rows if v[1]=="NR" and mstate(v)=="PRE"],
            "as_in_gao_labels_and_phase_on":[v for v in rows if v[1]=="NR" and mstate(v)=="ON"]}
    def result(gg):
        if not len(gg):return {}
        good=[v for v in gg if v[-1] in scorey]
        findings={"b":len(gg),"people":len({r[0] for r in gg}),"response":dict(collections.Counter(x[1] for x in gg)),
                  "n_with_computable_rank_score":len(good)}
        if len(good):
            findings["scores"]=eval_scores([int(r[1]=="R") for r in good],[scorey[r[-1]] for r in good],
                                                      len({r[0] for r in good}))
        return findings
    mgh_models[acc]={"derivation":fp,"groups":{k:result(gg) for k,gg in groups.items()}}
out["mgh_drug_scopes"]=mgh_models
out["mgh_cross"]={"patient_key_overlap":len(ka&kb),
    "normalised_sample_title_overlap":len({re.sub(r"[_-]","",v[-1]).casefold().replace("bam","") for v in aobj.values()}&
        {re.sub(r"[_-]","",v[-1]).casefold().replace("bam","") for v in bobj.values()}),
    "biosample_overlap":len({g["biosample"] for g in soft("GSE115821").values() if "biosample" in g}&
                           {g["biosample"] for g in soft("GSE168204").values() if "biosample" in g})}
hugo=series("GSE78220")
def hp(r):
    k=r.get("patient id",r["title"])
    return re.sub(r"^(Pt\d+)[AB]$",r"\1",k)
out["hugo"]={"biopsies":len(hugo),"published_patient_number_namespace_groups":len({hp(r) for r in hugo.values()}),
             "biopsy_times":dict(collections.Counter(r.get("biopsy time","missing") for r in hugo.values())),
             "response_labels":dict(collections.Counter(r["anti-pd-1 response"] for r in hugo.values()))}
out["sha256"]={p:source(p) for p in ["GSE91061.matrix.gz","GSE91061.fpkm.csv.gz","hg-gene-info.gz","GSE115821.soft.gz","GSE168204.soft.gz","GSE78220.matrix.gz","GSE115821.counts.csv.gz","GSE168204.counts.csv.gz","gao-s7.csv","gao-s8.csv"]}
out["gao_table_1_590"]={"published_validation_row_sum":38+8+18+57+469,
    "ici_outcome_unavailable_proxy_databases":57+469,"single_class_genomic_outcome_rows":8+18,
    "mixed_class_on_treatment_riaz_rows":38,"mixed_class_on_treatment_riaz_training_subject_rows":27,
    "accuracy_and_exact_95_ci_from_selected_negative_rows":{
        str(n): [1.0, float(beta.ppf(.025,n,1)),1.0] for n in (8,18)}}
def nj(x):
    if isinstance(x,(np.integer,np.bool_)):return x.item()
    raise TypeError(type(x))
print(json.dumps(out,indent=2,sort_keys=True,default=nj))
