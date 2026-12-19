#!/usr/bin/env python3
"""Check original CheckMate assay/response flags and exact figure rank constraints."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from csv import DictReader
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, erfc, sqrt
from pathlib import Path
from shutil import copyfileobj
from subprocess import check_output
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen
import json,re
from openpyxl import load_workbook

ASSETS={
    "limd2.pdf": ("https://www.nature.com/articles/s41598-025-27315-z.pdf",
                  "9b90cc558a770cec5920d43fe88de3834b5d91aafa0222c45b0f37234ba624d1"),
    "sdrf-3218.tsv": ("https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/218/E-MTAB-3218/Files/E-MTAB-3218.sdrf.txt",
                      "179c2bdb5f575b3ae3d51bcccadabd96910e7041e8397c117220030c13487427"),
    "limd2-s1.xlsx": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-27315-z/MediaObjects/41598_2025_27315_MOESM1_ESM.xlsx",
        "473a48f19cf3c30c98a1fe7ea50f40d95db69753ca8809705ac3be033977fe49"),
    "braun-moesm2.xlsx": (
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0839-y/MediaObjects/41591_2020_839_MOESM2_ESM.xlsx",
        "a1f8683676d416b255291dcaa007aa0fa48c736c23e6a7a566664ba528bf205b"),
}
def pubtext(p):
    s=check_output(["pdftotext","-layout",str(p),"-"]).decode()
    compact=" ".join(s.split())
    return {
      "RECIST_v1_1_in_methods": "according to RECIST v1.1 criteria" in compact,
      "baseline_assay_declared_bulk_RNA_seq_in_results":
          "independent ICI-treated bulk RNA-seq cohort" in compact,
      "reported_R_NR":tuple(map(int,re.search(r"E-MTAB-3218 \((\d+)R vs\. (\d+)NR\)",compact).groups())),
      "Fig5B_Mann_Whitney_P":float(re.search(r"Mann[–-]Whitney U test,\s*p = (0\.\d+)\)",compact)[1]),
      "Fig5E_AUC":float(re.search(r"ROC analysis yielded an AUC of (0\.\d+)",compact)[1]),
      "Fig5E_sensitivity_specificity":[float(x) for x in
                    re.search(r"sensitivity of (0\.\d+) and a specificity of (0\.\d+)",compact).groups()],
      "Fig5D_P_and_V":[float(x) for x in
                    re.search(r"p = (0\.\d+), Cramer’s V = (0\.\d+)",compact).groups()],
    }

def keep_source(p,online):
    for n,(url,expected) in ASSETS.items():
        near=p/n
        if not near.exists():
            if not online: raise FileNotFoundError(near)
            with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0"}), timeout=150) as u,near.open("wb") as f:
                copyfileobj(u,f)
        assert sha256(near.read_bytes()).hexdigest()==expected,n

def raw_sdrf(p):
    freq=defaultdict(set)
    per=defaultdict(list)
    with p.open(newline="") as f:
        rows=list(DictReader(f,delimiter="\t"))
    for r in rows:
        case=r["Characteristics[individual]"]
        phase=r["Characteristics[biopsy timepoint]"]
        assert case and phase not in freq[case]
        freq[case].add(phase); per[phase].append(r)
    assert set(per)=={"Screen","Week4"}
    def group(rs):
        return {
          "N":len(rs),
          "BOR": Counter(r["Characteristics[BOR]"] for r in rs),
          "Response20pct":Counter(r["Characteristics[Response20pct]"] for r in rs),
          "joint":Counter(r["Characteristics[BOR]"]+"/"+r["Characteristics[Response20pct]"] for r in rs),
        }
    return {"platform":Counter(r["Array Design REF"] for r in rows),
            "technology":Counter(r["Technology Type"] for r in rows),"assay_rows":len(rows),
            "distinct_individual_keys":len(freq),
            "timepoint_pattern_individuals":Counter("+".join(sorted(t)) for t in freq.values()),
            "separate_timepoints":{phase:group(rs) for phase,rs in per.items()}}

def trial_lineage(p):
    with (p/"sdrf-3218.tsv").open(newline="") as f:
        data=list(DictReader(f,delimiter="\t"))
    base={int(x["Characteristics[individual]"]):x for x in data
          if x["Characteristics[biopsy timepoint]"]=="Screen"}
    week={int(x["Characteristics[individual]"]):x for x in data
          if x["Characteristics[biopsy timepoint]"]=="Week4"}
    w=load_workbook(p/"limd2-s1.xlsx",read_only=True,data_only=True)
    n_claimed={}
    for r in w.active.values:
        for v in r:
            if isinstance(v,str) and (m:=re.fullmatch(r"Checkmate(\d{3}):(\d+)\s*",v)):
                n_claimed["CM-"+m[1]]=int(m[2])
    assert n_claimed=={"CM-009":16,"CM-010":45,"CM-025":250}
    w.close()
    w=load_workbook(p/"braun-moesm2.xlsx",read_only=True,data_only=True)
    vals=w["S1_Clinical_and_Immune_Data"].values
    next(vals); headers=next(vals)
    want=("SUBJID","Cohort","RNA_ID","Sex","ORR","OS","PFS")
    offsets={k:headers.index(k) for k in want}
    c=[{k:r[i] for k,i in offsets.items()} for r in vals if r[offsets["Cohort"]] in n_claimed]
    w.close()
    indexed={int(re.fullmatch(r"RCC_(\d+)",x["SUBJID"])[1]):x for x in c if x["Cohort"]=="CM-009"}
    cmrna={k for k,r in indexed.items() if r["RNA_ID"] not in (None,"","NA","-")}
    assert len(indexed)==35 and len(cmrna)==n_claimed["CM-009"]
    check={}
    for label,tab in (("Screen",base),("Week4",week),("Any_EBI_visit",base|week)):
        common=indexed.keys() & tab.keys()
        fields=Counter()
        for k in common:
            bb=indexed[k]; ee=tab[k]
            fields["sex"]+=str(bb["Sex"]).lower()==ee["Characteristics[sex]"].lower()
            fields["best_overall_response"]+=bb["ORR"]==ee["Characteristics[BOR]"]
            for t in ("OS","PFS"):
                dd=abs(float(bb[t])*365/12-float(ee["Characteristics["+t+"]"]))
                fields[t+"_within_half_day"]+=dd<.5
                fields[t+"_within_one_day"]+=dd<1.001
        # Deliberate offset controls compare unrelated suffixes from the same public trial.
        controls={}
        for delta in (-1,1):
            eligible=[(indexed[k],tab[k+delta]) for k in indexed if k+delta in tab]
            controls[delta]={"N":len(eligible),
              "OS_and_PFS_both_within_one_day":sum(
                all(abs(float(bb[t])*365/12-float(ee["Characteristics["+t+"]"]))<1.001 for t in ("OS","PFS"))
                for bb,ee in eligible)}
        check[label]={"suffix_candidates":len(common),"field_close_matches":fields,
            "offset_controls":controls,"Braun_RNA_has_suffix_candidate":len(cmrna & common),
            "Braun_RNA_evaluable_for_20pct":sum(tab[k]["Characteristics[Response20pct]"] in {"20pctDec","Not20pct"}
                                                  for k in cmrna & common)}
    return {"claimed_CheckMate_composition_from_LIMD2_Table_S1":n_claimed,
            "Braun_S1_CM009_clinical_rows":len(indexed),"Braun_S1_CM009_RNA_rows":len(cmrna),
            "public_trial_key_and_duration_checks":check}

def rounds(v,digits,val):
    return F(str(val)) - F(1,2*10**digits) <= v < F(str(val)) + F(1,2*10**digits)

def exact_null_p(m,n):
    # Distribution of U for ranks 1..m+n, without ties; fixed group sizes.
    maxsum=m*(m+2*n+1)//2
    dist=[[0]*(maxsum+1) for _ in range(m+1)]
    dist[0][0]=1
    for rank in range(1,m+n+1):
        for j in range(min(rank,m),0,-1):
            for total in range(maxsum-rank+1):
                dist[j][total+rank]+=dist[j-1][total]
    start=m*(m+1)//2
    counts=dist[m][start:]
    assert len(counts)==m*n+1 and sum(counts)==comb(m+n,m)
    return [min(1.,2.*sum(counts[max(i,m*n-i):])/comb(m+n,m)) for i in range(m*n+1)]

def pearson(t):
    a,b,c,d=t
    n=sum(t)
    x=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return {"chi_square":x,"P":erfc(sqrt(x/2)),"Cramer_V":sqrt(x/n)}

@lru_cache(None)
def rank_bounds(a,b,n):
    """Within one threshold side, old U -> attainable min/max new U (no ties).
    Scores are appended from lowest to highest. A = unchanged positive;
    B = old positive moved to new negatives; N = unchanged negative."""
    if a==b==n==0:return {0:(0,0)}
    out={}
    def combine(table,add_old,add_new):
        for u,(lo,hi) in table.items():
            u+=add_old
            prior_lo,prior_hi=out.get(u,(float("inf"),float("-inf")))
            out[u]=(min(prior_lo,lo+add_new),max(prior_hi,hi+add_new))
    if a:combine(rank_bounds(a-1,b,n),n,n+b)
    if b:combine(rank_bounds(a,b-1,n),n,0)
    if n:combine(rank_bounds(a,b,n-1),0,0)
    return out

def relabel_cases(tp,fn,fp,tn,shift,admissible_old_u):
    actual_pos=tp+fn-shift
    actual_neg=fp+tn+shift
    out=[]
    for x in range(max(0,shift-fn),min(tp,shift)+1):
        table=[tp-x,fn-(shift-x),fp+x,tn+shift-x]
        high=rank_bounds(table[0],x,fp)
        low=rank_bounds(table[1],shift-x,tn)
        old_cross=tp*tn
        new_cross=table[0]*table[3]
        attainable=[(hlo+llo+new_cross,hhi+lhi+new_cross) for hu,(hlo,hhi) in high.items()
                    for lu,(llo,lhi) in low.items() if hu+lu+old_cross in admissible_old_u]
        assert attainable
        u=[min(x[0] for x in attainable),max(x[1] for x in attainable)]
        out.append({"moved_among_old_threshold_high":x,"tp_fn_fp_tn":table,
                    "sensitivity":table[0]/actual_pos,"specificity":table[3]/actual_neg,
                    "PPV":table[0]/(table[0]+table[2]),"Pearson":pearson(table),
                    "attainable_U_range_no_ties":u,"attainable_AUC_range_no_ties":[v/(actual_pos*actual_neg) for v in u]})
    return out

def audit(p):
    q=pubtext(p/"limd2.pdf")
    g=raw_sdrf(p/"sdrf-3218.tsv")
    base=g["separate_timepoints"]["Screen"]
    m,n=q["reported_R_NR"]
    assert (m,n)==(base["Response20pct"]["20pctDec"],base["Response20pct"]["Not20pct"])==(13,43)
    recist=[base["BOR"]["CR"]+base["BOR"]["PR"],base["BOR"]["SD"]+base["BOR"]["PD"]]
    assert recist==[9,47] and base["joint"]["SD/20pctDec"]==4
    sens,spec=q["Fig5E_sensitivity_specificity"]
    matrices=[(tp,m-tp,n-tn,tn) for tp in range(m+1) for tn in range(n+1)
              if rounds(F(tp,m),2,sens) and rounds(F(tn,n),2,spec)]
    assert matrices==[(11,2,17,26)]
    tp,fn,fp,tn=matrices[0]
    auc=q["Fig5E_AUC"]
    p_exact=exact_null_p(m,n)
    old_us={i for i in range(m*n+1) if rounds(F(i,m*n),2,auc)}
    bound_under_tied_normal=(erfc((float(F(str(auc))-F(1,200))*m*n-m*n/2-.5)
                                    /sqrt(2*m*n*(m+n+1)/12)))
    return {
      "source_sha256":{f:d for f,(u,d) in ASSETS.items()},
      "article":q,"EBI_SDRF":g,"baseline_RECIST_positive_negative":recist,
      "Braun_CheckMate009_lineage":trial_lineage(p),
      "published_AUC_and_Mann_Whitney_alignment":{
       "AUC_compatible_integer_U_no_ties":sorted(old_us),
       "two_sided_exact_null_P_from_each_published_AUC_compatible_U":{
          u:p_exact[u] for u in sorted(old_us)},
       "max_continuity_corrected_normal_two_sided_P_even_if_tied_variance_reduced":
          bound_under_tied_normal,
       "high_direction_integer_U_rounding_to_p_0_03_no_ties":
          [i for i in range((m*n+1)//2,m*n+1) if rounds(F(str(p_exact[i])),2,q["Fig5B_Mann_Whitney_P"])],
      },
      "positive_control_mosaic_from_rounded_sensitivity_specificity":{
          "tp_fn_fp_tn":matrices[0],"Pearson":pearson(matrices[0])},
      "conditional_rank_preserving_RECIST_correction":
          relabel_cases(tp,fn,fp,tn,base["joint"]["SD/20pctDec"],old_us),
    }

def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("--source-dir",type=Path)
    p=a.parse_args()
    with TemporaryDirectory() as temp:
        local=p.source_dir or Path(temp)
        keep_source(local,not p.source_dir)
        print(json.dumps(audit(local),ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__": main()
