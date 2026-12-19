#!/usr/bin/env python3
"""INSPECTOR: aggregate published data and reporting arithmetic only."""
import argparse, functools, hashlib, io, itertools, json, math, re, urllib.request, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
from fractions import Fraction
import fitz
import numpy as np
from scipy.special import betaincinv
from scipy.stats import chi2_contingency, fisher_exact
W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
ORG=("Breast","Colorectum","Esophagus","Liver","Lung","Ovary","Pancreas","Stomach")
DISPLAY=("Training","Validation","Independent validation")
CCGA=np.array([[160,524],[169,206],[85,100],[43,46],[302,404],[54,65],[113,135],[20,30]])
ESMO=np.array([104,113,105,96,133,92,92,115])
EXACT=re.compile(r"(\d+(?:\.\d+)?)%\s*\(\s*(\d+(?:\.\d+)?)%\s*[-–−]\s*(\d+(?:\.\d+)?)%\s*\)")
def fetch(d, source_dir):
    if source_dir: v=(source_dir/d["name"]).read_bytes()
    else:
        q=urllib.request.Request(d["url"],headers={"User-Agent":"Mozilla/5.0"})
        with urllib.request.urlopen(q,timeout=40) as z:v=z.read()
    h=hashlib.sha256(v).hexdigest()
    assert h==d["sha256"] and len(v)==d["bytes"],(d["id"],len(v),h)
    return v

def tables(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:s=ET.fromstring(z.read("word/document.xml"))
    body=next(x for x in s.iter(W+"body"))
    def text(x):
        return " ".join("".join(i.text or "" for i in para.iter(W+"t")) for para in x.iter(W+"p")).strip()
    out={}
    recent=None
    for el in body:
        if el.tag==W+"p":
            match=re.search(r"\bSupplementary Table S(\d+)\.",text(el))
            if match: recent=int(match[1])
        if el.tag==W+"tbl":
            assert recent not in out
            out[recent]=[[text(cell) for cell in row.findall(W+"tc")] for row in el.findall(W+"tr")]
    assert set(range(1,17)).issubset(out)
    return out

def proportions(data,t):
    o={}
    phase=None
    for r in data[t][2:]:
        if r[0]: phase=r[0]
        if phase not in DISPLAY or r[1] not in ("All",)+ORG: continue
        o[phase,r[1]]=[EXACT.search(v).groups() if EXACT.search(v) else None for v in r[2:]]
    return o

def perc(k,n): return 100*k/n
def display_match(x,z,guard=1e-9):
    return abs(x-float(z)) <= .5/10**(len(z.partition(".")[2]))+guard
def hits(value,n):
    p=Fraction(value); half=Fraction(1,2*(10**len(value.partition(".")[2])))
    a=max(0,math.ceil(n*(p-half)/100))
    b=min(n,math.floor(n*(p+half)/100))
    return list(range(a,b+1))
@functools.lru_cache(maxsize=None)
def cp(k,n):
    return (100*float(betaincinv(k,n-k+1,.025)) if k else 0.,
            100*float(betaincinv(k+1,n-k,.975)) if k<n else 100.)
def inv(trip,maxn=560):
    if trip is None:return []
    p,l,h=trip
    out=[]
    for n in range(1,maxn+1):
        for k in hits(p,n):
            a,b=cp(k,n)
            if display_match(a,l) and display_match(b,h):out.append([k,n])
    return out
def one(value,n):
    if value is None:return None
    cand=hits(value[0],n)
    return cand[0] if len(cand)==1 else None
def eqsx(dat):
    s3=np.array([[int(x) for x in row[1:]] for row in dat[3][2:]],dtype=int).reshape(8,3,4)
    assert tuple(row[0] for row in dat[3][2:])==ORG
    s5=proportions(dat,5); s7=proportions(dat,7); s8=proportions(dat,8)
    det=np.zeros_like(s3); cs1=np.zeros_like(s3); cs2=np.zeros_like(s3)
    disagreements=[]; printed_number_stats={}
    for ti,key,matrix,base in [(5,s5,det,s3),(7,s7,cs1,det),(8,s8,cs2,det)]:
        ok=0; mismatch=[]
        for j,p in enumerate(DISPLAY):
            for i,b in enumerate(ORG):
                row=key[p,b]
                for v in range(4):
                    n=int(base[i,j,v]); q=row[1+v]
                    k=one(q,n)
                    if k is None:
                        mismatch.append([p,b,v+1,n,q,inv(q,maxn=200)])
                        matrix[i,j,v]=-1
                    else:
                        matrix[i,j,v]=k;ok+=1
                        l,h=cp(k,n)
                        if not (display_match(l,q[1]) and display_match(h,q[2])):
                            disagreements.append([ti,p,b,v+1,"CI",[k,n],list(q),[l,h]])
        printed_number_stats[str(ti)]={"integer_matches":ok,"rate_mismatches":mismatch}
    return s3,det,cs1,cs2,printed_number_stats,disagreements

def exact_rc(k,n):
    # Probability-order (Fisher-Freeman-Halton), same margins.
    total=sum(k); obs=math.prod(math.comb(a,b) for a,b in zip(n,k)); all_prob=0
    for a in itertools.product(*(range(j+1) for j in n[:-1])):
        last=total-sum(a)
        if not 0<=last<=n[-1]:continue
        mass=math.prod(math.comb(j,x) for j,x in zip(n,(*a,last)))
        if mass<=obs: all_prob+=mass
    P=all_prob/math.comb(sum(n),total)
    Q=chi2_contingency([k,[z-a for z,a in zip(n,k)]],correction=False).pvalue
    return {"counts_k_and_n":[list(k),list(n)],"fisher_probability_order":P,"pearson":float(Q)}

def lung(d):
    a=d[11];b=d[15]
    val=[[[10,10,12],[16,11,13]],[[12,5,16],[25,5,16]]]
    cso=[[[12,7,8],[12,10,10]],[[15,9,4],[16,12,5]]]
    rows={}
    for j,key in enumerate(DISPLAY[1:]):
        aa=[EXACT.search(s).groups() for s in a[j+2][1:4]]
        bb=[EXACT.search(s).groups() for s in b[j+2][2:5]]
        aa_inv=[inv(t,maxn=48) for t in aa]
        bb_inv=[inv(t,maxn=48) for t in bb]
        assert all(v==[list(pair)] for v,pair in zip(aa_inv,zip(*val[j]))),(aa_inv,val[j])
        assert all(v==[list(pair)] for v,pair in zip(bb_inv,zip(*cso[j]))),(bb_inv,cso[j])
        r=exact_rc(*val[j]); s=exact_rc(*cso[j])
        r["published_p"]=float(a[j+2][-1]);s["published_p"]=float(b[j+2][-1])
        k0,n0=val[j]
        rr_k,rr_n=[(1,2),(2,2)][j]
        r["one_extra_other_subtype_stratum_sensitivity_only"]=exact_rc(k0+[rr_k],n0+[rr_n])
        r["pairwise_two_sided_fisher"]={
          keys[0]+" vs "+keys[1]:float(fisher_exact([[val[j][0][i],val[j][1][i]-val[j][0][i]],
                                                   [val[j][0][k],val[j][1][k]-val[j][0][k]]]).pvalue)
          for i,k in [(0,1),(0,2),(1,2)] for keys in [(["LUAD","LUSC","SCLC"][i],["LUAD","LUSC","SCLC"][k])]}
        rows[key]={"s11_sensitivity":r,"s15_localization_same_test_control":s}
    return rows

def hist(m):
    old=np.array([850,803]); new=np.array([805,847])
    oo=[hits("70.3",538),hits("72.8",312)]
    nn=[hits("83.2",531),hits("81.8",274)]
    assert all(len(i)==1 for i in oo+nn)
    n1=m.sum(axis=2)
    pop=n1[:,0]+n1[:,1]
    assert sum(pop)==805 and sum(ESMO)==850
    lo=int(np.minimum(ESMO,pop).sum())+int(min(old[1],new[1]))
    d=float(sum(i[0] for i in nn)/805-sum(i[0] for i in oo)/850)
    tv=float(np.abs(ESMO/850-pop/805).sum()*.5)
    return {"ESMO_2024_cancer_count_by_organ":ESMO.tolist(),
            "journal_2025_cancer_count_by_organ":pop.tolist(),
            "cancer_positive_numerators": {"ESMO_2024":oo,"journal_2025":nn},
            "same_label_roster_overlap_upper_bound":lo,
            "old_cannot_be_carried_at_least_out":1653-lo,"later_cannot_match_old_at_least_in":1652-lo,
            "observed_pooled_sensitivity_difference":d,
            "organ_case_mix_only_max_abs_shift_if_organ_specific_sensitivities_stable":tv,
            "difference_exceeding_organ_mix_bound":d-tv}

def stage_compare(s3,x,y):
    n=s3.sum(axis=0); m=x.sum(axis=0); z=y.sum(axis=0)
    ccga=CCGA.sum(axis=0)
    assert ccga.tolist()==[946,1510]
    own_n=s3[:,2].sum(axis=1); own_k=x[:,2].sum(axis=1)
    our_rate=own_k/own_n
    other_rate=CCGA[:,0]/CCGA[:,1]
    std={label:{"inspector":float(np.average(our_rate,weights=w)),
                "CCGA3":float(np.average(other_rate,weights=w))}
         for label,w in (("INSPECTOR_independent_cancer_mix",own_n),
                         ("CCGA3_8_organ_mix",CCGA[:,1]),
                         ("equal_organ_weights",np.ones(8)))}
    return {"stage_totals":n.tolist(),"stage_detection_counts":m.tolist(),"stage_detect_and_CSO1_counts":z.tolist(),
            "detected_stage_I_percent_by_split":(m[:,0]/m.sum(axis=1)*100).tolist(),
            "detected_stage_I_percent_pooled_across_all_3_splits":100*int(m[:,0].sum())/int(m.sum()),
            "independent_stage_CSO_conditional_pct":(z[-1]/m[-1]*100).tolist(),
            "independent_stage_CSO_detect_and_correct_pct":(z[-1]/n[-1]*100).tolist(),
            "independent_patient_detect_and_CSO1_pct":100*int(z[-1].sum())/int(n[-1].sum()),
            "reported_switch_stage_I_claim_pct":[19.8,7.1],
            "published_klein_table2_stage_I_detected_all_detected":[143,1453],
            "published_klein_table2_stage_I_share_all_detected_percent":100*143/1453,
            "published_klein_eight_organs":[int(i) for i in ccga],
            "descriptive_organ_standardization":std,
            "published_klein_eight_organs_pct":100*int(ccga[0])/int(ccga[1])}

def extra_age_and_sex(tables0,x,y):
    res={}
    for ti in (9,10,13,14):
        rr={}
        for (p,org),lab in proportions(tables0,ti).items():
            if p not in DISPLAY[1:]:continue
            # Compare positives reported in S5/S7 with values inferred cleanly from CI.
            j=DISPLAY.index(p)
            K=int((x[:,j] if org=="All" else x[ORG.index(org),j]).sum())
            C=int((y[:,j] if org=="All" else y[ORG.index(org),j]).sum())
            v=[inv(v,maxn=310) for v in lab]
            rr[p+'_'+org]={"recovered_pairs":v,"expected_detector_positive_n":K,"expected_CSO1_correct_n":C}
        res[str(ti)]=rr
    return res

def check_source_pdfs(raw):
    # Published body assertions anchor numerical comparison to two original texts.
    res={}
    for k, terms in [
       ("ins_pdf",["19.8%","7.1%","1,071","0.004","81.9%"]),
       ("ccga",["(160/524)","(169/206)","(85/100)","(43/46)","(302/404)","(54/65)","(113/135)","(20/30)","849 143","2823 1453"])]:
        with fitz.open(stream=raw[k],filetype="pdf") as d:
            full=" ".join(' '.join(p.get_text().split()) for p in d)
        findings={t:t in full for t in terms}
        assert all(findings.values()),(k,findings)
        res[k]=findings
    return res

def main():
    p=argparse.ArgumentParser();p.add_argument("--source-dir",type=Path);a=p.parse_args()
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf8"))
    import concurrent.futures
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        r=dict(ex.map(lambda t:(t["id"],fetch(t,a.source_dir)),manifest["files"]))
    tbl=tables(r["ins_supp"])
    c,x,y,z,chk,ci=eqsx(tbl)
    out={"publish_source_checks":check_source_pdfs(r),
         "supplementary_tables_S3_S5_S7_S8": {"organs":ORG,"S3_denominators":c.tolist(),"S5_detections":x.tolist(),
                    "S7_CSO1":y.tolist(),"S8_CSO2":z.tolist(),"table_support":chk,"CI_mismatches":ci},
         "S11_S15_lung":lung(tbl),
         "three_splits_and_stage":stage_compare(c,x,y),
         "conference_to_journal":hist(c),
         "supplementary_age_sex_inverse_summary":extra_age_and_sex(tbl,x,y)}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=="__main__":main()
