#!/usr/bin/env python3
"""Public aggregate audit of DOI 10.1097/CM9.0000000000002625."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, ROUND_HALF_UP
import hashlib
import io
import json
import math
from pathlib import Path
import re
from urllib.request import urlopen
import xml.etree.ElementTree as ET

import fitz
import numpy as np
from PIL import Image
from scipy import stats, optimize

HERE=Path(__file__).resolve().parent
MAIN="PMC10150865.1.xml"
SUPP="cm9-136-863-s001.pdf"
A2021="PMC8260637.1.xml"
A2019="PMC6319003.1.xml"
PAIRS=[("fusion","cca"),("fusion","clinical"),("fusion","CT_CTC"),("fusion","CT_ctDNA"),("CT_CTC","CT_ctDNA"),("cca","clinical")]
MODELS=["clinical","cca","CT_CTC","CT_ctDNA","fusion"]


def sha(b): return hashlib.sha256(b).hexdigest()


def src(n,dir):
    m=json.loads((HERE/"sources.json").read_text())["inputs"][n]
    b=(dir/n).read_bytes() if dir else urlopen(m["url"],timeout=30).read()
    if sha(b)!=m["sha256"]: raise ValueError("input version differs: "+n)
    return b


def clean(s):return re.sub(r"\s+"," ",s.replace("\uf03c","<")).strip()


def bounds(s):
    s=str(s)
    if s.startswith("<"): return (0.,float(s[1:]))
    num=D(s);h=D(5).scaleb(num.as_tuple().exponent-1)
    return float(num-h),float(num+h)


def words(page):
    return sorted([(x,y,t.replace("\uf03c","<")) for x,y,_,_,t,*_ in page.get_text("words")],key=lambda w:(round(w[1]),w[0]))


def extract(ws,lo,hi,pattern, ymin=0,ymax=900):
    return [t for x,y,t in ws if lo<=x<hi and ymin<=y<ymax and re.fullmatch(pattern,t)]


def compare_tables(d):
    w=words(d[10])+words(d[11])
    n=extract(w,167,201,r"0\.\d{3}")
    assert len(n)==10
    p4={name:dict(zip(["PFS","OS"],n[2*i:2*i+2])) for i,name in enumerate(MODELS)}
    w=words(d[12])
    v=[extract(w,x0,x1,r"<?0\.\d{3,5}",150,358) for x0,x1 in
        [(247,275),(294,330),(347,380),(397,430),(449,473),(492,522)]]
    assert all(len(b)==6 for b in v)
    p5={k:{} for k in MODELS}; cmp=[]
    for i,(a,b) in enumerate(PAIRS):
        for j,y in [(0,"PFS"),(3,"OS")]:
            if y in p5[a]: assert p5[a][y]==v[j][i]
            if y in p5[b]: assert p5[b][y]==v[j+1][i]
            p5[a][y],p5[b][y]=v[j][i],v[j+1][i]
            cmp.append({"endpoint":y,"models":[a,b],"C_index_and_P_as_in_S5":[v[j][i],v[j+1][i],v[j+2][i]],
                        "delta_S5":round(float(v[j][i])-float(v[j+1][i]),5),
                        "delta_S4":round(float(p4[a][y])-float(p4[b][y]),5)})
    o=[]
    for m in MODELS:
        for ep in ("PFS","OS"):
            a,b=p4[m][ep],p5[m][ep]
            a1,a2=bounds(a);b1,b2=bounds(b)
            o.append({"model":m,"endpoint":ep,"S4":a,"S5":b,
                      "same_value_printed":D(a)==D(b),"gap_beyond_rounding":round(max(0,max(a1,b1)-min(a2,b2)),7)})
    return {"entries":o,"S5_comparisons":cmp,
            "entries_with_different_printed_values":sum(not r["same_value_printed"] for r in o),
            "entries_with_disjoint_rounding_intervals":sum(r["gap_beyond_rounding"]>0 for r in o)}


def test_values(d):
    w=words(d[13]);val=r"\d\.\d{3}";ci=r"\(\d\.\d+[–-]\d\.\d+\)";pv=r"<?0\.\d{4}"
    col=[extract(w,a,b,m,153,438) for a,b,m in [(255,276,val),(277,348,ci),(347,383,pv),
                                           (414,448,val),(398,458,ci),(468,510,pv)]]
    assert all(len(a)==6 for a in col)
    ans={ep:[{"a":a,"b":b,"F":col[j][i],"lower":re.split("[–-]",col[j+1][i][1:-1])[0],
              "upper":re.split("[–-]",col[j+1][i][1:-1])[1],"p":col[j+2][i]} for i,(a,b) in enumerate(PAIRS)]
         for ep,j in [("PFS",0),("OS",3)]}
    return ans


def rounding_fingerprint(rr):
    # Scan both degrees of freedom in a range wider than either possible training
    # or validation cohort. One F value must satisfy its own displayed F, CI and p.
    d1,d2=np.meshgrid(np.arange(2,141),np.arange(2,141),indexing="ij")
    qlo=stats.f.ppf(.025,d1,d2);qhi=stats.f.ppf(.975,d1,d2)
    t=[(ep,r) for ep,rows in rr.items() for r in rows]
    joint=np.ones(d1.shape,dtype=bool)
    out={}
    for ep,r in t:
        f0,f1=bounds(r["F"]); l0,l1=bounds(r["lower"]);u0,u1=bounds(r["upper"]); p0,p1=bounds(r["p"])
        # Invert bilateral F tail exactly; the p-value condition can create either
        # a lower-half or an upper-half interval, separately checked for overlap.
        lo=np.maximum(f0,np.maximum(l0*qhi,u0*qlo))
        hi=np.minimum(f1,np.minimum(l1*qhi,u1*qlo))
        low_branch=(np.maximum(lo,stats.f.ppf(p0/2,d1,d2))<=np.minimum(hi,stats.f.ppf(p1/2,d1,d2)))
        high_branch=(np.maximum(lo,stats.f.isf(p1/2,d1,d2))<=np.minimum(hi,stats.f.isf(p0/2,d1,d2)))
        valid=low_branch|high_branch
        joint&=valid
        d=69;ff=float(r["F"]);lo1=np.maximum(lo,stats.f.isf(p1/2,d1,d2));hi1=np.minimum(hi,stats.f.isf(p0/2,d1,d2))
        dd=67
        mid=(lo1[dd,dd]+hi1[dd,dd])/2 if ff>=1 and np.isfinite(lo1[dd,dd]+hi1[dd,dd]) else None
        out.setdefault(ep,[]).append({**r,"ordinary_variance_F_valid_at_69_69":bool(valid[dd,dd]),
              "df_pairs_fitting_this_row_in_2_to_140":int(valid.sum()),
              "p_at_reported_F_and_69_69":float(2*min(stats.f.cdf(ff,d,d),stats.f.sf(ff,d,d))),
              "CI_at_reported_F_and_69_69":[float(ff/stats.f.ppf(.975,d,d)),float(ff/stats.f.ppf(.025,d,d))]})
    poss=np.column_stack((d1[joint],d2[joint])).tolist()
    trans={}
    for ep,rows in rr.items():
        G=np.zeros((6,5))
        for i,row in enumerate(rows):
            G[i,MODELS.index(row["a"])]=1
            G[i,MODELS.index(row["b"])]=-1
        bb=np.asarray([bounds(r["F"]) for r in rows])
        stacked=np.vstack((G,-G))
        rhs=np.concatenate((np.log(bb[:,1]),-np.log(bb[:,0])))
        opt=optimize.linprog(np.zeros(5),A_ub=stacked,b_ub=rhs,bounds=[(None,None)]*4+[(0,0)],method="highs")
        trans[ep]={"variance_ratio_cycle_compatibility":bool(opt.success)}
    x=np.linspace(-.1,.1,70)
    y=x/np.sqrt(2.102)
    return {"printed_F_CI_and_p":out,"joint_df_pairs_in_2_to_140_per_group":poss,"ratio_closure":trans,
            "control_equal_means_synthetic":{"n_per_series":len(x),"both_means":[float(np.mean(x+.7)),float(np.mean(y+.7))],
                 "variance_ratio":float(np.var(x,ddof=1)/np.var(y,ddof=1)),
                 "two_sided_variance_test_p":float(2*stats.f.sf(2.102,69,69))},
            "leave_one_out_with_70_people":{"unique_observations_in_each_test_fold":1,"within_fold_candidate_pairs":0,
                                              "training_fold_n":69,"common_training_people_between_distinct_folds":68,
                                              "pooled_heldout_candidate_pairs_before_survival_restriction":math.comb(70,2)}}


def qc(d):
    nums=[]
    for page in range(6,9):
        ws=words(d[page])
        for x,y,t in ws:
            if 85<=x<110 and re.fullmatch(r"\d{9}",t):
                row=[j for xx,yy,j in ws if xx>125 and abs(yy-y)<1 and re.fullmatch(r"\d+(?:\.\d+)?",j)]
                assert len(row)==5
                nums.append((page+1,t,list(map(D,row))))
    assert len(nums)==70 and len({s for p,s,r in nums})==70
    a=[r for _,_,r in nums]
    F=Counter()
    for j in range(1,201):
        F[j]=sum(abs(z[2]-j*z[1])<=D(j)/2 for z in a)
    fits=lambda B,M: abs(B-80*M)<=40
    z=[(p,r) for p,k,r in nums if fits(r[2],r[1])]
    res=[r[2]-80*r[1] for p,r in z]
    permutations=[]
    for offset in range(1,len(a)):
        permutations.append(sum(fits(r[2],a[(i+offset)%len(a)][1]) for i,r in enumerate(a)))
    nonint=[r for r in a if any(a!=a.to_integral_value() for a in r[:2])]
    return {"n_QC_rows":len(nums),"unique_authors_sample_codes_count":len({s for p,s,r in nums}),
            "nonintegral_readcount_cells":sum(v!=v.to_integral_value() for row in a for v in row[:2]),
            "fields_with_noninteger_read_count_by_name":["total reads","uniquely mapped reads"],
            "same_row_has_both_read_counts_nonintegral":sum(all(v!=v.to_integral_value() for v in rr[:2]) for rr in nonint),
            "mapped_reads_exceed_passing_reads_if_same_units":sum(rr[1]>rr[0] for rr in a),
            "ratio_range_for_those_violations":list(map(float,[min(rr[1]/rr[0] for rr in a if rr[1]>rr[0]),max(rr[1]/rr[0] for rr in a if rr[1]>rr[0])])),
            "integer_multiplier_scan_in_bases_per_read_1_to_200_hits_at_least_once":{str(k):v for k,v in F.items() if v},
            "matches_80_to_half_read":len(z),"matches_80_by_pdf_page":dict(sorted(Counter(p for p,_ in z).items())),
            "matches_80_exact_nearest_integer_mapped_read":sum((r[2]/80).quantize(D(1),rounding=ROUND_HALF_UP)==r[1] for r in a),
            "signed_residual_counts_bases_minus_80_times_mapped":{"negative":sum(e<0 for e in res),"zero":sum(e==0 for e in res),"positive":sum(e>0 for e in res)},
            "largest_80_residual_range":[float(min(res)),float(max(res))],
            "max_hits_over_69_nonzero_cyclic_row_shifts":max(permutations),
            "total_effective_bases_min_max":list(map(int,[min(r[2] for r in a),max(r[2] for r in a)])),
            "fraction_target_covered_at_10x_percent_range":list(map(float,[min(r[4] for r in a),max(r[4] for r in a)])),
            "n_incompatible_with_full_genome_3e9_if_using_reported_effective_bases_and_10x_coverage":sum(r[2]<r[4]*D(300_000_000) for r in a)}


def figures(d):
    fig6=d.extract_image(161)["image"]
    fig7=d.extract_image(166)["image"]
    assert [k[0] for k in d[19].get_images()]==[161] and [k[0] for k in d[21].get_images()]==[166]
    title5=clean(d[4].get_text())
    cap=clean(d[21].get_text()+" "+d[22].get_text())
    assert re.search(r"Adjuvant chemotherapy No 22 .* Yes 48",title5)
    assert "Adjuvant chemotherapy (upper: yes, n = 22; lower: no, n = 48)" in cap
    x=Image.open(io.BytesIO(fig7))
    assert x.size==(4083,5830)
    # These are manually read public IMAGE aggregates, not a recovery of
    # participant rows. The original image hashes locate the unmodified raster.
    rows=[{"caption_slot":"upper","caption_status":"yes","S1_and_S6_label":"no","image_PFS_at_risk_zero_LS_HS":[12,10],
            "image_OS_at_risk_zero_LS_HS":[10,12],"PFS_HR_in_both_image_panels":"5.278","OS_HR_in_both_image_panels":"8.593"},
          {"caption_slot":"lower","caption_status":"no","S1_and_S6_label":"yes","image_PFS_at_risk_zero_LS_HS":[16,32],
            "image_OS_at_risk_zero_LS_HS":[15,33],"PFS_HR_in_both_image_panels":"3.109","OS_HR_in_both_image_panels":"5.105"}]
    return {"S6_xref":161,"S6_image_sha256":sha(fig6),"S7_xref":166,"S7_image_sha256":sha(fig7),
            "S7D_at_risk_and_HR_transcription":rows,
            "sum_PFS_LS_HS_at_zero":list(map(sum,zip(*[r["image_PFS_at_risk_zero_LS_HS"] for r in rows]))),
            "sum_OS_LS_HS_at_zero":list(map(sum,zip(*[r["image_OS_at_risk_zero_LS_HS"] for r in rows]))),
            "Figure_S3B_fusion_control_at_zero_PFS_LS_HS":[28,42],"Figure_S3B_fusion_control_at_zero_OS_LS_HS":[25,45]}


def formula_and_same_trial(b):
    root=ET.fromstring(b[MAIN])
    m=root.find(".//disp-formula")
    s=clean("".join(m.itertext()))
    assert "corr" in s
    # The fraction denominator in the archive's MathML is a product of
    # projected variances and has no msqrt below it.
    fract=next(v for v in m.iter() if v.tag.endswith("}mfrac"))
    denom=list(fract)[1]
    assert all(not z.tag.endswith("}msqrt") for z in denom.iter())
    assert "".join(denom.itertext()).count("var")==2
    # Same scalar variable (nonzero) in both columns: true correlation +1.
    ex=[]
    for scale in [.25,.5,1.,2.,4.]:
        v=scale*scale
        ex.append({"common_scale_of_unit_sd_data":scale,"printed_formula":1/v,"Pearson":1.})
    endpoints=[]
    for f,expect in [(A2021,125),(A2019,108)]:
        z=ET.fromstring(b[f]); tx=clean(" ".join("".join(p.itertext()) for p in z.findall(".//body//p")+z.findall(".//abstract//p")))
        assert "NCT01917279" in tx and str(expect) in tx and "CAMELLIA" in tx
        endpoints.append({"name":f,"same_registered_parent":"NCT01917279","published_patients":expect})
    return {"CCA_as_printed_examples":ex,"both_unit_variances_compatibility_control":1.,"same_trial_source_substudies":endpoints}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path);p.add_argument("--out",type=Path)
    args=p.parse_args()
    names=[MAIN,SUPP,A2021,A2019]
    with ThreadPoolExecutor(max_workers=4) as pool:
        b=dict(zip(names,pool.map(lambda n:src(n,args.source_dir),names)))
    with fitz.open(stream=b[SUPP],filetype="pdf") as d:
        out={"cindex_S4_and_S5":compare_tables(d),"Fisher_variance_fingerprint_S6":rounding_fingerprint(test_values(d)),
             "S2_data_counting":qc(d),"subgroup_figures":figures(d),"publication_relationships":formula_and_same_trial(b)}
    txt=json.dumps(out,ensure_ascii=False,indent=2)+"\n"
    if args.out: args.out.write_text(txt,encoding="utf-8")
    else: print(txt,end="")

if __name__=="__main__":main()
