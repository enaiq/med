#!/usr/bin/env python3
import argparse, bisect, collections, concurrent.futures, decimal, hashlib, json, math, re, urllib.request
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path

import fitz
import numpy as np
SHA='41e6803cfbf3b722d2bb2708e165eb142085573a31a265bb0844b624fa7511fd'
# Reference positions, verified against page 25 axes.
KEYS=['centiloid','braak','temporal','ad_score']
AXES=[[651,855,1044,1234],[2006,2216,2407,2609]]
X_DIV=[[157.6,247.5,344.3,441.2],[157.2,251.5,345.7,443.1]]
CUTS=[[.749,1.76,1.69,1.62],[2.20,2.21,3.19,2.20]]
S9=[[40,0,3,45],[35,5,3,45],[37,3,7,41],[40,0,2,35]]
def rowcolor(rgb):
    if rgb[0]<.10 and .4<rgb[1]<.6 and rgb[2]>.95: return 'AD'
    if .6<rgb[0]<.8 and rgb[1]<.4 and .8<rgb[2]<.95: return 'CN'
    return None
def get_drawn(raw):
    assert hashlib.sha256(raw).hexdigest()==SHA
    doc=fitz.open(stream=raw,filetype='pdf')
    p=doc[24]
    allp=p.get_drawings(extended=True)
    index={d['seqno']:d for d in allp if 'seqno' in d}
    marker=collections.defaultdict(list)
    active={}
    for d in allp:
        l=d['level']
        for j in [k for k in active if k>=l]: active.pop(j)
        if d['type']=='clip':
            r=d['scissor']; active[l]=r
            continue
        if d['type']!='f' or not d.get('fill') or len(d['items'])!=4:continue
        if any(it[0]!='c' for it in d['items']):continue
        col=rowcolor(d['fill'])
        if not col:continue
        c=d['rect']; x,y=(c.x0+c.x1)/2,(c.y0+c.y1)/2
        if l-1 not in active:continue
        cr=active[l-1]
        if not (90<cr.width<105 and 100<cr.height<128 and fitz.Point(x,y) in cr):continue
        # Full figure clip positions, final published positions only.
        row=int(cr.y0>255)
        colidx=bisect.bisect_right([175.,255.,350.],cr.x0)
        line=index[AXES[row][colidx]]
        axis=line['rect']; assert line['items'][0][0]=='l' and axis.width<.05 and axis.height>75
        mag=8 if row==0 else 10
        val=(axis.y1-y)/axis.height*mag
        status='positive' if x>X_DIV[row][colidx] else 'negative'
        marker[(row,colidx)].append((status,col,val,d['seqno']))
    return marker
def auc(diff, tol):
    gt=int(np.count_nonzero(diff>tol))
    lt=int(np.count_nonzero(diff<-tol))
    tie=diff.size-gt-lt
    return {"gt":gt,"lt":lt,"tie":tie,"value":(gt+.5*tie)/diff.size,
            "lower_if_within_tolerance_rankings_can_change": gt/diff.size,
            "upper_if_within_tolerance_rankings_can_change": (gt+tie)/diff.size}
def diagnostics(m):
    result={}
    for (row,c),arr in sorted(m.items()):
        cut=CUTS[row][c]
        vals={s:np.array([x[2] for x in arr if x[0]==s]) for s in ('negative','positive')}
        a=vals['negative']; z=vals['positive']
        diff=z[:,None]-a[None,:]
        label_counts=[sum(x[:2]==(s,g) for x in arr) for s,g in [('negative','CN'),('positive','CN'),('negative','AD'),('positive','AD')]]
        assert len(arr)==len({x[3] for x in arr})
        tp=int(np.sum(z>=cut));tn=int(np.sum(a<cut))
        result[('mid' if row==0 else 'N')+'_'+KEYS[c]]={'figure_counts_CN_negative_positive_AD_negative_positive':label_counts,'S9_counts':S9[c],
          'figure_counts_negative_positive':[len(a),len(z)],'S10_assay_cutoff':cut,'at_S10_assay_cutoff_TP_TN':[tp,tn],
          'figure_based_sens_spec_pct':[100*tp/len(z),100*tn/len(a)],
          'at_cutoff_positive_gaps_min_abs':float(np.min(np.abs(z-cut))),'at_cutoff_negative_gap_min_abs':float(np.min(np.abs(a-cut))),
          'at_cutoff_negative_and_positive_counts_sensitivity_to_0.01_in_order_TP_TN':[[int(np.sum(z>=cut+k)),int(np.sum(a<cut+k))] for k in (-.01,0,.01)],
          'AUC_ties_by_tolerance':{str(tol):auc(diff,tol) for tol in (0,.0001,.001,.01)},
          }
    return result

# Table S10: (sensitivity %, specificity %, blood cutoff pg/ml, AUC).
PERF={
  "mid":[("95.4","60.5","0.749","0.845"),("62.8","92.5","1.76","0.859"),
         ("71.8","88.6","1.69","0.855"),("70.5","88.1","1.62","0.870")],
  "N":[("91.1","76.7","2.20","0.890"),("91.2","76.3","2.21","0.903"),
       ("77.3","95.5","3.19","0.910"),("91.4","78.6","2.20","0.912")]}

def hit(n, percent):
    r=Fraction(decimal.Decimal(percent)); e=Fraction(1,20)
    return list(range(max(0,math.ceil(n*(r-e)/100)),
                      min(n,math.floor(n*(r+e)/100))+1))

def minimum(percent):
    for j in range(1,300):
        vals=hit(j,percent)
        if vals:return [j,vals[0]]
    raise ValueError(percent)

def tab_audit():
    res={}
    for j,key in enumerate(KEYS):
        cm,cp,am,ap=S9[j]
        k,l=cp+ap,cm+am
        for assay, rows in PERF.items():
            se,sp,cut,area=rows[j]
            fi,si=minimum(se),minimum(sp)
            res[f"{assay}_{key}"]={
                "s9_positive_negative":[k,l],
                "printed_s10_sensitivity_specificity_concentration_auc":[se,sp,cut,area],
                "feasible_TP_TN_at_S9_denominators":[hit(k,se),hit(l,sp)],
                "positive_denominators_at_fixed_total_ignoring_prevalence":[
                    n for n in range(1,k+l) if hit(n,se) and hit(k+l-n,sp)],
                "can_be_same_reference_subset":[
                    any(hit(n,se) for n in range(1,k+1)),any(hit(n,sp) for n in range(1,l+1))],
                "min_positive_n_and_exact_TP":fi,
                "min_negative_n_and_exact_TN":si,
                "min_sum":fi[0]+si[0],
            }
    return res

def get_source(rec,source_dir):
    if source_dir:
        raw=(source_dir / rec["name"]).read_bytes()
    else:
        req=urllib.request.Request(rec["url"],headers={"User-Agent":"Mozilla/5.0"})
        with urllib.request.urlopen(req,timeout=45) as r:raw=r.read()
    actual=hashlib.sha256(raw).hexdigest()
    if actual!=rec["sha256"] or len(raw)!=rec["bytes"]:
        raise SystemExit(f"{rec['id']} source changed: bytes {len(raw)} sha256 {actual}")
    return (rec["id"],raw)

def lint_primary_sources(raw):
    def doc(x):return fitz.open(stream=raw[x],filetype="pdf")
    def ptxt(p):return " ".join(p.get_text().replace("\x02"," ").split())
    with doc("esm1") as d:
        p1,p10,p11=(ptxt(d[i]) for i in (1,10,11))
        s1check={"ad_tau_cn_0.1986":bool(re.search(r"AD tau score\s*\(<\s*0\.1986\)",p1)),
                 "psp_tau_cn_0.3431":bool(re.search(r"PSP tau score\s*\(<\s*0\.3431\)",p1)),
                 "ad_tau_roi_0.1986":"0.1986" in p10 and "AD tau score" in p10,
                 "youden_statistics":"Youden index" in p11}
        if not all(s1check.values()):raise AssertionError(s1check)
    with doc("esm2") as d:
        a1,a2=(ptxt(d[i]) for i in (5,6))
        s9checks=[bool(re.search(r"\b"+r"\s+".join(map(str,y))+r"\b",a1)) for y in S9]
        assert all(s9checks),s9checks
        s10checks={k:[bool(re.search(r"\b"+r"\s+".join(map(re.escape,row))+r"\b",a2)) for row in vv]
                   for k,vv in PERF.items()}
        assert all(s10checks["mid"]+s10checks["N"]),s10checks
    root=ET.fromstring(raw["endo_xml"])
    match=[ " ".join("".join(x.itertext()).split()) for x in root.iter("p")
            if "0.1986" in "".join(x.itertext()) and "0.3431" in "".join(x.itertext())]
    assert len(match)==1,match
    s=match[0].replace("\u2010","-").replace("\u2011","-").replace("\u2013","-")
    assert re.search(r"0\.1986 for PSP\s*-\s*RS",s) and re.search(r"0\.3431 for AD discrimination",s),s
    return {"s1_threshold_text_verified":s1check,
            "s9_row_printed_counts_verified":s9checks,
            "s10_printed_number_locators_verified":s10checks,
            "endo_2022_results_test2_cutoff_PSP_RS_AD":[0.1986,0.3431],
            "tagai_2024_methods_cutoff_PSP_AD":[0.3431,0.1986]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path)
    args=p.parse_args()
    manifest=json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        sources=dict(ex.map(lambda d:get_source(d,args.source_dir),manifest["files"]))
    printed=lint_primary_sources(sources)
    out={"primary_source_text_checks":printed,
         "table_s9_s10_integer_checks":tab_audit(),
         "figure_s7_published_vector_checks":diagnostics(get_drawn(sources["esm1"]))}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":
    main()
