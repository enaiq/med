#!/usr/bin/env python3
"""Aggregate official MIRIAD challenge map and reconstruct public threshold/table checks."""
import csv, hashlib, io, json, math
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from statistics import variance
from urllib.request import Request, urlopen

MAP='https://www.ucl.ac.uk/brain-sciences/media/34475/download?inline='
# He et al. doi 10.3389/fnagi.2022.932125: Table 4 rows.
CUTS=[('0.409','100','9.09'),('0.464','100','4.55'),('0.501','97.73','4.55'),
      ('0.535','95.45','4.55'),('0.579','95.45','0'),('0.593','93.18','0')]
# Table 5: interaction term rounded to these values.
EST='0.00025'; SE='0.00003'; T='0.930'

def nearest_at_two_decimals(rate,N):
    p=Fraction(rate)
    q=[i for i in range(N+1) if abs(Fraction(100*i,N)-p)<=Fraction(1,200)]
    assert len(q)==1
    return q[0]

def introw(n,ad_n,cn_n,se,sp,pre_ad,pre_cn,acc):
    obs=[]
    for tp in range(ad_n+1):
        for tn in range(cn_n+1):
            fp,fn=cn_n-tn,ad_n-tp
            if not tp+fp or not tn+fn: continue
            vals=[Fraction(100*tp,ad_n),Fraction(100*tn,cn_n),Fraction(100*tp,tp+fp),Fraction(100*tn,tn+fn),Fraction(100*(tp+tn),n)]
            if all(abs(x-target)<=Fraction(1,2) for x,target in zip(vals,(se,sp,pre_ad,pre_cn,acc))):
                obs.append(dict(tp=tp,tn=tn,fp=fp,fn=fn,accuracy=float(Fraction(tp+tn,n))))
    return obs

def partition(ks):
    # Number of scan-balanced allocations with full subject grouping.
    way={(0,0):1}
    for k in ks:
        nw=defaultdict(int)
        for (a,b),c in way.items():
            for x,y in ((a,b),(a+k,b),(a,b+k)):
                if x<=71 and y<=71:nw[x,y]+=c
        way=nw
    denominator=math.comb(708,71)*math.comb(637,71)
    ok=way[71,71]
    return dict(subject_disjoint_assignment_count_to_566_71_71_scan_totals=ok,
                probability_log10_only_under_uniform_scan_randomization=math.log10(ok)-math.log10(denominator))

def check_miriad():
    with urlopen(Request(MAP,headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as f: raw=f.read()
    rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t'))
    d=defaultdict(lambda:defaultdict(list))
    for r in rows:
        g=r['group'].strip()
        d[g][r['subject']].append((int(r['timepoint']),int(r['scannumber'])))
    assert len(rows)==708 and sum(len(x) for x in d.values())==69
    H={};pair_vec=[]
    for g,mp in d.items():
        times=[Counter(t for t,r in vv) for vv in mp.values()]
        pairs=[sum(v==2 for v in z.values()) for z in times]
        assert all(v<=2 for z in times for v in z.values())
        pair_vec+=pairs
        H[g]=dict(subjects=len(mp),scans=sum(map(len,mp.values())),
                  visits=sum(map(len,times)),back_to_back_pairs=sum(pairs),
                  scans_per_subject=dict(Counter(map(len,mp.values()))))
    ssorted=sorted(pair_vec,reverse=True)
    min_he=next(i for i in range(len(ssorted)+1) if sum(ssorted[:i])>=179)
    D=[len(v) for a in d.values() for v in a.values()]
    expected_train_test_shared=sum(1.-math.comb(142,k)/math.comb(708,k)-math.comb(637,k)/math.comb(708,k)
                            +math.comb(71,k)/math.comb(708,k) for k in D)
    return dict(source_sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),groups=H,
                totals=dict(scans=len(rows),subjects=len(D),visits=sum(h['visits'] for h in H.values()),paired_scans_events=sum(pair_vec)),
                He_179_pairs_distinct_subjects_lower_bound_from_all_pair_counts=min_he,
                He_179_pairs_distinct_subjects_upper_bound_from_article_participants=66,
                uniform_scan_split_expected_shared_train_test_subjects=expected_train_test_shared,
                grouped_allocation=partition(D))

def main():
    rows=[(x,nearest_at_two_decimals(y,44),nearest_at_two_decimals(z,22)) for x,y,z in CUTS]
    assert [v[1:] for v in rows]==[(44,2),(44,1),(43,1),(42,1),(42,0),(41,0)]
    # One control is above exactly two cases; all other controls rank below every case.
    a=1-Fraction(2,44*22)
    vpos=[1.]*42+[21/22]*2
    vneg=[1.]*21+[42/44]
    se=math.sqrt(variance(vpos)/44+variance(vneg)/22)
    rad=1.959963984540054*se
    rr=Decimal('0.000005')
    rr3=Decimal('0.0005')
    b_lo,b_hi=Decimal(EST)-rr,Decimal(EST)+rr
    se_lo,se_hi=Decimal(SE)-rr,Decimal(SE)+rr
    t_lo,t_hi=Decimal(T)-rr3,Decimal(T)+rr3
    out={'MIRIAD_official':check_miriad(),
         'He_Table4':{'AD':44,'control':22,'counts_cut_TP_FP':rows,'auc_exact':str(a),
                      'auc_point':float(a),'DeLong_Wald_SE':se,'DeLong_Wald_CI_clipped':[max(0,float(a)-rad),min(1,float(a)+rad)]},
         'He_Table5_Group_times_Time':{'printed_beta':EST,'printed_SE':SE,'printed_t':T,'printed_P':'0.353',
                              't_interval_compatible_with_beta_SE':[float(b_lo/se_hi),float(b_hi/se_lo)],
                              'beta_interval_compatible_with_printed_t_and_SE':[float(t_lo*se_lo),float(t_hi*se_hi)]},
         'Jabli_table1_vs_section4_1':{
             'ADNI':{'table1_test':74,'section4_1_classes':[32,43],'compatible_confusion_using_reported_rounded_classification_report':introw(75,32,43,97,100,100,98,99)},
             'MIRIAD':{'table1_test':71,'section4_1_classes':[48,25],'compatible_confusion_using_reported_rounded_classification_report':introw(73,48,25,96,96,98,92,96)}}}
    print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':main()
