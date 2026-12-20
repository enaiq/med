#!/usr/bin/env python3
"""Replay only published aggregate material: no patient records or images."""
import argparse
import hashlib
import json
import math
import re
import subprocess
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from urllib.request import Request, urlopen
from lxml import etree as E
from scipy.stats import chi2_contingency, fisher_exact, norm


def text(e,sep=''):
    return ' '.join(sep.join(e.itertext()).split())


def node(path):
    return E.parse(str(path)).xpath('//*[local-name()="article"]')[0]


def elements(a,t):
    return a.xpath('.//*[local-name()=$tag]',tag=t)


def row(a):
    return [[text(c,' ') for c in x] for x in elements(a,'tr')]


def trows(a,ix):
    return row(a.xpath('.//*[@id=$ix]',ix=ix)[0])


def ptext(pdf,p=None):
    cmd=['pdftotext','-layout']
    if p is not None: cmd.extend(['-f',str(p),'-l',str(p)])
    return subprocess.check_output(cmd+[str(pdf),'-'],stderr=subprocess.DEVNULL).decode()


def astext(a):
    return [text(p) for p in elements(a,'p')]


def pct(x,n,d=4):
    return float((Decimal(x)*100/n).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP))


def rn(x,d=8):
    return round(float(x),d)


def lead(s):
    return int(re.match(r'[\d ]+',s)[0].replace(' ',''))


def published(s):
    z=re.search(r'(\d+\.\d+)\s+\((\d+\.\d+)\s*[-–]\s*(\d+\.\d+)\)',s)
    return list(map(float,z.groups()))


def wald(v,se):
    z=norm.ppf(.975)
    return [rn(v),rn(math.exp(math.log(v)-z*se)),rn(math.exp(math.log(v)+z*se))]


def tabstats(a,n,b,m):
    c=n-a;d=m-b
    odds=a*d/(b*c)
    pr=(a/n)/(b/m)
    rr=(a/(a+b))/(c/(c+d))
    rs={'odds':wald(odds,math.sqrt(sum(1/v for v in [a,b,c,d]))),
        'exposure_prevalence_ratio_conditioned_on_outcome':wald(pr,math.sqrt(1/a-1/n+1/b-1/m)),
        'outcome_risk_ratio_conditioned_on_exposure':wald(rr,math.sqrt(1/a-1/(a+b)+1/c-1/(c+d))),
        'Pearson_P':rn(chi2_contingency([[a,c],[b,d]],correction=False).pvalue),
        'Fisher_P':rn(fisher_exact([[a,c],[b,d]],alternative='two-sided').pvalue)}
    return rs


def shang(c):
    x=node(c/'yao.xml'); t=trows(x,'t4-tjg-36-1-15')
    assert all('Univariate OR' in t[0][j] for j in [3])
    n=int(re.search(r'n = (\d+)',t[0][1])[1])
    m=int(re.search(r'n = (\d+)',t[0][2])[1])
    assert n==51 and m==3854
    pdf_archive=ptext(c/'yao.pdf',6)
    pdf_current=ptext(c/'yao-updated.pdf',6)
    anchors=['1.37 (1.12-1.69)','1.92 (0.98-1.00)','2.57 (1.19-5.50)','1.12 (1.01-1.26)']
    for p in [pdf_archive,pdf_current]:
        assert all(z in p for z in anchors)
    assert 'contributed equally' in ptext(c/'yao-updated.pdf',1)
    rr=[p for p in astext(x) if 'Univariate analysis was performed using' in p][0]
    assert 'logistic regression' in rr and 'SPSS 26.0' in rr
    rr2=[p for p in astext(x) if 'As shown in Table 4' in p][0]
    assert bool(re.search(r'CRC family history \(OR: 1.37, 95% CI: 1.12-1.69',rr2))
    correction=' '.join(astext(node(c/'yao-err.xml')))
    assert 'funding' in correction and 'first three authors contributed equally' in correction
    out={}
    for item in t[1:]:
        name=item[0];a,b=map(lead,item[1:3])
        p=published(item[3]);calc=tabstats(a,n,b,m)
        calc.update({'exposed_in_endpoint_by_group':[a,b],
            'printed_estimate_CI':p,'printed_P':float(item[4]),
            'printed_CI_contains_point':p[1]<=p[0]<=p[2],
            'exposure_pr_point_matches_2_decimals':round(calc['exposure_prevalence_ratio_conditioned_on_outcome'][0],2)==p[0]})
        if item[5]:
            calc['adjusted_estimate_CI']=published(item[5])
            calc['adjusted_printed_P']=float(re.search(r'P = (\.[0-9]+)',item[5])[1])
        out[name]=calc
    aw=out['Obesity (BMI) (≥24)']['adjusted_estimate_CI']
    z=norm.ppf(.975); full=n+m
    cap=(math.log(aw[2]+.005)-math.log(aw[1]-.005))/(2*z)
    weakest=4/math.sqrt(full)
    strongest=2/math.sqrt(n*(1-n/full))
    observed=(math.log(aw[2])-math.log(aw[1]))/(2*z)
    assert cap<weakest<strongest
    exam=next(p for p in astext(x) if '72 287 colonoscopies' in p)
    assert '3905 cases' in exam
    t1=trows(x,'t1-tjg-36-1-15')
    cohorts={r[0]:lead(r[1]) for r in t1 if r[0] in ('SSL with dysplasia','SSL with adenocarcinoma')}
    assert sum(cohorts.values())==n
    return {'denominator_colonoscopies':72287,'histologic_SSL_patients':full,
        'detection_proportion_pct':pct(full,72287),
        'Table1_SSLD_and_SSL_AD_counts':cohorts,'Table4_group_n':[n,m],
        'Table4_rows':out,'Table4_matching_exposure_prevalence_ratio_point_count':
        sum(v['exposure_pr_point_matches_2_decimals'] for v in out.values()),
        'Table4_BMI_adjusted_SE_implied_whole_printed_CI':rn(observed),
        'Table4_BMI_adjusted_SE_max_from_CI_rounding':rn(cap),
        'Table4_BMI_adjusted_ML_Wald_SE_floor_only_N':rn(weakest),
        'Table4_BMI_adjusted_ML_Wald_SE_floor_N_and_events':rn(strongest),
        'Table4_BMI_adjusted_ML_Wald_min_P_with_events_and_OR_rounding':
        rn(2*norm.sf(math.log(aw[0]+.005)/strongest)),
        'Table4_BMI_adjusted_narrowest_Wald_interval_at_printed_OR_and_m'
        :wald(aw[0],strongest),'both_PDF_versions_match_anchors':anchors}


def wuxi(c):
    x=node(c/'new-model.xml')
    p1=ptext(c/'new-model.pdf',1);p9=ptext(c/'new-model.pdf',9)
    assert '69.2%' in p1 and '69.2%' in p9 and 'Table 6' in p9
    assert '594 patients' in p1 and '190 (32.0%)' in p1 and '404 (68.0%)' in p1
    s=trows(x,'Tab5');weights={r[0]:int(r[3]) for r in s[1:]}
    aden='Concomitant adenoma'
    th=weights[aden]
    assert sum(weights.values())-th<th and th==10
    ss=trows(x,'Tab6')
    ct=[(int(r[0]),int(r[1]),int(r[2]),r[-1]) for r in ss[1:]]
    assert all(pct(n,d,2)==float(r[3]) for (_,d,n,_),r in zip(ct,ss[1:]))
    T=lambda v:[sum(a[1] for a in v),sum(a[2] for a in v)]
    overall=T(ct); adthreshold=T([a for a in ct if a[0]>=th])
    cross=next(r for r in trows(x,'Tab2') if r[0].startswith(aden))
    n0,n1=map(lead,cross[2:4])
    adcross=[n0+n1,n1]
    group={g:T([x for x in ct if x[3]==g]) for g in ('Low','Moderate','High')}
    missing=[594-overall[0],190-overall[1]]
    assert missing==[a-b for a,b in zip(adcross,adthreshold)]==[1,1]
    H=group['High']; filled=[u+v for u,v in zip(H,missing)]
    assert pct(filled[1],filled[0],1)==69.2 and pct(H[1],H[0],1)==69.0
    model=next(r for r in trows(x,'Tab3') if r[0]=='Model 3')
    # Information-independent positive control from ordinary diagnostic identities.
    matches=[]
    for tp in range(191):
        if round(tp/190,3)!=float(model[5]):continue
        for tn in range(405):
            if round(tn/404,3)!=float(model[6]):continue
            fn=190-tp;fp=404-tn
            values=[(tp+tn)/594,tp/(tp+fp),tn/(tn+fn),2*tp/(2*tp+fp+fn)]
            if [round(x,3) for x in values]==[float(model[i]) for i in [4,7,8,9]]:
                matches.append({'TP':tp,'FN':fn,'TN':tn,'FP':fp})
    assert len(matches)==1
    return {'Table5_weights':weights,'cohort_n_event':[594,190],
            'Table6_sum_n_event':overall,'Table6_score_ge10_n_event':adthreshold,
            'Table2_adenoma_n_event':adcross,'Table6_by_stratum_N_events':group,
            'Table6_high_pct':pct(H[1],H[0],6),'abstract_and_Figure3_high_pct':69.2,
            'one_missing_Adenoma_SSLD_high_if_same_cohort_n_event':filled,
            'one_missing_Adenoma_SSLD_high_pct':pct(filled[1],filled[0],6),
            'same_cohort_constraint_positive_control_Model3_unique_table':matches[0]}


def wuhu(c):
    p2=ptext(c/'wuhu-lci.pdf',2);p3=ptext(c/'wuhu-lci.pdf',3)
    assert all(v in p2 for v in ['至少发现','1 枚小于 5mm','664 例','4.179','0.041'])
    assert all(v in p2 for v in ['WLI 基础上','分别切换'])
    assert '5.415' in p3 and '0.023' in p3
    def sets(p):
        return [(a,int(b),[int(i) for i in re.findall(r'(\d+)\s*（[\d.]+）',v)])
                for a,b,v in re.findall(r'(?m)^\s*(LCI|NBI)\s*组（n=(\d+)）\s*([^\n]*)',p)]
    arms=sets(p2)
    location=sets(p3)[:2]
    pathology=sets(p3)[-2:]
    assert {r[0] for r in arms}=={'LCI','NBI'}
    assert [sum(v) for _,n,v in pathology]==[r[2][0] for r in arms]
    assert all(sum(v[1:])==v[0] for _,n,v in arms)
    assert [sum(v) for _,n,v in location]==[r[2][0] for r in arms]
    denom=[x[1] for x in arms]
    all_counts=[x[2][0] for x in arms]
    ssl=[x[2][-1] for x in pathology]
    tests={}
    for label,nums in [('Table1_total',all_counts),('Table3_SSL',ssl)]:
        one,two=nums
        model=chi2_contingency([[one,denom[0]-one],[two,denom[1]-two]],correction=False)
        tests[label]={'naive_if_unique_patient_pearson_stat':rn(model.statistic),
            'naive_if_unique_patient_pearson_p':rn(model.pvalue),
            'printed_stat':4.179 if label.endswith('total') else 5.415,
            'printed_p':.041 if label.endswith('total') else .023}
    ca=fisher_exact([[ssl[0],all_counts[0]-ssl[0]],[ssl[1],all_counts[1]-ssl[1]]])
    return {'eligibility_minimum_lesions_if_same_frame':sum(denom),
        'reported_lesions':sum(all_counts),'difference_if_same_frame':sum(denom)-sum(all_counts),
        'arm_order':['LCI','NBI'],'arm_participants':denom,'arm_lesion_counts':all_counts,
        'Table2_location_counts_in_printed_order':[r[2] for r in location],
        'pathology_among_lesions_in_printed_order':[r[2] for r in pathology],
        'SSL_lesion_counts':ssl,'tests':tests,
        'different_estimand_lesion_composition_Fisher_p_if_independent':rn(ca.pvalue)}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cache',type=Path,required=True)
    ap.add_argument('--fetch',action='store_true');ap.add_argument('--out',type=Path)
    z=ap.parse_args();s=json.loads(Path(__file__).with_name('sources.json').read_text())
    if z.fetch:z.cache.mkdir(parents=True,exist_ok=True)
    for i in s['inputs']:
        f=z.cache/i['file']
        if not f.exists() and z.fetch:
            with urlopen(Request(i['fetch_url'],headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'}),timeout=30) as r:
                f.write_bytes(r.read())
        if not f.exists():raise FileNotFoundError(f)
        if i['file'].endswith('.pdf'):
            assert hashlib.sha256(f.read_bytes()).hexdigest()==i['sha256_snapshot'],f
    o={'Shanghai':shang(z.cache),'Wuxi':wuxi(z.cache),'Wuhu':wuhu(z.cache)}
    out=json.dumps(o,indent=2,sort_keys=True,ensure_ascii=False)+'\n'
    if z.out:z.out.write_text(out)
    else:print(out,end='')


if __name__=='__main__':
    main()
