#!/usr/bin/env python3
"""Frozen, read-only reproduction. Requires Python 3.10+ and lxml. No participant rows."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from json import dumps, loads
from math import exp, sqrt
from pathlib import Path
import re
from urllib.request import Request, urlopen
from zipfile import ZipFile
from lxml import etree as ET

META = {
  "article": {
    "filename": "PMC13240457.1.xml",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13240457.1/PMC13240457.1.xml",
    "sha256": "190458a14f87bb8aed086c878f534c9c986c588db917a047bf449556ac274ce6",
    "locators": [
      "Table 1",
      "Table 2",
      "Methods > Risk-associated variables selection",
      "Results > Participant characteristics and Tool comparison",
      "Discussion > Main findings",
      "Web application"
    ]
  },
  "supplement": {
    "filename": "GPS3-39-e70028-s001.docx",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13240457.1/GPS3-39-e70028-s001.docx",
    "sha256": "bad30f318066596f6af3cd3bbf1c6e5d95ba14560eedfe5fbb2a8697dce8ca92",
    "locators": [
      "eMethods > External validation; Multivariable logistic regression and risk score calculation",
      "eResults > External validation",
      "Tables S1, S3, S5, S6, S7, S8",
      "Figure S3 legend"
    ]
  },
  "figure2": {
    "filename": "GPS3-39-e70028-g002.jpg",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13240457.1/GPS3-39-e70028-g002.jpg",
    "sha256": "282b3e529d759ac8141c63bd37d3ff6c7c227da6b20351260a2969ff94ec25af",
    "locators": [
      "Tool development and validation, central HMACS→CLHLS diagram counts 2962→6932"
    ]
  },
  "figure3": {
    "filename": "GPS3-39-e70028-g003.jpg",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13240457.1/GPS3-39-e70028-g003.jpg",
    "sha256": "5a45317fd6aa698036ed11848867821dea09d31304769e09cd666cb27d63a733",
    "locators": [
      "C: fifteen common-predictor ROC on CLHLS; D: internal methods; G: named calculator"
    ]
  },
  "calculator": {
    "filename": "index.html",
    "url": "https://raw.githubusercontent.com/cheche-cog/cogfree/e298f63d0f3c3e4731399bf6e7d27d7aabf508f1/index.html",
    "sha256": "f27e96202a8f105afd9f49a1f43990812e220ce4eee9367b5657dd493dd01375",
    "locators": [
      "calculateRisk() lines 1054–1195",
      "Web form options and inline risk logic",
      "Git blob 7d964c5490c81be244e7f1090984cea4d1dba33b, repository commit e298f63d0f3c3e4731399bf6e7d27d7aabf508f1, 2025-10-21"
    ]
  }
}
W = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
DUB = '–‐−'
TR = str.maketrans(DUB, '---')

def txt(x):
    return ' '.join(''.join(x.itertext()).split())

def word(x):
    return ' '.join(''.join(x.xpath('.//w:t/text()', namespaces=W)).split())

def plain(s):
    return s.translate(TR)

def numbers(s):
    s=re.sub(r'(?<=\d)[–‐−-](?=\d)', ' ', s)
    return [float(v) for v in re.findall(r'-?\d+(?:\.\d+)?',plain(s))]

def single(s):
    return numbers(s)[0]

def cutoff(n,pct):
    """All integer numerators matching an as-printed percentage, ties half-open."""
    k=int(pct.replace('.','')); scale=100 * 10**(len(pct.split('.')[1]) if '.' in pct else 0)
    lo=((2*k-1)*n+2*scale-1)//(2*scale)
    hi=((2*k+1)*n+2*scale-1)//(2*scale)
    return range(max(0,lo),min(n+1,hi))

def doc_collect(doc):
    paras=[]
    groups={}
    soup=ET.fromstring(ZipFile(BytesIO(doc)).read('word/document.xml'))
    in_table=None
    for x in soup.xpath('//w:body/*',namespaces=W):
        name=x.tag.split('}')[-1]
        if name=='p':
            s=word(x); paras.append(s)
            m=re.match(r'SUPPLEMENTARY TABLE (\d+)\b',s)
            if m: in_table=int(m[1])
        if name=='tbl':
            for row in x.xpath('w:tr',namespaces=W):
                groups.setdefault(in_table,[]).append([word(k) for k in row.xpath('w:tc',namespaces=W)])
    return [p for p in paras if p], groups

def jats_table(article,n):
    node=article.xpath(f'//table-wrap[@id="gps370028-tbl-{n:04d}"]')[0]
    return [[txt(i) for i in row] for row in node.xpath('.//tr')]

def entry(rows,name):
    hits=[r for r in rows if r and plain(r[0]).lower().strip()==plain(name).lower().strip()]
    assert len(hits)==1,(name,hits)
    return hits[0]

def matchline(lines,r):
    out=[i+1 for i,l in enumerate(lines) if re.search(r,l)]
    assert len(out)==1,(r,out)
    return out[0]

def fetch(key,location):
    src=META[key]
    if location:
        b=(location/src['filename']).read_bytes()
    else:
        with urlopen(Request(src['url'],headers={'User-Agent': 'Scientific source replication'}),timeout=35) as r:
            b=r.read()
    assert sha256(b).hexdigest()==src['sha256'], key
    return key,b

def logistic(z):
    return 1/(1+exp(-z))

def replay(html, s1, s8):
    page=ET.HTML(html)
    lines=html.decode().splitlines()
    varpat=r"""const (\w+) = (parseFloat|parseInt)\(document.getElementById\('([^']+)'\).value\) \|\| 0;"""
    attrs={var:(typ,id_) for l in lines for var,typ,id_ in re.findall(varpat,l)}
    valpat=r'linearPredictor \+= \(?(-?\d+\.\d+)\)?\s*\*\s*(\w+);'
    coef={v:(float(w),i+1) for i,l in enumerate(lines) for w,v in re.findall(valpat,l)}
    impl=dict(stepFrequencyComparison='stepFrequency', hasSpecialDiet='eatingBehaviors',
              irregularDefecation='defecationHabit')
    for statement in ('stepFrequency === 1 ? 1 : 0','eatingBehaviors > 0 ? 1 : 0',
                      'defecationHabit === 4 ? 1 : 0','1 / (1 + Math.exp(-linearPredictor))'):
        assert sum(statement in l for l in lines)==1,statement
    assert len(attrs)==len(coef)==38 and {impl.get(v,v) for v in coef}==set(attrs)
    inter=next(float(m[1]) for l in lines if (m:=re.search(r'let linearPredictor = ([-\d.]+);',l)))
    web_th=next(float(m[1]) for l in lines if (m:=re.search(r'if \(riskValue < ([\d.]+)\)',l)))
    def options(id_):
        return {int(opt.get('value')):txt(opt) for opt in page.xpath('//select[@id=$k]/option',k=id_) if opt.get('value')}
    # Ordered alignment, explicitly keyed by S8 variable, separate from HTML field ordering.
    mapping={
        '(Intercept)':None,'Age':'age','Education':'eduYears','Living arrangement':'livingArrangement',
        'Medical insurance':'medicalInsurance','Income satisfaction':'incomeSatisfaction',
        'Familial emotional support':'familySupport','Alive siblings':'hasSiblings',
        'Number of close friends':'friendsCount','Height':'height','Weight':'weight','Waistline':'waist',
        'Right-hand grip strength':'gripStrength','Heart rate':'heartRate','Hypertension':'hypertension',
        'Anemia':'anemia','Head trauma':'headTrauma','Facial infection':'facialInfection',
        'Thyroid dysfunction':'thyroid','Cervical Spondylosis':'cervical','Depression symptoms':'depression',
        'Parkinsons disease':'parkinson','Family history of diabetes':'diabetesFamily',
        'Family history of stroke':'strokeFamily','Fish consumption':'fishConsumption',
        'Fruit consumption':'fruitConsumption','Eating behaviors':'hasSpecialDiet',
        'Cognitive activity':'cognitiveActivity','Nighttime awakenings':'nightAwakenings',
        'Hearing acuity':'hearingAcuity','Sense of smell':'senseOfSmell','Vision acuity':'visionAcuity',
        'Walking pace':'stepFrequencyComparison','Gait stability':'gaitInstability',
        'Defecation habit':'irregularDefecation','Defecation duration':'defecationDuration',
        'Memory concerns':'memoryConcern','Having worse memory than peers':'memoryWorse',
        'Seeing a doctor due to memory concerns':'memoryDoctor'}
    assert len(mapping)==39 and set(mapping.values())==set(coef)|{None}
    s8check={k: {'printed':single(entry(s8,k)[1]),'web':(inter if v is None else coef[v][0])}
             for k,v in mapping.items()}
    assert all(abs(a['printed']-a['web'])<=.00500000001 for a in s8check.values())
    contrasts=[]
    for k, v, first, last, web_first,web_last in [
            ('Walking pace','stepFrequencyComparison',1,2,1,0),
            ('Eating behaviors','hasSpecialDiet',6,1,1,1),
            ('Defecation habit','irregularDefecation',3,1,0,0),
            ('Defecation habit','irregularDefecation',4,1,1,0),
            # A matched nonzero direct-code comparator.
            ('Cognitive activity','cognitiveActivity',1,0,1,0),
    ]:
        beta,line=coef[v]; printed=s8check[k]['printed']; id_=attrs[impl.get(v,v)][1]; labels=options(id_)
        row=entry(s1,k)
        declared=[int(w) for w in re.findall(r'(\d+)\s*=',row[1])]
        assert first in declared and last in declared,(k,declared)
        contrasts.append({'s1_variable':k,'input_id':id_,'selected_code_a_b':[first,last],
               'web_labels_a_b':[labels[first],labels[last]],
               's1_declared_codes':declared,
               'linear_source_line':line,'s8_beta':printed,'web_beta':beta,
               's1_number_a_minus_b':first-last,'web_number_a_minus_b':web_first-web_last,
               's8_delta_log_odds':round(printed*(first-last),9),
               'web_delta_log_odds':round(beta*(web_first-web_last),9),
               's8_odds_ratio_a_over_b':round(exp(printed*(first-last)),9),
               'web_odds_ratio_a_over_b':round(exp(beta*(web_first-web_last)),9)})
    # A fixed, artificial form with valid option values and made-up numeric inputs.
    x={v: (int(next(iter(options(k)))) if options(k) else 0) for v,(p,k) in attrs.items()}
    x.update(age=78,eduYears=1,height=160,weight=60,waist=89,gripStrength=19,heartRate=70,
             defecationDuration=8,stepFrequency=2,eatingBehaviors=0,defecationHabit=1,
             fishConsumption=1,fruitConsumption=1,cognitiveActivity=1,familySupport=1)
    def score(sample):
        for v, (typ,k) in attrs.items():
            q=page.xpath('//*[@id=$k][self::input or self::select]',k=k)
            assert len(q)==1,(v,k)
            if opts:=options(k): assert sample[v] in opts
            else:
                for tag, op in [('min',lambda a,b:a>=b),('max',lambda a,b:a<=b)]:
                    if q[0].get(tag) is not None: assert op(sample[v],float(q[0].get(tag)))
        z=inter
        for v,(beta,_line) in coef.items():
            source=sample[impl.get(v,v)]
            if v=='stepFrequencyComparison': source=(source==1)
            if v=='hasSpecialDiet': source=(source>0)
            if v=='irregularDefecation': source=(source==4)
            z+=beta*source
        risk=logistic(z)*100
        return {'log_odds':round(z,9),'shown_percent':round(risk,2),'threshold_class':('high' if risk>=web_th else 'low')}
    probe=[]
    for inc in range(65,100):
        normal=score(dict(x,age=inc,stepFrequency=2))
        slow=score(dict(x,age=inc,stepFrequency=1))
        if normal['threshold_class']=='high' and slow['threshold_class']=='low':
            probe.append({'synthetic_age':inc,'normal':normal,'slower':slow})
    assert probe
    return {'coefficient_count_including_intercept':len(s8check),'coefficients_within_0.005':len(s8check),
            'contrasts':contrasts,'synthetic_fixed_other_fields':{v:k for v,k in x.items() if v not in ('age','stepFrequency')},
            'synthetic_threshold_crossings':probe,'threshold_percent':web_th,
            'supplement_0.055_logit_percent_positive_control':round(100*logistic(.055),9)}

def grid_bounds(n, printed):
    d=int(round(100*printed)); left=((2*d-1)*n+199)//200; right=((2*d+1)*n+199)//200
    return range(max(0,left), min(n+1,right))

def fits(n,d,value):
    return n in grid_bounds(d,value) and d>0

def confusion(n,p,metrics):
    a,s,c,v,w=metrics
    out=[]
    for tp in grid_bounds(p,s):
        for tn in grid_bounds(n-p,c):
            fp=n-p-tn;fn=p-tp
            if fits(tp+tn,n,a) and (v is None or fits(tp,tp+fp,v)) and fits(tn,tn+fn,w):
                out.append((tp,fn,fp,tn))
    return out

def metric_rows(rows):
    return {r[0]:[None if r[i] in ('-','–','‐') else single(r[i]) for i in range(2,7)]
            for r in rows if r and r[0] in ('LR','KNN','DT','RF','XGB','LGBM','SVM','NNET',
                                            'CogDisk','ANU-ADRI','Modified-LIBRA')}

def audit(raw):
    article=ET.fromstring(raw['article'])
    paragraphs, tables=doc_collect(raw['supplement'])
    t1=jats_table(article,1);t2=jats_table(article,2)
    office_ex=next(p for p in paragraphs if '7,813' in p and 'cases' in p)
    office_smote=next(p for p in paragraphs if 'Synthetic Minority Over-sampling' in p)
    office_auc=next(p for p in paragraphs if 'AUC = 0.644' in p)
    printed_results=next(p for p in article.xpath('//body//p') if txt(p).startswith('The analysis cohort was randomly split'))
    participant=next(txt(p) for p in article.xpath('//body//p') if '54.99% female' in txt(p))
    modelcomp=next(txt(p) for p in article.xpath('//body//p') if 'and precision' in txt(p))
    assert 'precision (0.81' in modelcomp
    assert '51.37%' in next(p for p in paragraphs if 'The optimal cutoff value' in p)
    p_int=int(entry(t1,'Dementia-free (n = 2670)')[1].split('=')[1].strip(' )'))
    q_int=int(entry(t1,'Dementia-free (n = 2670)')[0].split('=')[1].strip(' )'))
    p_ext=int(entry(t1,'Dementia-free (n = 2670)')[5].split('=')[1].strip(' )'))
    q_ext=int(entry(t1,'Dementia-free (n = 2670)')[4].split('=')[1].strip(' )'))
    n_ext=p_ext+q_ext
    assert (q_int,p_int,q_ext,p_ext)==(2670,292,6151,781)
    assert '888' in txt(printed_results)
    means=entry(t1,'Age (years), mean (SD)')
    m0,d0=numbers(means[1]);m1,d1=numbers(means[2])
    nt=q_int+p_int
    m=(q_int*m0+p_int*m1)/nt
    pooled=sqrt(((q_int-1)*d0*d0+(p_int-1)*d1*d1+q_int*(m0-m)**2+p_int*(m1-m)**2)/(nt-1))
    assert '71.64 [5.27]' in participant
    raw_age=entry(tables[3],'Age (years) (mean, SD)')
    row=tables[3][tables[3].index(raw_age)+1];assert row[0]=='Missing'
    raw_age_missing=int(single(row[3])); raw_mean=single(raw_age[3])
    hypothesized_filled=(nt*(m+.005)-(nt-raw_age_missing)*(raw_mean-.005))/raw_age_missing
    missing={}
    for var in ('Familial emotional support (yes, %)','Anemia (yes, %)',
                'Nighttime awakenings (%)','Defecation duration (minutes) (mean (SD))'):
        ix=tables[3].index(entry(tables[3],var))
        fill=next(r for r in tables[3][ix+1:ix+7] if r[0]=='Missing')
        missing[var]={'total_n_missing':int(single(fill[1])),'included_n_missing':int(single(fill[3])),
                      'included_fraction':round(single(fill[3])/nt,9)}
    circ=entry(tables[3],'Living alone'); circ_fill=entry(t1,'Living alone')
    raw_living=int(single(circ[3]));tabular_living=int(single(circ_fill[1])+single(circ_fill[2]))
    assert raw_living==588 and tabular_living==497
    raw_external=next(int(s.replace(',','')) for s in re.findall(r'\d{1,3}(?:,\d{3})+',office_ex))
    raw_external_case=int(re.search(r'(\d+) all-cause dementia cases',office_ex)[1])
    raw_external_pct=re.search(r'cases \(([\d.]+)%\)',office_ex)[1]
    local=[n for n in range(raw_external_case,raw_external+1) if raw_external_case in cutoff(n,raw_external_pct)]
    assert raw_external==7813 and raw_external_case==267 and len(local)>0
    assert '11.2%' in office_smote
    table6=metric_rows(tables[6])
    ext_conf={k:confusion(n_ext,p_ext,v) for k,v in table6.items()}
    assert len(ext_conf)==8
    assert all(ext_conf.values())
    alternative_ext={k:len(confusion(raw_external,raw_external_case,v)) for k,v in table6.items()}
    assert (0,p_ext,0,q_ext) in ext_conf['DT']
    table7=metric_rows(tables[7]);internal_compat=[]
    for p in range(1,888):
        z={k:confusion(888,p,v) for k,v in table7.items()}
        if all(z.values()):
            internal_compat.append({'dementia_positives':p,'compatible_matrix_count':{k:len(w) for k,w in z.items()}})
    s6_lr_row=entry(tables[6],'LR')
    t2_lr_row=entry(t2,'LR')
    assert s6_lr_row[1].startswith('0.64') and t2_lr_row[1].startswith('0.86')
    assert all(numbers(t2_lr_row[i])==numbers(entry(tables[7],'LR')[i]) for i in range(1,7))
    assert '0.644 (0.622, 0.666)' in office_auc
    return {
      'source_sha256':{k:sha256(v).hexdigest() for k,v in raw.items()},
      'calculator_revision':replay(raw['calculator'],tables[1],tables[8]),
      'external_validation':{
         'raw_enrollment_eMethods':raw_external,'raw_reported_events_eMethods':raw_external_case,
         'raw_printed_percent':float(raw_external_pct),'raw_percent_from_these_counts':round(100*raw_external_case/raw_external,9),
         'fixed_event_compatible_n_min_max':[local[0],local[-1]],
         'main_table_n_and_fig2_transcription':n_ext,'main_table_noncase_case':[q_ext,p_ext],
         'main_table_case_percent':round(p_ext/n_ext*100,9),
         'claimed_smote_enn_target_percent':11.2,
         'conditional_minimum_nonoriginal_positive_rows_if_same_labels_pool':p_ext-raw_external_case,
         'conditional_minimum_nonoriginal_positive_fraction':round((p_ext-raw_external_case)/p_ext,9),
         'split_lr_area_hmacs_38_vs_retrained_clhls_15':[single(t2_lr_row[1]),0.644],
         'fixed_n_p_matrix_order':['TP','FN','FP','TN'],
         's6_single_pool_matrices_summary':{k:{'count':len(a),'first':a[0] if a else None} for k,a in ext_conf.items()},
         's6_matrix_counts_if_raw_n_and_raw_cases':alternative_ext,
         'all_negative_s6_dt_control':{'n_published_table':n_ext,'n_possible_raw':raw_external,
                  'table_pool_accuracy_and_npv':round(q_ext/n_ext,9),
                  'raw_pool_accuracy_and_npv':round((raw_external-raw_external_case)/raw_external,9),
                  'printed_accuracy_and_npv':[single(entry(tables[6],'DT')[i]) for i in (2,6)]},
      },
      'hmacs_baseline':{
        'n_by_dementia_status':[q_int,p_int],'mean_and_sd_by_status':[[m0,d0],[m1,d1]],
        'results_printed_mean_age':71.64,'unweighted_group_means_average':round((m0+m1)/2,9),
        'weighted_mean_and_rounding_range':[round(m,9),round(m-.005,9),round(m+.005,9)],
        'pooled_sd_from_group_moments':round(pooled,9),
        's3_observed_age_mean':raw_mean,'s3_age_missing':raw_age_missing,
        'least_mean_if_keep_ages_and_only_fill_missing_at_minimum_age_65':
            round(((nt-raw_age_missing)*(raw_mean-.005)+65*raw_age_missing)/nt,9),
        'highest_missing_age_implied_by_common_observed_and_no_other_changes':round(hypothesized_filled,9),
        's3_observed_living_alone_vs_main_table_total':[raw_living,tabular_living],
        's3_candidate_missing_fractions':missing,
      },
      'comparator_report':{
        'main_text_precision_and_ci':[.81,.78,.83],
        's7_lr_accuracy_and_ci':numbers(entry(tables[7],'LR')[2]),
        's7_and_table2_all_six_lr_entries_match':True,
        's7_lr_ppv_and_ci':numbers(entry(tables[7],'LR')[5]),
        's7_lr_cogdrisk_sensitivity':[single(entry(tables[7],x)[3]) for x in ('LR','CogDisk')],
        's7_same_888_single_pool_compatibility':internal_compat
      }
    }

def main():
    ap=ArgumentParser()
    ap.add_argument('--source-dir',type=Path,help='load all five named frozen files locally')
    args=ap.parse_args()
    with ThreadPoolExecutor(max_workers=5) as pool:
        raw=dict(pool.map(lambda k:fetch(k,args.source_dir), META))
    print(dumps(audit(raw),ensure_ascii=False,sort_keys=True,indent=2))

if __name__=='__main__':
    main()
