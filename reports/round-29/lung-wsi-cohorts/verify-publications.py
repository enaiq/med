#!/usr/bin/env python3
"""Read originally published metric summaries and test finite arithmetic constraints."""
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction as Q
from lxml import etree
from urllib.request import Request,urlopen
import hashlib,json,math,re,subprocess

U={
    'gdut_html':'https://html.rhhz.net/GDGYDXXB/html/1736838302910-826253026.htm',
    'gdut_pdf':'https://xbzrb.gdut.edu.cn/cn/article/pdf/preview/10.12052/gdutxb.240017.pdf',
    'xue_xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13531865/fullTextXML',
}
def fetch(q):
    k,url=q
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=32) as r:
        return k,r.read()

def sha(b):
    return hashlib.sha256(b).hexdigest()

def normalized(x):
    return ' '.join(' '.join(x.itertext()).split())

def rv(s):
    m=re.fullmatch(r'(\d+\.\d+)\s*\((\d+\.\d+)\)',s.strip())
    assert m,s
    return [float(x) for x in m.groups()]

def rounding(x, target, width='0.001'):
    return abs(x-Q(target)) < Q(width)/2

def metrics(n,p,tp,tn):
    return (Q(tp+tn,n),Q(tp,p),Q(tn,n-p))

def round_pct(x):
    return round(x,8)

def all_folds_prevalence(row):
    # Printed means to 0.01 pp. Populate a conservative fold range if brackets are variance in pp^2.
    # One observation of five can be at most 2 population SD from their mean.
    A,R,P=[row[i] for i in (1,2,3)]
    def span(x):
        lo=x[0]-0.005-2*math.sqrt(x[1]+0.005)
        hi=x[0]+0.005+2*math.sqrt(x[1]+0.005)
        return max(0,lo)/100,min(100,hi)/100
    al,ah=span(A)
    rl,rh=span(R)
    pl,ph=span(P)
    lo=(1-ah)/(1-2*rl+rl/pl)
    hi=(1-al)/(1-2*rh+rh/ph)
    return {'conditional_prevalence_bounds_with_pp_squared_variance':[round_pct(max(0,lo)),round_pct(min(1,hi))],
            'prevalence_if_one_pooled_confusion_matrix':round_pct((1-A[0]/100)/(1-2*R[0]/100+R[0]/P[0]))}

def verify(z):
    html=etree.HTML(z['gdut_html'])
    A=etree.fromstring(z['xue_xml'])
    hs=normalized(html)
    for s in ('413张LUAD','405张LUSC','437张LUAD','419张LUSC','8:1:1','五折交叉验证','平均值(方差)'):
        assert s in hs,s
    gdut_m=[]
    for t in html.xpath('//table'):
        rows=[]
        for row in t.xpath('.//tr'):
            v=[normalized(x) for x in row.xpath('./td')]
            if v and re.search('MIL|Trans|CLAM',v[0],re.I):
                nums=[x for x in v[1:] if re.fullmatch(r'\d+\.\d+\s*\(\d+\.\d+\)',x)]
                if len(nums)==8: rows.append((v[0],[rv(x) for x in nums]))
        if len(rows)==9:gdut_m=rows[:];break
    assert len(gdut_m)==9,gdut_m
    M=dict(gdut_m)
    def lookup(prefix):
        return next(v for k,v in M.items() if k.startswith(prefix))
    # Positive control: full configuration repeated intentionally in the ablation table.
    complete=[s for s in html.xpath('//tr') if '95.09(0.15)' in normalized(s)]
    formatting={'gdut_html_bytes':len(z['gdut_html']),'gdut_html_sha256':sha(z['gdut_html']),
                'xue_xml_bytes':len(z['xue_xml']),'xue_xml_sha256':sha(z['xue_xml'])}
    pdf=z.get('gdut_pdf',b'')
    if pdf.startswith(b'%PDF'):
        t=subprocess.run(['pdftotext','-layout','-','-'],input=pdf,capture_output=True,check=True).stdout.decode()
        affected_pages=[33+i for i,pg in enumerate(t.split('\f')) if '85.43(0.21)' in re.sub(r'\s+','',pg)]
        assert affected_pages
        formatting.update({'gdut_pdf_bytes':len(pdf),'gdut_pdf_sha256':sha(pdf),'gdut_printed_pages_85_43':affected_pages})
    mg=lookup('MG-Trans')[:4]
    mc=lookup('MCBAT-MIL')[:4]
    mp=lookup('Maxpooling-MIL')
    same=[k for i,k in enumerate(['AUC','Accuracy','Recall','Precision']) if mp[i]==mp[i+4]]
    B=normalized(A).replace(' ','')
    for s in ('25of70patientsdevelopedrecurrence','accuracyof0.829','sensitivityof0.778','specificityof0.836'):
        assert s in B,s
    n=70; knownp=25
    targets=('0.829','0.778','0.836')
    def getp(k):
        return [[k,tp,k-tp,tn,n-k-tn] for tp in range(k+1) for tn in range(n-k+1)
          if all(rounding(x,y) for x,y in zip(metrics(n,k,tp,tn), targets))]
    total_options=[y for x in range(1,n) for y in getp(x)]
    controls={k:[m for m in range(den+1) if rounding(Q(m,den),tar)] for k,den,tar in
              [('accuracy_correct_70',70,targets[0]),('sensitivity_tp_25',25,targets[1]),('specificity_tn_45',45,targets[2])]}
    return {'input_fingerprints':formatting,
            'gdut_table1':{'printed_means_and_variances':M, 'same_two_cohort_summary_pairs_maxpool':same,
              'exact_summary_fields_repeated':2*len(same),
              'full_mcbat_configuration_exact_print_occurrences_across_tables':len(complete),
              'mg_trans_tcga_if_macro_recall_accuracy_min_percent_with_rounding':round(2*(mg[2][0]-.005)-100,3),
              'mg_trans_tcga_printed_accuracy_max_percent_with_rounding':round(mg[1][0]+.005,3),
              'mg_trans_tcga_if_same_positive_class':all_folds_prevalence(mg),
              'mcbat_tcga_if_same_positive_class':all_folds_prevalence(mc)},
            'xue_external_patient_metrics':{'external_n':n,'recurrences':knownp,'other_patients':n-knownp,
             'printed_targets_accuracy_sensitivity_specificity':targets,'per_metric_reproducing_counts':controls,
             'matrices_with_published_prevalence':getp(knownp),'matrices_with_published_total_only':total_options,
             'matrix_order':['positive_n','TP','FN','TN','FP'],
             'nearest_possible_rates_given_25_positive_45_other_and_58_correct':
               [{'TP':tp,'TN':58-tp,'sensitivity':round(float(Q(tp,25)),6),'specificity':round(float(Q(58-tp,45)),6)} for tp in (19,20)]}}
if __name__=='__main__':
    with ThreadPoolExecutor() as ex: z=dict(ex.map(fetch,U.items()))
    print(json.dumps(verify(z),indent=2,ensure_ascii=False,sort_keys=True))
