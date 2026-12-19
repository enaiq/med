#!/usr/bin/env python3
"""Aggregate MSA tissue and report audit. Requires Python 3.9+, SciPy, openpyxl, pdftotext.
Processes only the published summary tables and anonymized public metadata.
"""
import argparse,csv,gzip,json,re,subprocess,tarfile,unicodedata as ud
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from statistics import mean,stdev
from urllib.request import urlopen,Request
from zipfile import ZipFile
import xml.etree.ElementTree as ET
from scipy.stats import ttest_ind, t as tdist
import openpyxl
import warnings

HERE=Path(__file__).resolve().parent
META=json.loads((HERE/'sources.json').read_text())['contents']
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

def read_input(cache, name, offline):
    p = cache / name
    m = META[name]
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        with urlopen(Request(m['url'], headers={'User-Agent': 'Mozilla/5.0 (reproducibility audit)'}), timeout=40) as resp:
            blob = resp.read()
        if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
            raise ValueError('Download changed: ' + name)
        p.write_bytes(blob)
    blob = p.read_bytes()
    if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
        raise ValueError('Source does not match frozen original: ' + name)
    return p

def flat(s):
    return ' '.join(ud.normalize('NFKC', s).split())

def compact(s):
    return ''.join(flat(s).split())

def text(element):
    return flat(''.join(element.itertext()))

def pdf(path, first=None, last=None):
    pages = ['-f', str(first), '-l', str(last or first)] if first is not None else []
    return ud.normalize('NFKC', subprocess.check_output(['pdftotext', '-layout', *pages, str(path), '-'], text=True, encoding='utf-8'))

def txt(e): return flat(''.join(e.itertext()))

def wtxt(e): return flat(''.join(t.text or '' for t in e.iter(W+'t')))

def wrs(tb):return [[wtxt(c) for c in r.findall(W+'tc')] for r in tb.findall(W+'tr')]

def intval(s):return int(re.match(r'^\d+',s)[0])

def val(s):return float(re.search(r'[-−]?\d+(?:\.\d+)?',s)[0].replace('−','-'))

def stage_ages(r):return [val(x) for x in r]

def wmean(t):
    n=[intval(a) for a in t[1][2:5]]
    m=stage_ages(t[2][2:5])
    overall=val(t[2][1])
    center=sum(a*b for a,b in zip(n,m))/sum(n)
    return dict(header_group_n=n, group_ages=m, printed_overall=overall, pooled_same_n=round(center,7),
                rounding_gap_if_shared_denominators=round(max(0,abs(overall-center)-0.1),7))
def taha(files):
    r=ET.parse(files['EV.xml'])
    p=flat(pdf(files['EV.pdf'],2,3))
    with ZipFile(files['EV-supp.docx']) as z:
        s=ET.fromstring(z.read('word/document.xml'))
    paragraphs=[wtxt(par) for par in s.iter(W+'p')]
    tos=' '.join(paragraphs)
    T=[wrs(q) for q in s.iter(W+'tbl')]
    assert len(T)==5 and T[1][1]==['Total number','153','54','51','48 (21:3)']
    assert T[1][3][1:] == ['58:51','35:16','35:16','31:17']
    assert T[0][3][1:] == ['58:51','17:15','28:19','13:17']
    assert T[1][12][3] == '12.6 ± 1.0 (0-5)'
    assert T[4][4][5]=='99.9%' and T[4][4][4]=='0.993'
    xtext=txt(r.find('.//body'))
    assert '32 HC, 46 PD, and 30 MSA' in xtext and '54 HC, 51 PD, and 41 MSA' in xtext
    assert '32 HC, 46 PD, and' in p and '54 HC, 51 PD, and 41 MSA' in p
    assert 'using the bootstrap method (n = 500)' in tos
    assert 'Sensitivity and specificity were estimated at the best threshold' in tos
    assert 'we combined the discovery and validation cohorts described previously' in tos
    def sexes(st): return [int(s) for s in st.split(':')]
    g1=[sexes(x) for x in T[0][3][2:5]]
    g2=[sexes(x) for x in T[1][3][2:5]]
    assert list(map(sum,zip(*g1)))==sexes(T[0][3][1])
    cap=intval(T[0][1][1])
    at_most=100*(cap-1)/cap
    assert at_most<99.85
    ret=dict(tau_S2=dict(cases_header=intval(T[1][1][1]),control_header=intval(T[1][1][2]),all_sex_cell=sexes(T[1][3][1]),
                     group_sex_total=list(map(sum,zip(*g2))),control_sex_cells=g2[0],
                     PD_UPDRS_printed_mean=12.6,PD_UPDRS_range=[0,5],mean_above_upper=7.6),
                S1_sex_cell_copy_control=sexes(T[0][3][1]),weighted_age=[wmean(t) for t in T[:3]],
                ROC=dict(MSA_vs_HC_AUC=.993,printed_sensitivity=.999,case_measurement_n_MSA=30,control_measurement_n=32,
                         upper_nonperfect_rate_if_1_to_S1_total_109=round(at_most,9),rate_one_error_if_n30=round(100*29/30,9),
                         exact_zero_error_rate=100.0,bootstrap_size_CI_description=500))
    assert len(r.findall('.//supplementary-material'))==1
    return ret

def read_series(path):
    rs=list(csv.reader(gzip.open(path,'rt'),delimiter='\t'))
    md={r[0][8:]:r[1:] for r in rs if r and r[0] in ('!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1')}
    n=len(md['title'])
    for r in rs:
        if r and r[0]=='!Sample_characteristics_ch1':
            keys={v.split(':',1)[0].strip().casefold() for v in r[1:] if ':' in v}
            if len(keys)==1 and len(r[1:])==n:
                md[keys.pop()]=[v.split(':',1)[-1].strip() for v in r[1:]]
    return [dict(zip(md,vals)) for vals in zip(*md.values())]

def status(r):return r.get('clinical diagnosis',r.get('diagnosis',r.get('disease state')))
def age(r):return float(r['age at death'])

def basic(a):return dict(n=len(a),mean=round(mean(a),10),sample_sd=round(stdev(a),10),min=min(a),max=max(a))

def auc_age(case,control):
    points=sum((x<y)+0.5*(x==y) for x in case for y in control)
    return dict(auc_age_younger_as_case=round(points/(len(case)*len(control)),12), pair_credit=points,pairs=len(case)*len(control),
                control_rows_within_case_min_max=sum(min(case)<=x<=max(case) for x in control))
def age_test_against_printed(case,n,m,s):
    x=len(case)
    sp=((x-1)*stdev(case)**2+(n-1)*s*s)/(x+n-2)
    t=(mean(case)-m)/(sp*(1/x+1/n))**.5
    return dict(t=round(t,10),p=round(2*tdist.sf(abs(t),x+n-2),10))
def donor(r): return re.sub(r'(?:[-_.,]\s*|\s+)(MSA[PC-]*|control|ctrl)$','',r['title'],flags=re.I).replace('donor','').strip(' _-.')
def source_control_markers(files):
    # Only the two publicly published aggregate rows; no participant fields.
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=UserWarning,module='openpyxl')
        wb=openpyxl.load_workbook(files['PI-supp.xlsx'],read_only=True,data_only=True)
        s=wb['Table_S6']
        pairs={}
        for k,n in [('STEAP3',72),('FTH1',426)]:
            row=next(s.iter_rows(min_row=n,max_row=n,min_col=2,max_col=22,values_only=True))
            assert row[0]==k
            pairs[k]=dict(workbook_row=n,C1_log2_FC=round(row[4],10),C1_adjusted_p=round(row[8],10),
                          C2_log2_FC=round(row[11],10),C2_adjusted_p=round(row[15],10),combined_adjusted_p=round(row[19],10))
        wb.close()
    assert all(pairs['STEAP3'][k]>0 for k in ('C1_log2_FC','C2_log2_FC'))
    assert all(pairs['FTH1'][k]<0 for k in ('C1_log2_FC','C2_log2_FC'))
    return pairs

def piras_chen(files):
    C1=read_series(files['GSE199258.series.gz']);C2=read_series(files['GSE199715.series.gz']); LCM=read_series(files['GSE199724.series.gz'])
    pi=ET.parse(files['PI.xml']); ch=ET.parse(files['CH.xml'])
    tr=txt(pi.find('.//table-wrap[@id="Tab1"]'))
    pap=txt(pi.find('.//body'))
    pp3=flat(pdf(files['PI.pdf'],3))
    pp4=flat(pdf(files['PI.pdf'],4))
    chp=txt(ch.find('.//body'));ch_pdf=flat(pdf(files['CH.pdf'],2,5))
    assert all(x in pap for x in ('sex (only C2)','sample source (only C1)','Sex was not included as a covariate for C2','not included as a covariate for C1','10 Healthy Controls'))
    for x in ('69.6 ± 6.5','0.757','0.255','0.718'):
        assert x in tr and x in pp4
    for x in ('sex (only C2)','sample source (only C1)','Sex was not included as a covariate for C2','not included as a covariate for C1'):
        assert x in pp3
    assert 'Twelve samples (6 MSA, 6 HC) from C1 were used' in pap
    assert '11 MSA-C patients and 47 healthy controls' in chp and '0.662 to 0.791' in ch_pdf
    assert 'gray and magenta modules' in chp and '4640 genes' in chp and '61 MSA-C-related' in chp
    assert '10-fold cross-validations' in chp
    if 'WGCNA_1.72-1.tar.gz' in files:
        with tarfile.open(files['WGCNA_1.72-1.tar.gz']) as t:
            txt_=t.extractfile('WGCNA/man/moduleEigengenes.Rd').read().decode()
        assert 'reserved for unassigned genes' in txt_ or 'improper module' in txt_
    assert [len(C1),len(C2),len(LCM)]==[38,94,12]
    keys=('MSA_C','MSA_P','HC')
    tally=Counter(status(r) for r in C2)
    assert [tally[k] for k in keys]==[11,36,47]
    com=[age(e) for e in C1 if status(e)=='control']
    exams=[]
    for nm,teststat,pv in [('MSA-all',-.311,.757),('MSA-P',-1.168,.255),('MSA-C',.366,.718)]:
        g=[age(r) for r in C1 if (status(r)!='control' if nm=='MSA-all' else status(r)==nm)]
        q=ttest_ind(g,com,equal_var=True)
        assert round(float(q.pvalue),3)==pv
        exams.append(dict(group=nm,MSA=basic(g),printed_t=teststat,printed_p=pv,cold_genomic_repository_t=round(float(q.statistic),12),
                     cold_genomic_repository_p=round(float(q.pvalue),12),test_of_printed_control_mean=age_test_against_printed(g,19,69.6,6.5)))
    site_dict={}
    for s in sorted({e['source'] for e in C1}):
        name='Arizona' if s.startswith('Brain') else 'New South Wales'
        c=[e for e in C1 if e['source']==s]
        site_dict[name]=dict(cases=sum(status(e)!='control' for e in c), controls=sum(status(e)=='control' for e in c))
    assert site_dict=={'Arizona':{'cases':9,'controls':9},'New South Wales':{'cases':10,'controls':10}}
    assert len({e['source'] for e in C2})==1
    case=[age(e) for e in C2 if status(e)=='MSA_C'];ctrl=[age(e) for e in C2 if status(e)=='HC']
    nsw_case=[age(e) for e in C1 if status(e)=='MSA-C' and e['source'].startswith('New')]
    nsw_ctrl=[age(e) for e in C1 if status(e)=='control' and e['source'].startswith('New')]
    raw_pmi=[[float(e['post mortem interval (hours)']) for e in C2 if status(e)==k] for k in ('MSA_C','HC')]
    pmi=ttest_ind(*raw_pmi,equal_var=True)
    assert round(float(pmi.pvalue),3)==.742
    pairs=Counter((status(e),e['neuropathological diagnosis']) for e in C2)
    assert [pairs[('MSA_C','MSA_OPCA')],pairs[('MSA_C','SND_OPCA')],pairs[('MSA_P','MSA_OPCA')]]==[9,2,6]
    image_roc_values={'BID':.662,'FTH1':.741,'TP53':.791,'STEAP3':.741,'FTL':.716,'IL33':.716}
    return dict(Piras=dict(C1_Published_Methods_reported_healthy_n=10,C1_Table1A_GEO_healthy_n=19,
                      C1_printed_control_age=[69.6,6.5], C1_GEO_control_age=basic(com), C1_age_ttests=exams,
                      C1_site_counts=site_dict,C2_final=dict(tally),C2_pre_QC_MSA=48,C2_post_QC_MSA=47,
                      LCM_pre_QC=12,LCM_post_QC=9,C1_LCM_public_title_matches_lower_bound=len({donor(e) for e in C1}&{donor(e) for e in LCM})),
                Chen=dict(C2_patients_MSA_C_age=basic(case),C2_controls_age=basic(ctrl),
                          age_only_rank_comparison=auc_age(case,ctrl),
                          indie_NSW_C1_age_only_positive_direction=auc_age(nsw_case,nsw_ctrl),
                          indie_NSW_C1_count=[len(nsw_case),len(nsw_ctrl)], same_cohort_pmi_t_pvalue=round(float(pmi.pvalue),12),
                          clinical_and_neuropath_category={k+':'+l:v for (k,l),v in pairs.items()},
                          six_feature_ROCs_printed_visual=image_roc_values, source_adjusted_expression_controls=source_control_markers(files)))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache-dir',type=Path,default=HERE/'_source-cache')
    ap.add_argument('--out',type=Path,default=HERE/'recomputed.json')
    ap.add_argument('--offline',action='store_true')
    args=ap.parse_args()
    args.cache_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=7) as pool:
        files=dict(zip(META,pool.map(lambda n:read_input(args.cache_dir,n,args.offline),META)))
    result={'Taha_2023':taha(files),'Piras_2020_Chen_2023':piras_chen(files)}
    args.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf-8')
    print(args.out)

if __name__=='__main__':
    main()
