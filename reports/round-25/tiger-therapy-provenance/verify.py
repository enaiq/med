#!/usr/bin/env python3
"""Aggregate-only audit of TIGER clinical export, source linkage, and Fig. 3A."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import chi2, mannwhitneyu
from scipy.optimize import minimize_scalar


ROOT = Path(__file__).resolve().parent
MAIN = 'Melanoma-phs000452.tsv'
VAN = 'vanallen-cbio-data.txt'
LIU = 'liu-nature-s4.xlsx'
FIG3_GENES = ('ACP5','CD274','CD8A','CD8B','TMEM258')
STAGES_DF = ['IIIC','M1a','M1b','M1c']
STAGE_LABEL = 'Mstage (IIIC=0, M1a=1, M1b=2, M1c=3)'
MISS = frozenset({'', '-', 'NA', 'UNK', 'Unknown'})


def check(cond, message):
    if not cond:
        raise ValueError(message)


def read_sources(manifest, loc):
    def one(arg):
        name, d = arg
        if loc is None:
            req = Request(d['url'], headers={'User-Agent':'Mozilla/5.0'})
            with urlopen(req, timeout=145) as z:
                b = z.read(d['n_bytes']+1)
        else:
            b = (loc / name).read_bytes()
        check(len(b)==d['n_bytes'] and hashlib.sha256(b).hexdigest()==d['sha256'],
              f'Frozen version mismatch: {name}')
        return name,b
    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(one,manifest.items()))


def csv_tsv(b):
    return csv.reader(io.StringIO(b.decode('utf-8-sig'), newline=''), delimiter='\t')


def parse_clinical(b, dual=False):
    r = csv_tsv(b); h = next(r); rows = list(r)
    widths = Counter(map(len,rows))
    check(widths=={len(h)+1:len(rows)},'Clinical source width is not one longer than its header')
    check([k[0] for k in rows]==list(map(str,range(1,1+len(rows)))),'Unexpected row index')
    strict = list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'), newline=''),delimiter='\t'))
    check(all(len(d.get(None,[]))==1 for d in strict),'Plain DictReader should expose one remainder')
    aligned = [dict(zip(h, a[1:])) for a in rows]
    checks = {}
    if dual:
        for engine in ('c','python'):
            p = pd.read_csv(io.BytesIO(b),sep='\t',engine=engine,dtype=str,keep_default_na=False)
            checks[engine] = {'infer_names_and_numeric_first_column_as_index': (
                list(p.columns)==h and [str(a) for a in p.index]==[k[0] for k in rows]
            ), 'aligned_fields_equal_explicit': p.to_dict('records')==aligned}
            check(all(checks[engine].values()),'Pandas read did not match explicit row-name treatment')
    return aligned, {'literal_header_fields':len(h),'rows':len(rows),'data_widths':dict(widths),
                      'plain_position_has_one_unbound_field_every_row':True,'pandas':checks}


def parser_controls():
    b = b'drug\tresponse\n1\tPlacebo\tNo\n2\tComparator\tYes\n'
    _, known = parse_clinical(b,dual=True)
    data = b'index\tdrug\tresponse\n1\tPlacebo\tNo\n2\tComparator\tYes\n'
    r = list(csv.DictReader(io.StringIO(data.decode()),delimiter='\t'))
    proper = pd.read_csv(io.BytesIO(data),sep='\t',dtype=str).to_dict('records')
    return {'known_unlabeled_index':known,
            'rectangular_labeled_negative_matches_without_shift':proper==r}


def patient_number(x):
    m = re.fullmatch(r'(?:patient|pat)(\d+)(?:_T(?:_[MP])?)?', x, flags=re.I)
    check(m is not None,'Unrecognized source-number namespace')
    return int(m[1])


def group_tag(x):
    m = re.fullmatch(r'IPI_punch_tumor_(Pat\d+)(?:_re)?',x,flags=re.I)
    return ('IPI',patient_number(m[1])) if m else ('Liu',patient_number(x))


def canonical_tiger(r):
    v = float(r['overall survival (days)'])
    check(v.is_integer(),'Unexpected non-integer OS value in focal TIGER dataset')
    return r['Gender'],r['response'],r['vital status'],r['M Stage'],int(v)


def load_liu(raw):
    wb = openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    sh = wb['Supplemental Table 1']
    cells = sh.iter_rows(min_row=3,max_row=147,values_only=True)
    h = next(cells)
    check('OS' in h and 'BR' in h and 'Tx' in h and h[0] is None,'Wrong original supplement sheet')
    out = {}
    for r in cells:
        if not r[0] or not re.fullmatch(r'Patient\d+',str(r[0]),flags=re.I):
            continue
        x = dict(zip(h,r)); n = patient_number(x[None])
        check(n not in out,'Liu source patient keys repeat')
        check(x['gender (Male=1, Female=0)'] in (0,1) and x['dead'] in (0,1)
              and isinstance(x['OS'],int) and x[STAGE_LABEL] in (0,1,2,3),'Primary Liu field representation changed')
        t = ('Male' if x['gender (Male=1, Female=0)']==1 else 'Female',
             x['BR'],'Dead' if x['dead']==1 else 'Alive',STAGES_DF[x[STAGE_LABEL]],x['OS'])
        out[n] = (t,x['Tx'])
    check(len(out)==144,'Expected 144 original Liu patient records')
    return out


def load_van(raw):
    r = [q for q in csv_tsv(raw) if q and not q[0].startswith('#')]
    table = [dict(zip(r[0],x)) for x in r[1:]]
    out = {patient_number(x['PATIENT_ID']):x for x in table}
    check(len(out)==len(table)==110,'Expected 110 primary-archive Van Allen records')
    return out


def raw_lineage(primary, van, rows):
    by_clinical = defaultdict(list)
    for k, (t,_) in primary.items():
        by_clinical[t].append(k)
    group = defaultdict(list)
    for r in rows:
        label,n = group_tag(r['patient_name']);group[label].append((n,r))
    controls = group['Liu'];test = group['IPI']
    observed = {n for n,_ in controls}
    pairs = [(n,r,by_clinical[canonical_tiger(r)]) for n,r in test]
    check(all(len(z)==1 for _,_,z in pairs),'A tested row did not uniquely match source clinical tuple')
    check(all(n in observed for n,_ in controls),'Control cardinality check')
    primary_is_true = sum(n in primary and canonical_tiger(r)==primary[n][0] for n,r in controls)
    check(primary_is_true==len(controls),'Positive control has a numeric ID or five-field mismatch')
    linked = {z[0] for _,_,z in pairs}
    true_group_tuples = {canonical_tiger(r) for _,r in controls}
    n_exact_tuples = Counter(canonical_tiger(r) for _,r in test)
    van_checks = {
        'same_normalized_Van_Allen_index_matches':sum(n in van for n,r in test),
        'patients_on_ipilimumab':sum(van[n]['TREATMENT'].lower()=='ipilimumab' for n,r in test),
        'sex_agrees_with_Van_Allen_same_named_key':sum(van[n]['SEX'].casefold()==r['Gender'].casefold() for n,r in test),
        'approximate_OS_within_2_days_at_365_25_div_12':sum(
            abs(float(van[n]['OS_MONTHS'])*(365.25/12)-float(r['overall survival (days)']))<=2 for n,r in test
        ),
    }
    rotation = []
    for shift in range(1,len(pairs)):
        moved = pairs[shift:] + pairs[:shift]
        rotation.append(sum(n==other[2][0] for (n,_,_),other in zip(pairs,moved)))
    return {
        'total_rows':len(rows),'all_TIGER_therapy_labels':dict(Counter(r['Therapy'] for r in rows)),
        'Liu_official_public_table_total':len(primary),
        'Liu_positive_control': {'records':len(controls),'unique_source_ID_and_exact_clinical_tuple':primary_is_true,
                                 'source_therapy_names':dict(Counter(primary[n][1] for n,r in controls))},
        'IPI_TIGER_rows':len(test),
        'IPI_rows_one_unique_Liu_tuple_match':sum(len(z)==1 for _,_,z in pairs),
        'distinct_Ipi_tuples':len(n_exact_tuples),
        'IPI_tuple_repeat_multiplicities':dict(Counter(n_exact_tuples.values())),
        'distinct_Liu_patients_matched_by_IPI_clinical_tuple':len(linked),
        'IPI_sample_number_matches_the_Liu_patient_number_from_phenotype':sum(n==v[0] for n,r,v in pairs),
        'IPI_phenotype_matches_to_Liu_121_as_row_count':sum(z[0] in observed for _,_,z in pairs),
        'IPI_phenotype_matches_to_Liu_121_as_distinct_patient_count':len(linked&observed),
        'unique_IPI_clinical_tuples_repeated_inside_TIGER_Liu_121':len(set(n_exact_tuples)&true_group_tuples),
        'IPI_rows_whose_tuple_is_repeated_inside_TIGER_Liu_121':sum(
            canonical_tiger(r) in true_group_tuples for _,r in test
        ),
        'IPI_matches_by_source_therapy':dict(Counter(primary[z[0]][1] for _,_,z in pairs)),
        'IPI_cBioPortal_Van_Allen_control':van_checks,
        'nonzero_circular_shift_numeric_match_counts':dict(Counter(rotation))
    }


def figure3(src, rows):
    r = csv_tsv(src['phs-expression.tsv']); h = next(r)
    check(h[0]=='GENE_SYMBOL' and len(set(h[1:]))==153,'Expression columns do not identify 153 unique runs')
    ids = h[1:]; y = {r['sample_id']:r for r in rows}
    check(set(ids)==set(y),'Expression and clinical run keys do not match exactly')
    selected = {}
    col_fingerprints = [hashlib.sha256() for _ in ids]
    n_rows = 0
    for b in r:
        check(len(b)==len(h)+1,'Unexpected nonrectangular expression row beyond leading index')
        n_rows += 1
        for d, x in zip(col_fingerprints, b[2:]):
            d.update(x.encode('ascii')+b'\0')
        if b[1] in FIG3_GENES:
            check(b[1] not in selected,'Illustrated gene is not single-row')
            selected[b[1]]=np.asarray([float(a) for a in b[2:]])
    check(set(selected)==set(FIG3_GENES),'Missing published example gene')
    selected['CD8_expression_mean']=(selected['CD8A']+selected['CD8B'])/2
    group = np.array([group_tag(y[i]['patient_name'])[0] for i in ids])
    broad = np.array([y[i]['response_NR'] for i in ids])
    strict = np.array([y[i]['response'] for i in ids])
    res = {}
    for k, active in [('pooled_153', np.ones(len(ids),bool)), ('source_verified_PD1_Liu_121', group=='Liu')]:
        res[k] = {}
        for method,p,n in [('portal_binary_R_N', broad=='R', broad=='N'),
                           ('figure_visible_CR_PR_vs_SD_PD', np.isin(strict,['CR','PR']),np.isin(strict,['SD','PD']))]:
            pos,neg=p&active,n&active
            one={}
            for gene in ('ACP5','CD274','CD8_expression_mean'):
                a,b=selected[gene][pos],selected[gene][neg]
                test=mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True)
                auc=float(test.statistic/(len(a)*len(b)))
                one[gene]={'auc_high_as_responder':auc,'auc_reversed_score':1-auc,
                           'two_sided_rank_sum_P':float(test.pvalue)}
            res[k][method]={'R':int(pos.sum()),'N':int(neg.sum()),'genes':one}
    survival = {}
    for label, active in [('pooled_153', np.ones(len(ids),bool)), ('source_verified_PD1_Liu_121', group=='Liu')]:
        active_ids=[i for i,t in zip(ids,active) if t]
        t=np.array([int(float(y[i]['overall survival (days)'])) for i in active_ids])
        e=np.array([y[i]['vital status']=='Dead' for i in active_ids])
        x=selected['TMEM258'][active]
        g=x>np.median(x)
        survival[label]=survival_summary(t,e,g)
    check(survival['pooled_153']['low_counts_at_plot_days']==[77,60,35,11,5]
          and survival['pooled_153']['high_counts_at_plot_days']==[76,36,16,2,2],
          'Published risk table did not match the portal data')
    check(round(survival['pooled_153']['cox_Efron_high_vs_low_HR'],3)==2.734,'Published Cox HR did not match')
    return {'published_numbers_transcribed_from_Fig3A':{'ACP5_AUC':0.6444,'ACP5_P':0.0024,
                                                       'CD274_AUC':0.5295,'CD8_AUC':0.5166},
            'exact_matched_unique_expression_clinical_runs':len(ids),'expression_table_rows':n_rows,
            'distinct_published_expression_vectors':len({d.hexdigest() for d in col_fingerprints}),
            'computed':res,
            'Figure_3B_TMEM258':survival}


def survival_summary(t,e,g):
    z=v=0.
    days=sorted(set(t[e]))
    for day in days:
        n=np.count_nonzero(t>=day)
        n1=np.count_nonzero((t>=day)&g)
        d=np.count_nonzero((t==day)&e)
        d1=np.count_nonzero((t==day)&e&g)
        z+=d1-n1*d/n
        if n>1:
            v+=n1*(n-n1)*d*(n-d)/(n*n*(n-1))
    def neg(b):
        a=np.exp(b*g)
        ll=0.
        for day in days:
            j=(t==day)&e
            K=j.sum()
            risk=a[t>=day].sum()
            tied=a[j].sum()
            ll+=float(b*g[j].sum())-float(np.log(risk-tied*np.arange(K)/K).sum())
        return -ll
    f=minimize_scalar(neg,bounds=(-8,8),method='bounded')
    check(f.success,'Cox optimization failed')
    time=[0,400,800,1200,1600]
    return {'days':time,'low_counts_at_plot_days':[int(((~g)&(t>=d)).sum()) for d in time],
            'high_counts_at_plot_days':[int((g&(t>=d)).sum()) for d in time],
            'logrank_P':float(chi2.sf(z*z/v,1)), 'cox_Efron_high_vs_low_HR':float(np.exp(f.x)),
            'cox_model_likelihood_ratio_P':float(chi2.sf(2*(neg(0)-f.fun),1))}


def adjacent_longitudinal(sets):
    out={}
    for f in ('Melanoma-GSE91061.tsv','Melanoma-PRJEB23709.tsv'):
        rows=sets[f]
        by=defaultdict(Counter)
        for r in rows: by[r['patient_name']][r['Treatment']]+=1
        times=Counter(r['Treatment'] for r in rows)
        ds=Counter(' + '.join(sorted(k)) for k in by.values())
        out[f]={'specimens':len(rows),'unique_public_person_keys':len(by),
                'timing_by_specimen':dict(times),'person_timing_pattern':dict(ds)}
    return out


def document_evidence(src):
    docs = {k:ET.fromstring(src[k]) for k in ('article.xml','liu.xml','vanallen.xml','reuse-hcc.xml','reuse-crc.xml')}
    def has(doc,*atoms):
        return any(all(a.lower() in ' '.join(''.join(p.itertext()).split()).lower().replace('‐','-') for a in atoms)
                   for p in docs[doc].iter('p'))
    ch = {
        'Van_Allen_original_requires_ipilimumab_monotherapy':has('vanallen.xml','ipilimumab monotherapy','pretreatment'),
        'Liu_original_144_121_anti_PD1_before_treatment':has('liu.xml','anti-pd1','144 patients','121 patients','pre-treatment'),
        'Liu_defines_CR_PR_response_and_applies_separate_MR_label':has('liu.xml','RECIST 1.1','complete (CR)','partial responses (PR)','mixed responders (MR)'),
        'TIGER_Fig5_text_263_reports_two_therapies':has('article.xml','263 samples','anti-PD1 or anti-CTLA4'),
        'downstream_HCC_explicitly_153_anti_PD1_from_TIGER':has('reuse-hcc.xml','March 20, 2023','TIGER','involved 153 patients receiving an anti-PD-1 drug'),
        'downstream_CRC_explicitly_153_anti_PD1_from_Van_Allen_TIGER':has('reuse-crc.xml','153 melanoma patients','anti-PD-1','Van Allen','TIGER'),
    }
    check(all(ch.values()), 'A required primary-source phrase was not found')
    return ch


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path,help='Read named original snapshots from a local directory.')
    a=p.parse_args()
    src=read_sources(json.loads((ROOT/'sources.json').read_text()),a.source_dir)
    catalog=json.loads(src['tiger-immunotherapy.json'])['tabledata']
    metadata=next(r for r in catalog if r['DatasetID']=='Melanoma-phs000452')
    tables={};formats={}
    for name in sorted(n for n in src if n.startswith('Melanoma') and n.endswith('.tsv')):
        tables[name],formats[name]=parse_clinical(src[name],dual=True)
    rows=tables[MAIN]
    check('109 RNASeq samples (58 On-treatment and 51 Pre-treatment) from 65 patients'
          in src['gse91061.geo'].decode(),'Riaz original GEO cohort assertion changed')
    crossref=json.loads(src['crossref.json'])['message']
    info={'primary_document_checks':document_evidence(src),
          'Crossref_update_links': {k:crossref.get(k,[]) for k in ('update-to','updated-by')},'public_TIGER_summary_metadata':metadata,
          'row_format_tests':formats,'synthetic_parser_controls':parser_controls(),
          'lineage':raw_lineage(load_liu(src[LIU]),load_van(src[VAN]),rows),
          'Figure_3A':figure3(src,rows),
          'related_TIGER_melanoma_longitudinal_groups':adjacent_longitudinal(tables)}
    print(json.dumps(info,indent=2,ensure_ascii=False,sort_keys=True))


if __name__=='__main__':
    main()
