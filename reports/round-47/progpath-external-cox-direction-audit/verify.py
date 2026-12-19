#!/usr/bin/env python3
"""PROGPATH metadata and direction sensitivity, using only published aggregate outputs."""
from pathlib import Path
from decimal import Decimal
from fractions import Fraction
from collections import Counter,defaultdict
from io import BytesIO,StringIO
from itertools import combinations
from urllib.request import urlopen
from docx import Document
import argparse,csv,hashlib,json,re
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parent
SC=json.loads((ROOT/'sources.json').read_text())

def source(k,local):
    m=SC['inputs'][k]; d=(Path(local)/m['file']).read_bytes() if local else urlopen(m['url'],timeout=45).read()
    sha=hashlib.sha256(d).hexdigest()
    if sha!=m['sha256']: raise ValueError(f'{k}: unexpected SHA-256 {sha}')
    return d

def norm(s):
    return ' '.join(s.split())

def rows(tab):
    return [[norm(c.text) for c in r.cells] for r in tab.rows]

def normname(s):
    return s.replace('TCGS-','TCGA-')

def summ(xs):
    return dict(n_cohorts=len(xs),slides=sum(v[0] for v in xs),patients=sum(v[1] for v in xs))

def article_and_supp(xml,docx):
    er=ET.fromstring(xml)
    cap=' '.join(' '.join(x.itertext()) for x in er.findall('.//fig') if x.get('id')=='Fig1')
    fig1_footnote_patients=int(re.search(r'n\s*=\s*(42441)',cap).group(1))
    assert '17 independent datasets' in norm(cap)
    d=Document(BytesIO(docx))
    groups=defaultdict(list); sex_good=0; stages_good=0; stages_scored=0; named={}
    for row in rows(d.tables[0])[3:]:
        study=row[0]
        a,b=map(int,re.fullmatch(r'(\d+)\s*\((\d+)\)',row[1]).groups())
        sex_good+=sum(int(x) if x!='/' else 0 for x in row[3:5])==b
        if any(x!='/' for x in row[12:16]):
            stages_scored+=1
            pairs=[tuple(map(int,x.split('/'))) for x in row[12:16] if x!='/']
            stages_good+=sum(x[0] for x in pairs)==a and sum(x[1] for x in pairs)==b
        groups[study.split('-')[0]].append((a,b))
        named[study]=row
    ext=[x for g,v in groups.items() if g!='TCGA' for x in v]
    body=' '.join(er.find('body').itertext())
    assert '7374 WSIs from 4441 patients' in norm(body)
    out=dict(
        fig1b_caption_external_patients=fig1_footnote_patients,
        supp_table_1_external=summ(ext),supp_table_1_all=summ([x for vec in groups.values() for x in vec]),
        group_totals={k:summ(v) for k,v in groups.items()},
        exact_sex_sums=sex_good, exact_stage_sums_where_available=stages_good,stage_count_rows=stages_scored,
        SR_published_male=int(named['SR-CRC'][3]),SR_stage_count=[int(x.split('/')[1]) for x in named['SR-CRC'][12:16]])
    prog={}
    for row in rows(d.tables[2])[2:]:
        if row[0] not in ('TCGA-avg','CPTAC-avg','PLCO-avg','IS-avg'):
            prog[normname(row[0])]=tuple(row[4:7])
    control={}
    for i in (2,4,6,7,8):
        rr=[row for row in rows(d.tables[i-1])[2:] if normname(row[0]) in prog]
        control[f'S{i}_same_progpath_triples_as_S3']={
            'same':sum(tuple(row[-3:])==prog[normname(row[0])] for row in rr),
            'compared':len(rr)
        }
    cox={}
    for row in rows(d.tables[2])[2:]:
        if row[0] not in ('TCGA-avg','CPTAC-avg','PLCO-avg','IS-avg'):
            cox[normname(row[0])]=dict(
                Cox=dict(zip(('C','AUC','logrank'),row[1:4])),
                PROGPATH=dict(zip(('C','AUC','logrank'),row[4:7])))
    plco={k:v for k,v in cox.items() if k.startswith('PLCO-')}
    def means(m,field,fn):
        return float(sum(fn(Decimal(row[m][field])) for row in plco.values())/len(plco))
    scenarios={}
    for metric in ('C','AUC'):
        mpr=means('PROGPATH',metric,lambda x:x)
        mco=means('Cox',metric,lambda x:x)
        rank=means('Cox',metric,lambda x:Decimal(1)-x)
        reverse=means('Cox',metric,lambda x:max(x,Decimal(1)-x))
        scenarios[metric]=dict(PROGPATH=mpr,Cox_as_displayed=mco,Cox_single_uniform_reverse=rank,
            Cox_cohortwise_best_direction_posthoc=reverse,posthoc_minus_PROGPATH=reverse-mpr,
            pointwise_gap_error_bound_from_three_decimal_rounding=.001)
    comparative={
        'PLCO_table_3_cells':plco,
        'SR_table_3':cox['SR-CRC'],
        'non_PLCO_stomach_kidney_uterine_examples':{k:cox[k] for k in ['YYH-STAD','CPTAC-RCC','CPTAC-UCEC']},
        'PLCO_count_Cox_C_below_chance':sum(float(v['Cox']['C'])<.5 for v in plco.values()),
        'PLCO_Cox_complement_sensitivity':scenarios,
        'shared_PROGPATH_triple_control':control,
    }
    return out,comparative,prog

def examples(csv_bytes,readme,counts,published):
    lines=csv_bytes.decode('utf8').splitlines()
    tab=list(csv.DictReader(lines))
    assert len(tab)==len({x['patient_id'] for x in tab})==len({x['filename'] for x in tab})==423
    stages=[int(r['stage']) for r in tab]; ts=[Decimal(r['time']) for r in tab]; event=[int(r['status']) for r in tab]
    assert [stages.count(i) for i in (1,2,3,4)]==counts['SR_stage_count']
    assert sum(int(r['sex']) for r in tab)==counts['SR_published_male']
    reg=re.search(rb'sr_crc cindex_now: ([0-9.]+) pvalue: ([0-9e.-]+)',readme)
    m=Decimal(reg.group(1).decode()); p=Decimal(reg.group(2).decode())
    assert f'{m:.3f}'==published['SR-CRC'][0]
    assert f'{p:.2E}'==published['SR-CRC'][2]
    def pset(orientation,drop0=False,include_tied_censor=True):
        indexes=[i for i,t in enumerate(ts) if not drop0 or t!=0]
        out=[]
        for i,j in combinations(indexes,2):
            if ((ts[i]<ts[j] and event[i]==orientation) or
                (include_tied_censor and ts[i]==ts[j] and event[i]==orientation!=event[j])): out.append((i,j))
            if ((ts[j]<ts[i] and event[j]==orientation) or
                (include_tied_censor and ts[j]==ts[i] and event[j]==orientation!=event[i])): out.append((j,i))
        return out
    def fit_model_score_support(pairs):
        n=len(pairs)
        u=m*2*n
        tol=Decimal('0.5')*Decimal(10)**m.as_tuple().exponent*2*n
        lo,hi=u-tol,u+tol
        k=round(u)
        return dict(comparable_pairs=n, twice_scores_implied=str(u),nearest_integer=k,
            exact_at_printed_precision=lo<=k<=hi,
            implied_C_as_ratio=str(Fraction(k,2*n)) if lo<=k<=hi else None)
    pp=pset(1)
    exact=fit_model_score_support(pp)
    assert exact['exact_at_printed_precision']
    stage2=sum(2 if stages[i]>stages[j] else 1 if stages[i]==stages[j] else 0 for i,j in pp)
    stage_C=stage2/(2*len(pp))
    return dict(
        released_rows=len(tab),unique_patient_count=len({x['patient_id'] for x in tab}),
        unique_slide_count=len({x['filename'] for x in tab}),event_count=sum(event),
        zero_time_event_count=sum(e for i,e in enumerate(event) if ts[i]==0),
        stage_count=[stages.count(i) for i in (1,2,3,4)],
        README_displayed_C=str(m),README_displayed_logrank=str(p),
        pair_grid_original=exact,pair_grid_inverted_status=fit_model_score_support(pset(0)),
        pair_grid_drop_zero_time=fit_model_score_support(pset(1,drop0=True)),
        pair_grid_without_simultaneous_event_censor_pairs=fit_model_score_support(pset(1,include_tied_censor=False)),
        stage_only_no_fitting=dict(C=stage_C,twice_concordant_score=stage2,
            C_above_published_SR_transferred_Cox=stage_C-float(SC['published_SR_Cox_C']),
            C_below_published_SR_PROGPATH=float(SC['published_SR_PROGPATH_C'])-stage_C))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',help='Directory containing frozen source files')
    a=p.parse_args(); k=lambda n: source(n,a.source_dir)
    counts,cmp_,pr=article_and_supp(k('xml'),k('supplement'))
    data=examples(k('sr_csv'),k('readme'),counts,pr)
    assert float(cmp_['SR_table_3']['Cox']['C'])==SC['published_SR_Cox_C']
    assert float(cmp_['SR_table_3']['PROGPATH']['C'])==SC['published_SR_PROGPATH_C']
    dd=k('dataset_code').decode(); ev=k('evaluation_code').decode()
    assert 'df.status = 1-df.status' in dd and '(1-new_res_df.status.values).astype(bool)' in ev
    assert "res_df.groupby('patient_id')['risk'].idxmax()" in ev
    print(json.dumps({'study_denominators':counts,'direction_sensitivity':cmp_,'SR_public_control':data,
        'source_code_control':{'raw_CSV_event_value_used_by_concordance':1,'status_complement_expressions_on_route':2,
                               'multiple_slides':'maximum model risk per patient','risk_group_threshold':'cohort median'}},
          ensure_ascii=False,indent=2,sort_keys=True))
if __name__=='__main__':main()
