#!/usr/bin/env python3
"""Aggregate-only reproduction of published HCCDB v2.0 Figure 6B and 6D."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import openpyxl
from scipy.stats import chi2, mannwhitneyu, spearmanr

HERE = Path(__file__).resolve().parent
PANELS_D = {
    'HCCDB-6': '.73', 'HCCDB-7': '.3', 'HCCDB-15': '.09', 'HCCDB-17': '.058',
    'HCCDB-18': '.093', 'HCCDB-19': '.14', 'HCCDB-24': '.012', 'HCCDB-25': '.048',
}
PANELS_B = {
    'B cells': 'ns', 'CD4+ T cells': '****', 'CD8+ T cells': '**',
    'Dendritic cells': '****', 'Eosinophils': '****', 'Macrophages': '****',
    'Mast cells': 'ns', 'Monocytes': '****', 'Neutrophils': '****', 'NK cells': '****',
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def get_frozen(manifest, loc):
    def one(i):
        name, d = i
        if loc is None:
            with urlopen(Request(d['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=120) as f:
                b = f.read(d['size']+1)
        else:
            b = (loc/name).read_bytes()
        require(len(b)==d['size'] and hashlib.sha256(b).hexdigest()==d['sha256'],
                f'Frozen source mismatch: {name}')
        return name,b
    with ThreadPoolExecutor(max_workers=4) as out:
        return dict(out.map(one,manifest.items()))


def rows_tsv(b):
    return list(csv.reader(io.StringIO(b.decode('utf-8-sig'),newline=''),delimiter='\t'))


def read_tsv_zip(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=z.namelist()
        require(len(names)==1 and names[0].endswith('.txt'), 'Unexpected original download container')
        return rows_tsv(z.read(names[0]))


def read_sample_table(b):
    t=read_tsv_zip(b)
    n=len(t[0]); require(all(len(r)==n for r in t),'Portal sample file is not rectangular')
    h=[q[0] for q in t]
    require(len(h)==len(set(h)) and 'SAMPLE_ID' in h and 'GEO_ID' in h,'Portal sample fields changed')
    s=[dict(zip(h,k)) for k in zip(*(q[1:] for q in t))]
    rows={x['SAMPLE_ID']:x for x in s}
    require(len(s)==len(rows),'Portal sample names repeat')
    return rows


def read_patient_table(b):
    t=read_tsv_zip(b)
    n=len(t[0]); require(all(len(r)==n for r in t),'Portal patient file is not rectangular')
    s=[dict(zip(t[0],r)) for r in t[1:]]
    idx={x['PATIENT_ID']:x for x in s}
    require(len(s)==len(idx),'Portal patient names repeat')
    return idx


def geo_metadata(b):
    d={}; entries=None
    with gzip.open(io.BytesIO(b),'rt',encoding='utf-8') as src:
        for line in src:
            if line.startswith('!series_matrix_table_begin'):
                break
            if line.startswith(('!Sample_geo_accession','!Sample_characteristics_ch1')):
                h, *cells=next(csv.reader([line],delimiter='\t'))
                if h=='!Sample_geo_accession':
                    entries=cells
                else:
                    key=cells[0].split(':')[0]
                    d[key]=[x.split(':',1)[1].strip() if ':' in x else None for x in cells]
    require(entries and len(set(entries))==len(entries),'Missing or repeated GEO sample IDs')
    require(all(len(v)==len(entries) for v in d.values()),'Partial GEO metadata')
    return entries,{key:{k:v[j] for k,v in d.items()} for j,key in enumerate(entries)}


def sheet(supp, member, row):
    w=openpyxl.load_workbook(io.BytesIO(supp.read(member)),read_only=True,data_only=True)
    return list(w.active.iter_rows(min_row=row,values_only=True))


def decimal_or_zero(value):
    return int(value) if isinstance(value,(float,int)) else 0


def table_s1_and_live(supp, live):
    table=sheet(supp,'Table S1-done.xlsx',2)
    h=table[0]
    records=[dict(zip(h,r)) for r in table[1:] if r and str(r[0]).startswith('HCCDB')]
    ids={r['Dataset ID']:r for r in records}
    require(len(records)==len(ids)==26,'Table S1 dataset count differs')
    af='No. of adjacent tissue samples'; hf='No. of HCC samples'; mf='No. of other normal tissue samples'
    numeric=tuple(sum(decimal_or_zero(b.get(k)) for b in records) for k in (af,hf))
    tissue_extra=Counter()
    for r in records:
        for k,c in re.findall(r'(Healthy|Cirrhotic) (\d+)',str(r.get(mf))):
            tissue_extra[k]+=int(c)
    share=defaultdict(list)
    for r in records:share[r['Source']].append(r['Dataset ID'])
    grouped={k:v for k,v in share.items() if len(v)>1}
    paired=sum((decimal_or_zero(r[af])>0 and decimal_or_zero(r[hf])>0) for r in records)
    require(grouped=={'GSE76427':['HCCDB17','HCCDB24']},'S1 stable source membership changed')
    require([ids[j][af] for j in grouped['GSE76427']]==[52,52]
            and [ids[j][hf] for j in grouped['GSE76427']]==[115,115],'Source repeat does not cover the full release')
    live_rows=json.loads(live)['result']
    chart_rows=[r for r in live_rows if r['dataset']!='Summary']
    compared={k:[w['dataset'] for w in chart_rows if w['source']==k] for k in ('GSE76427','GSE109211')}
    return ({
        'table_S1_archive_rows':len(ids),'table_S1_distinct_stated_source_names':len(share),
        'recorded_tumor_and_adjacent_dataset_slots':paired,'duplicate_accession_slots':grouped,
        'archived_tissue_count':{'adjacent':numeric[0],'HCC':numeric[1],**tissue_extra},
        'archive_sum_tissue_records':sum(numeric)+sum(tissue_extra.values()),
        'archive_records_after_counting_one_full_GSE76427_copy':sum(numeric)+sum(tissue_extra.values())-167,
        'live_download_list_dataset_rows':len(chart_rows),
        'live_download_list_focal_slots':compared,
        'current_live_counts_and_platform_for_focal':{
            r['dataset']:{x:r[x] for x in ('platform','adjacentNum','hccNum','metaDiff','sampleInformation','patientInformation')}
            for r in chart_rows if r['dataset'] in ('HCCDB17','HCCDB24','HCCDB28')},
    }, ids)


def wilcox(a,b):
    z=mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True)
    return float(z.pvalue)


def stars(p):
    for cutoff,l in ((1e-4,'****'),(.001,'***'),(.01,'**'),(.05,'*')):
        if p<cutoff: return l
    return 'ns'


def sorafenib(src, groups):
    _,g=geo_metadata(src['gse109211-matrix.gz'])
    samples=read_sample_table(src['HCCDB28-sampleInformation.zip'])
    pts=read_patient_table(src['HCCDB28-patientInformation.zip'])
    s9={v['Sample ID']:v for v in groups['HCCDB-28']}
    require(len(samples)==len(s9)==139 and set(samples)==set(s9),
            'HCCDB28 published S9 does not join its public sample index')
    g0={s['GEO_ID'] for s in samples.values()}
    require(len(g0)==len(samples) and g0.issubset(g),'HCCDB28 GEO IDs failed one-to-one join')
    counts=Counter()
    arm={'Placebo':'Plac','Sorafenib':'Sor'}
    for row in samples.values():
        x=g[row['GEO_ID']]; p=pts[row['PATIENT_ID']]
        require(x['outcome']==p['Outcome']==row['OUTCOME'] and
                x['treatment']==arm[row['TREATMENT']] and p['Treatment']==row['TREATMENT'],
                'HCCDB28 clinical outcome/arm does not agree across all three original inputs')
        counts[row['TREATMENT'],row['OUTCOME']]+=1
    by_case={}
    for k in ('Both','Sorafenib','Placebo'):
        included=[id for id,row in samples.items() if k=='Both' or row['TREATMENT']==k]
        hi=[id for id in included if samples[id]['OUTCOME']=='responder']
        lo=[id for id in included if samples[id]['OUTCOME']=='non-responder']
        vals={}
        for key in PANELS_B:
            ra=[s9[id][key] for id in hi]
            nr=[s9[id][key] for id in lo]
            p=wilcox(ra,nr)
            vals[key]={'P':p,'stars':stars(p),'published_stars':PANELS_B[key],
                       'responder_median':float(np.median(ra)), 'non_responder_median':float(np.median(nr))}
        by_case[k]={'groups':{'signature_label_responder':len(hi),'signature_label_nonresponder':len(lo)},
                    'matches_published_stars':sum(v['stars']==v['published_stars'] for v in vals.values()),
                    'by_immune_score':vals}
    require(by_case['Both']['matches_published_stars']==len(PANELS_B),'Published panel B stars did not reproduce')
    return {
        'GEO_arm_by_signature_label':dict(sorted((f'{t} / {o}',v) for (t,o),v in
                       Counter((r['treatment'],r['outcome']) for r in g.values()).items())),
        'HCCDB28_arm_by_signature_label':dict(sorted((f'{t} / {o}',v) for (t,o),v in counts.items())),
        'unique_GEO_S9_public_sample_and_patient_arm_outcome_matches':len(g0),
        'GEO_records_outside_HCCDB28':dict(Counter(f"{g[i]['treatment']} / {g[i]['outcome']}" for i in set(g)-g0)),
        'comparisons':by_case,
    }


def log_rank(t,e,high):
    obs=ex=var=0.
    for d in sorted(set(t[e])):
        risk=t>=d; dead=(t==d)&e
        n=int(risk.sum()); k=int((risk&high).sum()); m=int(dead.sum())
        obs+=int((dead&high).sum()); ex+=m*k/n
        if n>1:
            var+=m*(n-m)*k*(n-k)/(n*n*(n-1))
    return float(chi2.sf((obs-ex)**2/var,1))


def sc_keys(row):
    return row['BCLC Stage'],row['OS'],row['OS status']


def suffix(value):
    m=re.fullmatch(r'HCCDB-\d+\.S(\d+)',value)
    require(m is not None,'Unexpected public S9 row key')
    return int(m[1])


def clinical_corresponds(row,g):
    return g['tissue']=='primary hepatocellular carcinoma tumor' and g['duryears_os'] not in (None,'NA') and (
        str(row['BCLC Stage'])==str(g['bclc_staging'])
        and row['OS status']=={'0':'Alive','1':'Dead'}.get(g['event_os'])
        and abs(float(row['OS'])-12*float(g['duryears_os']))<=0.006
    )


def survival(src, groups, paper_ids, immune):
    seq,g=geo_metadata(src['gse76427-matrix.gz'])
    src24=read_sample_table(src['HCCDB24-sampleInformation.zip'])
    ps24=read_patient_table(src['HCCDB24-patientInformation.zip'])
    ids={x['GEO_ID'] for x in src24.values()}
    require(ids==set(seq) and len(ids)==len(src24)==167,'HCCDB24 does not match the full original GEO matrix')
    require(all(g[r['GEO_ID']]['tissue']==('primary hepatocellular carcinoma tumor' if r['TYPE']=='HCC'
                else 'adjacent non-tumor liver tissue') for r in src24.values()),'HCCDB24 published tissue label changed')
    require(len(ps24)==len({r['PATIENT_ID'] for r in src24.values()})==115
            and set(ps24)=={r['PATIENT_ID'] for r in src24.values()},'Count of official people changed')
    one={suffix(r['Sample ID']):r for r in groups['HCCDB-17']}
    two={suffix(r['Sample ID']):r for r in groups['HCCDB-24']}
    require(len(one)==len(two)==107 and set(one)==set(two),'Joint HCCDB17/24 S9 suffix coverage differs')
    ordered=sorted(one)
    by_a=np.array([[float(one[i][k]) for k in immune] for i in ordered])
    by_b=np.array([[float(two[i][k]) for k in immune] for i in ordered])
    confirm=sum(sc_keys(one[i])==sc_keys(two[i]) for i in ordered)
    original=[]
    for i in ordered:
        s=src24[two[i]['Sample ID']]
        original.append(clinical_corresponds(two[i],g[s['GEO_ID']]))
    require(confirm==sum(original)==107,'S9 matched clinical outcomes did not reproduce')
    compare={
        'S9_suffix_matches':len(ordered),
        'same_BCLC_OS_months_and_censoring_joint':confirm,
        'confirmed_HCCDB24_GEO_metadata_through_public_ZIP':sum(original),
        'GEO_time_years_to_S9_months_multiplier':12,
        'control_GEO_positional_mapping_shift_plus_one':sum(clinical_corresponds(two[i],g[seq[i]]) for i in ordered),
        'current_HCCDB24_full_unique_GEO_specimens_and_tissue_matches':len(ids),
        'current_HCCDB24_patients_in_sample_and_patient_tables':len(ps24),
        'same_numeric_xCell_score_cells_exact':int(np.sum(by_a==by_b)),
        'total_compared_xCell_score_cells':int(by_a.size),
        'xCell_column_spearman_minimum':float(min(spearmanr(p,q).statistic for p,q in zip(by_a.T,by_b.T))),
        'xCell_column_spearman_median':float(np.median([spearmanr(p,q).statistic for p,q in zip(by_a.T,by_b.T)])),
    }
    res={}; medgroup={}
    for k, pub in PANELS_D.items():
        rows=groups[k]
        t=np.array([float(z['OS']) for z in rows])
        e=np.array([z['OS status']=='Dead' for z in rows])
        x=np.array([float(z['CD8+ T cells']) for z in rows])
        mid=float(np.median(x)); high=x>mid
        p=log_rank(t,e,high)
        medgroup[k]={suffix(v['Sample ID']):(bool(y),bool(j)) for v,y,j in zip(rows,high,e)}
        res[k]={'n':len(rows),'N_low':int((~high).sum()),'N_high':int(high.sum()),
                'events':int(e.sum()),'CD8_median_threshold':mid,'logrank_2sided_P':p,
                'p_transcribed_published':float(pub),'study_source':paper_ids[k.replace('-','')]['Source']}
        require(round(p,len(pub.split('.')[-1]))==float(pub),f'Published Fig.6D does not replay: {k}')
    u=medgroup['HCCDB-17']; v=medgroup['HCCDB-24']
    flips=Counter(); deaths=Counter()
    for i in ordered:
        a, d = u[i]; b, w=v[i]
        require(d==w,'Matched same clinical event should agree')
        key=f'{"High" if a else "Low"} to {"High" if b else "Low"}'
        flips[key]+=1
        if d: deaths[key]+=1
    return {'published_panels':res,'exact_reproduced_published_P':len(res),
            'distinct_source_accessions':len({u['study_source'] for u in res.values()}),
            'duplicated_cohort_pair':compare,'HCCDB17_to_24_group_switch_counts':dict(flips),
            'HCCDB17_to_24_group_switch_count_among_events':dict(deaths)}


def document_checks(src):
    q={key:ET.fromstring(src[key]) for key in ('hcc2.xml','hcc1.xml','pinyol.xml','grinchuk.xml')}
    def has(n,*words):
        return any(all(k.lower() in ' '.join(''.join(p.itertext()).split()).lower() for k in words)
                   for p in q[n].iter('p'))
    tab=[' '.join(''.join(t.itertext()).split())
         for t in q['hcc1.xml'].iter('tr')]
    ans={
        'v1_Table1_HCCDB17_explicitly_names_the_full_GSE76427_cohort':any(
            all(x in r for x in ('HCCDB17','GSE76427','52','115')) for r in tab
        ),
        'HCCDB_original_26_and_5573':has('hcc2.xml','5573','26 hcc datasets'),
        'HCCDB_original_communicates_sorafenib_response_comparison':has('hcc2.xml','hccdb28','responded to sorafenib','figure 6b'),
        'Pinyol_source_groups_derived_from_146_gene_expression_signature':has(
            'pinyol.xml','67 sorafenib-treated','73 placebo-treated','146-gene','42/140'),
        'Grinchuk_original_115_primary_52_adjacent':has('grinchuk.xml','115 PT','52 AT samples'),
    }
    require(all(ans.values()),'A published document checkpoint was not present')
    return ans


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path,help='Read the original public files from a local folder.')
    opt=p.parse_args()
    d=get_frozen(json.loads((HERE/'sources.json').read_text()),opt.source_dir)
    sup=zipfile.ZipFile(io.BytesIO(d['hcc2supp.zip']))
    q, ids=table_s1_and_live(sup,d['hcc-catalog.json'])
    s9=sheet(sup,'Table S9-done.xlsx',2); header,*rows=s9
    gr=defaultdict(list)
    for r in rows:
        if r[0] is not None and isinstance(r[1],str) and r[1].startswith('HCCDB-'):
            gr[r[1]].append(dict(zip(header,r)))
    result={
        'primary_publication_checks':document_checks(d),
        'crossref_update_links': {k:json.loads(d['crossref.json'])['message'].get(k,[]) for k in ('update-to','updated-by')},
        'archive_and_live_catalogue':q,
        'published_Figure6D_survival_replay':survival(d,gr,ids,header[7:45]),
        'published_Figure6B_sorafenib_label_replay':sorafenib(d,gr),
    }
    print(json.dumps(result,indent=2,ensure_ascii=False,sort_keys=True))


if __name__=='__main__':
    main()
