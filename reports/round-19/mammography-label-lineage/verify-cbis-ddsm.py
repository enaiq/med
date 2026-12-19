#!/usr/bin/env python3
"""Recompute aggregate CBIS-DDSM label, split and article Table 1 checks from public records."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from html.parser import HTMLParser
from urllib.request import Request, urlopen
import csv
import io
import json
import re

TCIA = "https://www.cancerimagingarchive.net/wp-content/uploads/"
WIKI = "https://wiki.cancerimagingarchive.net/download/attachments/22516629/"
JOURNAL = "https://castjournals.cast.org.cn/joweb/ljjydxxb/CN/1322934488413646862"
CSV_ARGS = {
    "mass_train": 1506796355038,
    "mass_test": 1506796343175,
    "calc_train": 1506796349666,
    "calc_test": 1506796343686,
}
IMG = ("image file path",)
VIEW = ("patient_id", "left or right breast", "image view")
M = "MALIGNANT"
B = "BENIGN"
BWC = "BENIGN_WITHOUT_CALLBACK"

def fetch(urls):
    for url in urls:
        for _ in range(2):
            try:
                with urlopen(Request(url, headers={'User-Agent':'Mozilla/5.0 report-replication'}), timeout=12) as r:
                    b = r.read()
                return b, {'url':url, 'bytes':len(b), 'sha256':sha256(b).hexdigest()}
            except OSError as e:
                last = e
    raise RuntimeError(f"Source request failed: {urls}") from last

def load_series(item):
    name, mtime = item
    kind, split = name.split('_',1)
    fn = kind+'_case_description_'+split+'_set.csv'
    buf, provenance=fetch([TCIA+fn, WIKI+fn+f'?version=1&modificationDate={mtime}&api=v2'])
    rows=[{k:v.strip() for k,v in r.items()} for r in csv.DictReader(io.StringIO(buf.decode('utf-8-sig')))]
    assert rows and all(r['pathology'] in (M,B,BWC) for r in rows)
    return name, rows, provenance

def group(rows, fields):
    a=defaultdict(list)
    for r in rows:
        a[tuple(r[k] for k in fields)].append(r)
    return a

def labels(rr):
    return {x['pathology'] for x in rr}

def mix(rows):
    return dict(sorted(Counter(' + '.join(sorted(labels(r))) for r in rows).items()))

def describe(rows):
    g=group(rows, IMG)
    return dict(annotation_rows=len(rows), people=len(group(rows, VIEW[:1])),
                full_image_paths=len(g), person_side_view_keys=len(group(rows, VIEW)),
                pathology_by_annotation=dict(sorted(Counter(x['pathology'] for x in rows).items())),
                pathology_combinations_by_full_image=mix(g.values()))

def confusion(high, path):
    tp=sum(x and y for x,y in zip(high,path))
    fp=sum(x and not y for x,y in zip(high,path))
    fn=sum(not x and y for x,y in zip(high,path))
    tn=sum(not x and not y for x,y in zip(high,path))
    assert tp+fp+fn+tn==len(path)
    return {'TP':tp,'FP':fp,'FN':fn,'TN':tn}

def compare(records):
    # Same-view full-size mammogram; diagnoses recorded per outlined lesion.
    a=[max(int(r['assessment']) for r in g) for g in records]
    path=[M in labels(g) for g in records]
    freq=Counter(a)
    pairs=sum(Fraction(1 if p>n else 1 if p==n else 0, 1 if p!=n else 2)
              *sum(x==p and y for x,y in zip(a,path))*sum(x==n and not y for x,y in zip(a,path))
              for p in freq for n in freq)
    q={str(t):{'positive':sum(v>=t for v in a),'negative':sum(v<t for v in a),'pathology_confusion':confusion([x>=t for x in a],path)}
           for t in range(min(a)+1,max(a)+1)}
    return {'assess_frequency':dict(sorted(freq.items())),
            'max_assessment_thresholds':q,
            'ordinal_max_assessment_AUC_vs_pathology':float(pairs/(sum(path)*(len(path)-sum(path)))),
            'any_malignant_pathology':sum(path),'negative_for_malignant_pathology':len(path)-sum(path)}

class Tables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.table=False; self.cell=None; self.rows=[]; self.cells=[]; self.tables=[]
    def handle_starttag(self, tag, attrs):
        if tag=='table':self.table=True; self.rows=[]
        if self.table and tag=='tr':self.cells=[]
        if self.table and tag in {'td','th'}:self.cell=[]
    def handle_data(self, data):
        if self.cell is not None:self.cell.append(data)
    def handle_endtag(self, tag):
        if tag in {'td','th'} and self.cell is not None:
            self.cells.append(re.sub(r'\s+', ' ', ''.join(self.cell)).strip());self.cell=None
        if tag=='tr' and self.table and self.cells:self.rows.append(self.cells)
        if tag=='table' and self.table:self.tables.append(self.rows);self.table=False

def published_tables():
    buf, prov = fetch([JOURNAL])
    html=buf.decode('utf-8')
    assert all(p in re.sub(r'\s+','',html) for p in ('1322934488413646862','227张','1365张','1362张'))
    p=Tables(); p.feed(html)
    table1={};table2={}
    for rows in p.tables:
        if rows and {'测试集','模型','AUC'}.issubset(rows[0]):
            table1={int(r[0]):{'dataset':r[1],'model':r[2],'accuracy':r[3], 'precision':r[4],
                                 'sensitivity':r[5], 'F1':r[6], 'AUC':r[7]} for r in rows[1:] if len(r)==8}
        if rows and {'方法','准确度','F1值'}.issubset(rows[0]):
            for i,r in enumerate(rows[1:]):
                if len(r)==3: table2[str(i+1)]={'method':r[0].replace(' ',''),
                    'accuracy':r[1].replace(' ',''),'F1':r[2].replace(' ','')}
    assert len(table1)==5 and len(table2)==9, [len(table1),len(table2)]
    vals=[Decimal(table1[i]['AUC']) for i in range(1,6)]
    def acc_counts(s):
        num=int(Decimal(s)*10000)
        return [[k,n] for n in range(1,215) for k in range(n+1)
                if (2*num-1)*n<=20000*k<(2*num+1)*n]
    q=[set(n for k,n in acc_counts(table2[str(i)]['accuracy'])) for i in range(4,10)]
    out={'article_HTML':prov,'Table1':table1,'Table2':table2,
         'AUC_displayed_deltas':{'fixed_model_one_WL_minus_DW':str(vals[2]-vals[1]),
                                  'DW_model_two_minus_one':str(vals[3]-vals[1]),
                                  'model_three_WL_minus_model_two_DW':str(vals[4]-vals[3]),
                                  'model_three_WL_minus_model_one_DW':str(vals[4]-vals[1])},
         'single_raw_accuracy_compatible_results_n_at_most_214':{
             str(i):acc_counts(table2[str(i)]['accuracy']) for i in range(4,10)},
         'common_raw_accuracy_denominator_capacity':{'DW':sorted(set.intersection(*q[:3])),
                                                     'WL':sorted(set.intersection(*q[3:]))}}
    return out

def main():
    with ThreadPoolExecutor(max_workers=5) as ex:
        article=ex.submit(published_tables)
        src=list(ex.map(load_series,CSV_ARGS.items()))
        P={k:r for k,r,_ in src};H={k:h for k,_,h in src}
        paper=article.result()
    mass=P['mass_train']+P['mass_test'];calc=P['calc_train']+P['calc_test']; both=mass+calc
    I=group(mass, IMG);V=group(mass, VIEW)
    assert all(len(group(r, VIEW))==1 for r in I.values())
    assert all(len(group(r, IMG))==1 for r in V.values())
    G=dict(P)
    G.update(mass=mass, calc=calc, total=both, train=P['mass_train']+P['calc_train'],test=P['mass_test']+P['calc_test'])
    pool={k:describe(r) for k,r in G.items()}
    cases={'entire_mass':compare(list(I.values())),
           'mass_views_other_than_no_callback_only':compare([r for r in I.values() if labels(r)!={BWC}]),
           'mass_views_other_than_mixed_benign_malignant':compare([r for r in I.values() if not (M in labels(r) and len(labels(r))>1)])}
    source=cases['entire_mass'];ct=source['max_assessment_thresholds']['3']['pathology_confusion']
    ksum=ct['FP']+ct['FN'];n=len(I);src_pos=source['any_malignant_pathology'];paper_pos=1365;paper_neg=227
    print(json.dumps({
        'official_CSV_sources':H,'partitions':pool,'mass_competing_label_definitions':cases,
        'aggregate_checks':{
            'published_mass_counts_benign_malignant':[paper_neg,paper_pos],
            'published_counts_match_full_mammograms':paper_pos+paper_neg==n,
            'thresholds_recreating_both_published_counts':[
                t for t,a in source["max_assessment_thresholds"].items()
                if [a['negative'],a['positive']]==[paper_neg,paper_pos]],
            'reported_minus_any_malignant_pathology':paper_pos-src_pos,
            'candidate_assessment_3_vs_pathology_disagreement':[ksum,n,ksum/n],
            'positive_fraction':{'reported':paper_pos/n,'any_malignant_pathology':src_pos/n,
                'reported_augmentation_arithmetic':paper_pos/(paper_neg*6+paper_pos),
                'hypothetical_same_augmentation_with_archive_targets':src_pos/((n-src_pos)*6+src_pos)}},
        'mass_full_images_positive_if_other_pathology_rollups':{
            panel:{kind:sum(M in labels(by[k[:len(fields)]]) for k in V)
                  for kind,fields in [('same_view',VIEW),('same_breast',VIEW[:2]),('same_person',VIEW[:1])]
                  for by in [group(rows,fields)]}
            for panel,rows in [('mass_only',mass),('all_mass_and_calc',both)]},
        'split_overlap_counts':{
           a+'/'+b:{'people':len(group(G[a],VIEW[:1]).keys() & group(G[b],VIEW[:1]).keys()),
                   'person_side_view_keys':len(group(G[a],VIEW).keys() & group(G[b],VIEW).keys())}
           for a,b in [('mass_train','mass_test'),('calc_train','calc_test'),
                       ('mass_train','calc_test'),('calc_train','mass_test'),('train','test'),('mass','calc')]},
        'published_performance':paper},
        indent=2,ensure_ascii=False,allow_nan=False))
if __name__=='__main__':
    main()
