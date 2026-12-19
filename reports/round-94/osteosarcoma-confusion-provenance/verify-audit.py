#!/usr/bin/env python3
"""Public osteosarcoma source audit. All printed data are aggregate; no record keys."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from io import StringIO
import json
from math import ceil, comb
from pathlib import Path
import re
from xml.etree import ElementTree

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'source-links.json').read_text())
F=json.loads((HERE/'printed-values.json').read_text())
Q=Decimal

def fmt(x, places=2):
    return str(x.quantize(Q(1).scaleb(-places),rounding=ROUND_HALF_UP))

def ratio(x,y):
    return round(x/y,10)

def countinfo(z):
    rows=[sum(r) for r in z]
    cols=[sum(c) for c in zip(*z)]
    total=sum(rows)
    trace=sum(z[i][i] for i in range(len(z)))
    return {'row_totals':rows,'column_totals':cols,'total':total,'diagonal_total':trace,
            'diagonal_fraction_if_taken_as_counts':ratio(trace,total)}

def caption_donor_groups(b):
    z=list(csv.DictReader(StringIO(b.decode('utf-8-sig'))))
    names=[]
    donors=defaultdict(Counter)
    all_labels=Counter()
    for r in z:
        m=re.fullmatch(r'((?:Case\s+|P)\d+)\s+(.+?)-(\d+)-(\d+)',r['image.name'])
        assert m
        all_labels[r['classification']]+=1
        donors[m[1]][r['classification']]+=1
        names.append(r['image.name'])
    assert len(set(names))==len(z)==1144 and len(donors)==4
    classes=['Non-Tumor','Non-Viable-Tumor','Viable','viable: non-viable']
    return [all_labels[c] for c in classes],[[v[c] for c in classes] for v in donors.values()]

def archive_overlap_bound(donors,test,val_max):
    # If a donor is absent from training, all its tiles lie in test or validation.
    # Optimize over all subsets of source groups excluded from training, allowing
    # all compatible assignments of test labels and the given maximum val size.
    subsets=[]
    for nn in range(len(donors)+1):
        for ss in combinations(donors,nn):
            tally=[sum(d[k] for d in ss) for k in range(len(test))]
            best=sum(min(e,t) for e,t in zip(tally,test))
            if sum(tally)-best<=val_max:
                subsets.append((nn,best))
    best=max(n for _,n in subsets)
    return {'test_rows':sum(test),'validation_rows_upper_bound':val_max,
            'max_test_tiles_from_donors_absent_in_train':best,
            'min_test_tiles_from_donors_present_in_train':sum(test)-best,
            'max_donors_wholly_absent_in_train':max(k for k,_ in subsets)}

def borji(counts,donors):
    x=F['borji']
    n=[ceil(c*Q(x['nominal_test_fraction'])) for c in counts]
    floor=[int(c*Q(x['nominal_test_fraction'])) for c in counts]
    a=[[Q(k) for k in row] for row in x['figure7']]
    recall=Q(x['hybrid_test_recall'])
    acc=Q(x['model_test_accuracy'][0])
    r=[[fmt(m*recall if j==i else m*(1-recall)/3) for j in range(4)] for i,m in enumerate(n)]
    matches=sum(g==a for u,v in zip(r,x['figure7']) for g,a in zip(u,v))
    def ident(z):
        return sum(fmt(n[i]*z if i==j else n[i]*(1-z)/3)==x['figure7'][i][j] for i,j in product(range(4),repeat=2))
    lower,upper=Q(0),Q(1)
    k=Q('.005')
    for i,j in product(range(4),repeat=2):
        v=a[i][j]
        interval=[(v-k)/n[i],(v+k)/n[i]] if i==j else [1-(v+k)*3/n[i],1-(v-k)*3/n[i]]
        lower=max(lower,interval[0]);upper=min(upper,interval[1])
    assert lower<recall<upper and matches==16 and ident(acc)<16
    big=[x['figure'+str(i)] for i in (8,9,10)]
    fixed=[(i,j) for i,j in product(range(4),repeat=2) if len({z[i][j] for z in big})==1]
    pairing=[1,0,1,2]
    assert len(fixed)==8 and all(z[0][1]==-13 for z in big)
    assert [big[0][i][i]+big[0][i][j] for i,j in enumerate(pairing)]==floor
    i_f7={
        'printed_total':fmt(sum(sum(row) for row in a),2),
        'printed_diagonal_total':fmt(sum(a[i][i] for i in range(4)),2),
        'printed_row_totals':[fmt(sum(row),2) for row in a],
        'pooled_diagonal_fraction':fmt(sum(a[i][i] for i in range(4))/sum(sum(row) for row in a),8),
        'class_support_from_ceil':n,'nominal_quarter_size':sum(counts)//4,
        'uniform_recall_template_matching_cells':matches,
        'uniform_accuracy_template_matching_cells':ident(acc),
        'template_parameter_interval_rounding_enclosure':[fmt(lower,12),fmt(upper,12)],
        'integer_correct_count_for_table5_accuracy_n_286_or_287':{
            str(n):[k for k in range(n+1) if fmt(Q(k)/n,4)==fmt(acc,4)]
            for n in (286,287)}}
    return {'figure7':i_f7,
            'figures8_to_10':[
                {**countinfo(z),'figure':i,'negative_cells':sum(v<0 for r in z for v in r),
                 'largest_cell':max(v for r in z for v in r)}
                for i,z in zip((8,9,10),big)],
            'identical_cells_across_figures8_to_10':len(fixed),
            'paired_fixed_cells_row_sum':floor,
            'clinical_donor_overlap_conditional_bounds':[
                archive_overlap_bound(donors,t,v) for t,v in [(n,172),([134,66,73,13],172),(n,173)]]}

def rows(root, table):
    x=root.find(f'.//table-wrap[@id="{table}"]/table/tbody')
    return [[' '.join(' '.join(td.itertext()).split()) for td in tr] for tr in x.findall('tr')]

def matched(n,literal,factor=1,digits=4):
    q=[int((Q(x)*n/factor).to_integral_value(rounding=ROUND_HALF_UP)) for x in literal]
    if sum(q)!=n: return None
    if any(Q(fmt(Q(factor)*i/n,digits))!=Q(x) for i,x in zip(q,literal)):return None
    return q

def cq(b):
    root=ElementTree.fromstring(b)
    ss=rows(root,'T3'); rk=rows(root,'T5')
    d=[ss[9:12],ss[12:16],ss[16:20]]
    # Original table row order; first category name repeats the section name.
    assert [r[-3] for r in d[0]]==['necrosis','No necrosis','non-tumor']
    assert [(int(x[-2]),int(x[-1])) for x in d[0]]==[(1248,101),(244,22),(420,86)]
    t=' '.join(' '.join(root.itertext()).split())
    assert '1,248 non-necrotic samples and 244 necrotic samples' in t
    assert 'the test set included 101 non-necrotic and 22 necrotic samples' in t
    assert 'statistical analysis was performed on both training and test datasets' in t
    bases=[[rk[i] for i in ids] for ids in (range(3),range(3,7),range(7,11))]
    y={}
    for j,section in enumerate(('necrosis','overall_subtypes','localized_subtypes')):
        f=F['chongqing']['figure6'][j]
        base=bases[j]
        r3=d[j]
        train,test=[sum(int(row[k]) for row in r3) for k in (-2,-1)]
        values=[row[(2 if i==0 else 1):][:5] for i,row in enumerate(base)]
        weights=[int(row[0]) for row in values]
        expected=[[int(k) for k in v[1:]] for v in values]
        counts=[matched(n,l) for n,l in zip(weights,f)]
        assert all(counts)
        rv=countinfo(counts)
        margin=[]
        for i,count in enumerate(counts):
            tp=count[i];fp=rv['column_totals'][i]-tp;fn=sum(count)-tp;tn=rv['total']-tp-fp-fn
            margin.append([tp,fp,fn,tn])
        assert expected==margin
        lows=[next(n for n in range(1,s+1) if matched(n,row)) for s,row in zip(weights,f)]
        y[section]={'Table3_training':train,'Table3_testing':test,'Table3_sum':train+test,
                    'Table5_from_Figure6':rv,'Figure6_supported_min_row_n_under_integer_rounding':lows,
                    'number_of_matching_one_vs_rest_counts':4*len(counts)}
    # Table 3 with prose assignment; compare same named classes, not order of printed rows.
    y['necrosis']['Table3_reordered_totals_prose_semantics_vs_results_delta']=[
        y['necrosis']['Table5_from_Figure6']['row_totals'][i]-sum(int(v) for v in d[0][j][-2:])
        for i,j in enumerate((1,0,2))]
    f7=F['chongqing']['figure7']
    nq=F['chongqing']['local_report_counts_three_types']
    w=[]
    for panel in f7:
        c=[matched(n,r,100,2) for n,r in zip(nq,panel)]
        z=countinfo(c)
        w.append(z)
    delta=w[1]['diagonal_total']-w[0]['diagonal_total']
    m=[60-z['diagonal_total'] for z in w]
    p=[]
    for both in range(min(m)+1):
        b0,b1=m[0]-both,m[1]-both
        p.append(min(1,2*sum(comb(b0+b1,i) for i in range(min(b0,b1)+1))/2**(b0+b1)))
    return {'panels_6':y,'panels_7':w,
            'Figure7_gain_patient_accuracy_pp':ratio(delta*100,60),
            'Hypothetical_paired_McNemar_P_range_from_margins': [min(p),max(p)]}

def main(cache):
    source={}
    for name,s in S['files'].items():
        b=(cache/name).read_bytes()
        assert sha256(b).hexdigest()==s['sha256'],name
        source[name]=b
    counts,donors=caption_donor_groups(source['tcia-features.csv'])
    assert counts==[536,263,292,53]
    hu=F['huang_sensors']
    three=[[a,b,c+d] for a,b,c,d in donors]
    assert [a+b for a,b in zip(hu['train'],hu['test'])]==[sum(j) for j in zip(*three)]
    return {
        'TCIA':{'classes_NT_NVT_VT_mixed':counts,'source_groups':len(donors),'patches':sum(counts)},
        'Borji':borji(counts,donors),
        'Chongqing':cq(source['chongqing.xml']),
        'Huang_and_Arunachalam_three_class_hypothetical_bounds_at_reported_margins':
            archive_overlap_bound(three,hu['test'],0)
    }

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    print(json.dumps(main(p.parse_args().cache),indent=2,sort_keys=True))
