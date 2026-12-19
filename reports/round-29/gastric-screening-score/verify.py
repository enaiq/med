#!/usr/bin/env python3
"""Check gastric-cancer screening aggregate scores against article and appendix originals."""
from argparse import ArgumentParser
from collections import defaultdict
from decimal import Decimal as Dec,ROUND_HALF_UP
from itertools import product
from math import sqrt
from pathlib import Path
from statistics import NormalDist
import hashlib,json,re,subprocess,xml.etree.ElementTree as ET
HERE=Path(__file__).resolve().parent
def data(n):return json.loads((HERE/n).read_text())
def output(o):print(json.dumps(o,ensure_ascii=False,indent=2,sort_keys=True))
def tx(e):return ' '.join(' '.join(e.itertext()).split())
def tight(s):return re.sub(r'\s+','',s)
def rows(e,id):return [[tx(c) for c in r] for r in e.find('.//table-wrap[@id="'+id+'"]').iter('tr')]
def pdf(f,a=None,b=None):
    op=[] if a is None else ['-f',str(a),'-l',str(b or a)]
    return subprocess.check_output(['pdftotext','-q',*op,'-layout',str(f),'-'],text=True)
def num(s):return int(re.match(r'[\d,]+',s)[0].replace(',',''))
def pct(x,y):return 100*x/y
def rounded(x,y,d):return str((100*Dec(x)/Dec(y)).quantize(Dec(1).scaleb(-d),rounding=ROUND_HALF_UP))

def native(raw):
    from lxml import html
    for record in data('sources.json')['files']:
        buf=(raw/record['file']).read_bytes()
        if record['stable_object']:assert len(buf)==record['bytes'] and hashlib.sha256(buf).hexdigest()==record['sha256'],record['file']
    native1=ET.parse(raw/'cai-2019.xml')
    published=pdf(raw/'cai-2019.pdf',9)
    shi=html.fromstring((raw/'shanghai-consensus-2017.html').read_bytes())
    src5=[]
    for tbl in shi.xpath('//table'):
        rs=[[tx(c) for c in row] for row in tbl.xpath('.//tr')]
        if rs[0]==['变量名称','分类','分值']:
            rule={}
            k=None
            for label,bin,score in rs[1:]:
                if label: k=label.replace(' ','')
                rule.setdefault(k,[]).append((bin,int(score)))
            src5.append(rule)
    assert len(src5)==2 and src5[0]==src5[1]
    sx5=['年龄(岁)','性别','HP抗体','PGR','G-17(pmol/L)']
    w5={k:[v[1] for v in src5[0][j]] for k,j in zip(('age','sex','antibody','pgr','g17'),sx5)}
    t2=rows(native1,'T2')
    w7={}
    m={'Age, years':'age','Sex':'sex','Pickled food':'pickled','Fried food':'fried',
       'Anti- H. pylori IgG, EIU':'antibody','PG I/II ratio':'pgr','G-17, pmol/L':'g17'}
    for row in t2[1:]:
        if row[0] in m: g=m[row[0]]; w7[g]=[]
        else:w7[g].append(int(row[-1]))
    assert set(w7)==set(w5)|{'pickled','fried'}
    weights={'shanghai_five':w5,'gut_seven':w7}

    s4=rows(native1,'T4')
    gr={}
    strata={}
    for line in s4[1:]:
        a,n,k,tag,ng,kg,_=line
        if 'cohort' in a:
            g=a.split()[0].lower()
            gr[g]=[]
            strata[g]={'all':[num(ng),num(kg)]}
        else:
            gr[g].append([int(a),num(n),num(k)])
            if tag:strata[g][tag.split()[0].lower()]=[num(ng),num(kg)]
    body=' '.join(tx(q) for q in native1.findall('.//body'))
    m1=re.search(r'Early GC was detected in (\d+), (\d+) and (\d+) individuals at low, medium and high risk',body)
    m2=re.search(r'(\d+\.\d+)% were in early stage \(the proportion of cases with early GC in these categories accounted for (\d+\.\d+)%',body)
    assert m1 and m2 and 'any missing data' in body
    claim=rows(native1,'T5')[1]
    t5=next(x for x in native1.findall('.//table-wrap') if x.get('id')=='T5')
    assert 'validation cohort' in tx(t5.find('caption'))
    assert 'Comparison between the prediction rule and alternative prediction methods in the validation cohort' in ' '.join(published.split())
    assert re.search(r'This study.*0\.757 \(0\.729 to 0\.786\)',published)
    t3=rows(native1,'T3')
    sel={r[0]:r for r in t3 if r[0] in {'AUC','Calibration (p value)','Calibration in the large (p value)','Sensitivity (%)','Specificity (%)'}}
    assert len(sel)==5
    t3report={j:{k:r[i+1] for k,r in sel.items()} for i,j in enumerate(('derivation','validation'))}
    s8=pdf(raw/'cai-2019-supp.pdf',9)
    sc={}
    for tag in ('1','2'):
        l=next(r for r in s8.splitlines() if re.search(r'Model '+tag+r'\s+Age, sex,',r))
        vals=re.findall(r'(\d\.\d+)',l)
        assert len(vals)>=4
        sc[f'model_{tag}']=dict(auc_and_ci=vals[:3],calibration_p=vals[3])
    mcall=re.search(r'good calibration \((\d\.\d+)\)',body)
    assert mcall and mcall[1]=='0.629'
    assert '70.8% of individuals with GC and 70.3% of those with early GC among all participants' in tx(native1.getroot())

    cpdf=pdf(raw/'cn-consensus-score-2023.pdf',6)
    assert '17~32' in cpdf and '中华消化外科杂志' in cpdf and '推荐' in cpdf
    assert '2023' in pdf(raw/'cn-consensus-score-2023.pdf',1)
    assert tight('17~32') in tight(pdf(raw/'nanjing-report-2024.pdf',1)) or re.search(r'17[~～]32',pdf(raw/'nanjing-report-2024.pdf',1))
    leftwind=cpdf.splitlines()
    for lab,point in (('40~49',0),('50~59',5),('60~69',6),('>69',10),('女性',0),('男性',4),
                  ('≥3.89',0),('<3.89',3),('<1.50',0),('1.50~5.70',3),('>5.70',5)):
        assert any(re.match(r'^\s*'+re.escape(lab)+r'\s+'+str(point)+r'(?:\s|$)',l) for l in leftwind),(lab,point)

    wz=ET.parse(raw/'wenzhou-2022.xml')
    wb=tx(wz.find('.//body'))
    assert 'comprised five variables' in wb and 'scores ranging from 0 to 25' in wb
    assert '1.2%, 4.4% and 12.3%' in wb
    wzfull=rows(wz,'Tab2'); wzr=[]; wzstr={}
    for a,n,k,*vals in wzfull[1:]:
        if a.isdigit():wzr.append([int(a),num(n),num(k)])
        else:wzstr[a.split('-')[0].lower()]=[num(n),num(k)]
    out_wz3=rows(wz,'Tab3')
    wz_early={r[0].split('-')[0].lower():num(r[2]) for r in out_wz3[1:]}
    assert '17–23' in tx(wz.find('.//abstract')) and '0.79' in tx(wz.find('.//abstract'))
    anhui=pdf(raw/'anhui-2023.pdf',3,5)
    assert re.search(r'AUC[\s：]*0[.．]\s*62 vs 0[.．]\s*76',anhui)
    assert re.search(r'京都胃炎胃癌风险评估\s+72[.．]\s*6',anhui)
    native_guideline=ET.parse(raw/'cn-guidance-2024.xml')
    assert 'Li et al' in tx(native_guideline.find('.//body')) and '10.1136/gutjnl-2018-317556' in tx(native_guideline.getroot())
    tp={
     'points':weights,
     'cohorts_rank_table4':gr,
     'cai_strata_table4':strata,
     'cai_derivation_early_counts':list(map(int,m1.groups())),
     'cai_validation_early_printed_percent':[m2[1],m2[2]],
     'cai_table5_as_labelled_validation_auc_ci': re.findall(r'0\.\d+',claim[3]),
     'cai_table3':t3report,
     'cai_s8':sc,
     'cai_discussion_calibration':mcall[1],
     'consensus_2023_printed_high_limits':[17,32],
     'wenzhou_rank_table2':wzr,
     'wenzhou_strata_table2':wzstr,
     'wenzhou_strata_early_table3':wz_early,
     'wenzhou_intro_printed_range':[0,25],
     'wenzhou_original_run_range':[0,23],
     'anhui_discussion_two_auc':['0.62','0.76']
    }
    return tp

def delong(rows):
    a=[(i,m,n-m) for i,n,m in sorted(rows)]
    m=sum(p for i,p,q in a)
    n=sum(q for i,p,q in a)
    v=[(sum(q0 for j,k0,q0 in a if j<i)+.5*q)/n for i,p,q in a]
    w=[(sum(p0 for j,p0,q0 in a if j>i)+.5*p)/m for i,p,q in a]
    twice_concord=sum(p*(2*sum(q0 for j,k0,q0 in a if j<i)+q) for i,p,q in a)
    auc=twice_concord/(2*m*n)
    var=sum(p*(vi-auc)**2 for (i,p,q),vi in zip(a,v))/(m*(m-1))+sum(q*(wi-auc)**2 for (i,p,q),wi in zip(a,w))/(n*(n-1))
    z=NormalDist().inv_cdf(.975)
    c=[auc,auc-z*sqrt(var),auc+z*sqrt(var)]
    return {'positive_n':m,'negative_n':n,'pos_neg_pairs':m*n,'twice_tie_adjusted_concordance':twice_concord,
         'auc_wald_ci':[f'{x:.9f}' for x in c],'auc_ci_rounded_3_dp':[f'{x:.3f}' for x in c],'delong_se':f'{sqrt(var):.9f}'}

def pred(rows,cut):
    nm=int(sum(k for i,n,k in rows if i>=cut)); nn=int(sum(n for i,n,k in rows if i>=cut))
    p=sum(k for i,n,k in rows); t=sum(n for i,n,k in rows)
    tn=t-nn-(p-nm)
    return {'n':t,'positive_n':p,'test_positive_n':nn,'tp':nm,'tn':tn,'fn':p-nm,'fp':nn-nm,
            'sensitivity':rounded(nm,p,3),'specificity':rounded(tn,t-p,3),
            'fraction_screened_out':rounded(t-nn,t,3)}
def scorecats(score):return 0 if score<12 else 1 if score<17 else 2
def switch(weights):
    five=weights['shanghai_five']; seven=weights['gut_seven']
    dims=['age','sex','antibody','pgr','g17','pickled','fried']
    h=defaultdict(int); flips={}
    for i in product(*[range(len(seven[k])) for k in dims]):
        a=sum(five[k][j] for k,j in zip(dims,i) if k in five)
        b=sum(seven[k][j] for k,j in zip(dims,i))
        aa,bb=scorecats(a),scorecats(b)
        h[f'{aa}->{bb}']+=1
        if aa!=bb and f'{aa}->{bb}' not in flips:flips[f'{aa}->{bb}']={'stratum_category_indices':dict(zip(dims,i)),'points':[a,b]}
    return {'total_constructed_input_combinations':sum(h.values()),'class_map':dict(h),'transition_examples':flips,
     'max_printed_rule_five':sum(max(v) for v in five.values()),'max_printed_rule_seven':sum(max(v) for v in seven.values())}

def solve(o):
    g=o['cohorts_rank_table4']
    a={k:delong(v) for k,v in g.items()}
    assert a['derivation']['auc_ci_rounded_3_dp']==o['cai_table5_as_labelled_validation_auc_ci']
    assert a['validation']['auc_ci_rounded_3_dp']!=o['cai_table5_as_labelled_validation_auc_ci']
    def two_places(vals):return [f'{float(x):.2f}' for x in vals]
    for cohort, v in a.items():
        xx=re.findall(r'0\.\d+',o['cai_table3'][cohort]['AUC'])
        assert two_places(v['auc_wald_ci'])==xx
    p={k:pred(v,12) for k,v in g.items()}; p['pooled']=pred(g['derivation']+g['validation'],12)
    one=o['cai_derivation_early_counts']
    ve=o['cai_validation_early_printed_percent']
    vv=[(i,j) for i in range(1,p['validation']['tp']+1) for j in range(i,p['validation']['positive_n']+1) 
        if rounded(i,p['validation']['tp'],1)==ve[0] and rounded(i,j,1)==ve[1]]
    assert len(vv)==1,vv
    k,m=vv[0]
    eh={'derivation':[sum(one[1:]),sum(one)],'validation_only_integer_pair_consistent_with_two_printed_percentages':[k,m],
      'pool_if_same_early_definition':[sum(one[1:])+k,sum(one)+m]}
    wes=delong(o['wenzhou_rank_table2'])
    assert round(float(wes['auc_wald_ci'][0]),2)==.79
    wes.update(pred(o['wenzhou_rank_table2'],12))
    sc=switch(o['points'])
    sc['unreachable_printed_high_score_values']=list(range(sc['max_printed_rule_five']+1,o['consensus_2023_printed_high_limits'][1]+1))
    assert len(sc['unreachable_printed_high_score_values'])==9
    return {'exact_score_auc':a,'cai_threshold_12':p,'cai_early_counts':eh,'wenzhou_exact_score_positive_control':wes, 
     'wenzhou_early_hits_12':sum(o['wenzhou_strata_early_table3'][x] for x in ('medium','high')),
     'wenzhou_early_n':o['wenzhou_strata_early_table3']['total'],
     'cai_calibration_mapping':o['cai_s8'],
     'score_version_crosswalk':sc}
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--raw-dir',type=Path); p.add_argument('--extract',action='store_true')
    z=p.parse_args()
    if z.extract:
        assert z.raw_dir
        output(native(z.raw_dir))
    else:
        o=data('source-values.json')
        if z.raw_dir:assert o==native(z.raw_dir)
        output(solve(o))
