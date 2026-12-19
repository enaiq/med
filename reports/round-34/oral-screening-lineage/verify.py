#!/usr/bin/env python3
"""Reproduce aggregate oral leukoplakia meta-analysis and screening citations."""
import argparse, hashlib, json, math, re, subprocess
from pathlib import Path
from xml.etree import ElementTree as ET

BASE=Path(__file__).resolve().parent
def load(n): return json.loads((BASE/n).read_text())
def clean(s): return ' '.join(s.split())
def compact(s): return re.sub(r'\s+','',s)
def chi_tail(q,df):
    z=q/2
    if df%2==0:
        return math.exp(-z)*sum(z**i/math.factorial(i) for i in range(df//2))
    y=math.erfc(math.sqrt(z))
    for i in range(df//2):
        a=i+.5
        y+=math.exp(a*math.log(z)-z-math.lgamma(a+1))
    return y
def pdf_text(d):
    return subprocess.check_output(['pdftotext','-layout',str(d),'-']).decode('utf-8')
def pubtext(p,tag='Abstract'):
    t=ET.parse(p).find('.//'+tag)
    return clean(' '.join(t.itertext()))
def table1_website(path):
    from lxml import html
    doc=html.fromstring(Path(path).read_bytes())
    results=[]
    for t in doc.xpath('//table'):
        b=[]
        for row in t.xpath('./tbody/tr|./tr'):
            c=[clean(v.text_content()) for v in row.xpath('./th|./td')]
            if len(c)!=6 or not re.fullmatch(r'[0-9 ]+/[0-9 ]+',c[5]):continue
            x,n=map(int,compact(c[5]).split('/'))
            b.append({'citation_id':int(re.search(r'\[(\d+)\]',c[0]).group(1)),
                      'printed_author':c[0].split('[')[0],'year':int(c[1]),'place':c[2],
                      'sample_period':c[3],'events':x,'n':n})
        if len(b)==30:results.append(b)
    assert len(results)==1, list(map(len,results))
    return results[0]
def verify_raw(raw,s):
    for fn,info in load('sources.json')['snapshots'].items():
        assert hashlib.sha256((raw/fn).read_bytes()).hexdigest()==info['sha256'],fn
    assert table1_website(raw/'china-meta-table1.html')==s['meta']['table1']
    meta=compact(pdf_text(raw/'china-meta.pdf'))
    assert meta.count('109047')>=4
    assert '5［14，23，36，38，40］58.31<0.001' in meta
    assert '48.630.120' in meta
    assert '重复发表的文献' in meta
    # Different page renderers do not affect the frozen image values.
    for name in ['chsa2026oct.pdf','chsa2026dec.pdf']:
        c=compact(pdf_text(raw/name))
        for k in ['口腔筛查显著降低高危人群','口腔癌患病率及死亡风险','0.73',
                  '灵敏度为71%，特异度为85%','0.71','0.79','7.20%']:
            assert k in c,(name,k)
    k=clean(pdf_text(raw/'kerala-lancet.pdf'))
    for r in ['190 156','234 405','187 281','0·97 (0·66–1·44)',
              '0·66 (0·45–0·95)','0·78 (0·43–1·42)','0·57 (0·35–0·93)']:
        assert r in k,r
    for n,terms in [('wu-source.xml',['2,628','41']),
                    ('cheung-primary.xml',['reanalysis','96,516','95,354','0.73','0.71']),
                    ('kerala-published.xml',['96,517','95,356','205','158','77','87'])]:
        t=pubtext(raw/n)
        assert all(z in t for z in terms),(n,t)
    assert all(z in clean(pdf_text(raw/'chuang.pdf')) for z in ['4,234,393','3757/2699','6069/5080','0.74','0.79'])
    x=pubtext(raw/'essat2022.xml','abstract')
    assert all(t in x for t in ['14 studies','71%','85%','88%','81%']),x
    for fn,phase in [('liu2010.xml','1978 to 2008'),('liu2012.xml','1990 to 2010')]:
        x=' '.join(ET.parse(raw/fn).getroot().itertext())
        assert phase in x and "Ninth People's Hospital" in x
    z=ET.parse(raw/'liu2012.xml')
    by_age=' '.join(z.find('.//table-wrap[@id="pone-0034773-t001"]').itertext())
    for item in ('38/228','19/92'): assert item in by_age
    repeated=' '.join(z.find('.//table-wrap[@id="pone-0034773-t004"]').itertext())
    for item in ('106','114','71','29'): assert item in repeated

def pool(rows, kind='FT'):
    vals,err=[],[]
    for p in rows:
        a,n=p['events'],p['n'];v=a/n
        if kind=='FT':
            vals.append(math.asin(math.sqrt(a/(n+1)))+math.asin(math.sqrt((a+1)/(n+1))))
            err.append(1/(n+.5))
        elif kind=='arc':
            vals.append(math.asin(math.sqrt(v)))
            err.append(.25/n)
        else:
            vals.append(v)
            err.append(v*(1-v)/n)
    ks=len(rows); w=[1/x for x in err]; sw=sum(w)
    p0=sum(a*b for a,b in zip(vals,w))/sw
    q=sum(weight*(a-p0)**2 for a,weight in zip(vals,w))
    tau=max(0,(q-ks+1)/(sw-sum(a*a for a in w)/sw))
    wr=[1/(x+tau) for x in err]; sr=sum(wr)
    z=sum(a*b for a,b in zip(vals,wr))/sr
    margin=1.959963984540054/math.sqrt(sr)
    harmonic_n=ks/sum(1/p['n'] for p in rows)
    def inverse(t):
        if kind=='raw':return t
        if kind=='arc':return math.sin(t)**2
        v=math.sin(t); vt=v+(v-1/v)/harmonic_n
        return (1-math.copysign(1,math.cos(t))*math.sqrt(max(0,1-vt**2)))/2
    return {'n_rows':ks,'sum_events':sum(v['events'] for v in rows),
          'sum_n':sum(v['n'] for v in rows),'heterogeneity_Q':q,
          'heterogeneity_I_squared_pct':100*(1-(ks-1)/q),'between_study_variance':tau,
          'effect_low_high':[inverse(pp) for pp in [z,z-margin,z+margin]],
          'weights_pct_by_reference':{str(r['citation_id']):100*wgt/sr for r,wgt in zip(rows,wr)}}

def audit(s):
    m=s['meta']; l=m['table1']
    all_rx=pool(l)
    assert len(l)==30 and all_rx['sum_n']==20841 and all_rx['sum_events']==1166
    assert [round(z,3) for z in all_rx['effect_low_high']]==[.090,.070,.113]
    assert round(all_rx['heterogeneity_I_squared_pct'],3)==96.057
    expected=m['fig2_weight_display_in_table1_order']
    got=[round(all_rx['weights_pct_by_reference'][str(i['citation_id'])],2) for i in l]
    assert got==expected, [x for x in zip(got,expected) if x[0]!=x[1]]
    d29=pool([row for row in l if row['citation_id']!=17])
    d25=pool([row for row in l if row['citation_id'] not in (17,18,32,33,34)])
    assert round(d25['effect_low_high'][0],3)==.107
    checks={}
    for g,k,i,p in m['t3']:
        v=k-1; Q=v/(1-i/100); eps=.005
        checks[g]={'k':k,'I2_pct':i,'Q':Q,'p_heterogeneity':chi_tail(Q,v),
                   'range_from_I2_rounding':[chi_tail(v/(1-(i+eps)/100),v),chi_tail(v/(1-(i-eps)/100),v)],
                   'printed_heterogeneity_p':p}
    K=s['kerala']; dr={}
    for name,z in K['tables_5_6_aggregate'].items():
        ni,ti,nc,tc=z[:4]
        dr[name]={'rates_per_100k_personyears':[100000*ni/ti,100000*nc/tc],
                  'crude_rate_ratio':ni*tc/(ti*nc),'published_RR_CI':z[4:]}
    Y=s['age_boundary']; n0=sum(Y['age_4_group_n'][:2]); n1=sum(Y['age_4_group_n'][2:])
    f=Y['reported_le60'][1]-n0
    assert n1-Y['reported_gt60'][1]==f
    scenarios=[[k,(Y['reported_le60'][0]-k)/n0,(Y['reported_gt60'][0]+k)/n1] for k in range(f+1)]
    w=s['wu_source']; actual=100*w['events']/w['n']
    C=s['taiwan']; cs=C['screened']/C['eligible']
    a=C['observed_advanced']/C['expected_advanced']; b=C['observed_death']/C['expected_death']
    return {'china_meta':{'claimed_abstract_n':m['abstract_n'],'table1_n':all_rx['sum_n'],
                'difference_claim_minus_rows':m['abstract_n']-all_rx['sum_n'],
                'study_sum_per_printed_n':all_rx['sum_n']/m['abstract_n'],
                'dup_pair_combined_weight_pct_unrounded':sum(all_rx['weights_pct_by_reference'][i] for i in ('17','32')),
                'all_30':all_rx,'only_one_Wu_report_sensitivity':d29,
                'authors_named_five_removed':d25,
                'alternative_raw_scale':pool(l,'raw')['effect_low_high'],
                'alternative_arcsine_scale':pool(l,'arc')['effect_low_high'],
                'table3_heterogeneity':checks},
            'liu_2012_equality_at_sixty':{'n_at_exactly_60':f,'n_less_60_greater_equal_60':[n0,n1],
                'scenarios_k_cases_exactly_60_and_proportions':scenarios},
            'wu_source_arithmetic':{'computed_pct':actual,'printed_pct':w['reported_pct']},
            'kerala_original':dr,
            'taiwan_contrasts':{'participation_fraction':cs,'screened_vs_expected_RR_advanced_death':[a,b],
              'participation_weighted_identity_advanced_death':[1-cs*(1-a),1-cs*(1-b)],
              'published_adjusted_RR_advanced_death':[.79,.74]},
            'detection_endpoints':s['diagnosis'],
            'reanalysis_participant_difference':[K['reanalysis_population'][i]-K['original_population'][i] for i in (0,1)]}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    s=load('source-values.json')
    if a.raw_dir:verify_raw(a.raw_dir,s)
    print(json.dumps(audit(s),ensure_ascii=False,indent=2))
