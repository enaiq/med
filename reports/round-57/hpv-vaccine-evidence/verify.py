#!/usr/bin/env python3
"""Audit tables in Zhao et al. (2025): no individual-level input or non-standard modules."""
from argparse import ArgumentParser
from collections import Counter
from html.parser import HTMLParser
from math import comb,inf
from pathlib import Path
from xml.etree import ElementTree as E
import hashlib, json, re, subprocess, unicodedata
from zipfile import ZipFile

P=Path(__file__).resolve().parent
pa=ArgumentParser(description=__doc__)
pa.add_argument('--raw-dir',type=Path)
pa.add_argument('--extract-source-rows',type=Path,help='Optional published JATS table extraction for independent checking.')
args=pa.parse_args()
def extract(path):
    x=E.parse(path)
    tables={}
    for id in ('tbl2','tbl3'):
        t=x.find(f'.//table-wrap[@id="{id}"]')
        rows=[]
        for tr in t.findall('.//tbody/tr'):
            row=[' '.join(''.join(c.itertext()).split()) for c in tr]
            if len(row)<2 or not row[1].isdigit(): 
                group=row[0]
                if group in ('Per-protocol cohort','Intention-to-treat cohort'): cohort=group
                continue
            rows.append(([cohort,group] if id=='tbl3' else [group])+row)
        tables[id]=rows
    f=x.find('.//sec[@id="sec5"]/p')
    text=' '.join(''.join(y.itertext()) for y in x.findall('.//p'))
    assert '87.5% (95% CI 6.4–9.7)' in text
    for t in (x.find('.//table-wrap[@id="tbl2"]'),x.find('.//table-wrap[@id="tbl3"]')):
        assert 'Fisher' in ''.join(t.itertext())
    return tables
if args.extract_source_rows:
    print(json.dumps(extract(args.extract_source_rows),indent=2,ensure_ascii=False))
    raise SystemExit
S=json.loads((P/'source-values.json').read_text())
tbl=S['ten_year_tables']
def equal_events(k,n):
    w=comb(n,k)
    return sum(comb(n,i) for i in range(n+1) if comb(n,i)<=w)/2**n
def fisher(k,m,a,b):
    d=comb(a+b,m); w=comb(a,k)*comb(b,m-k)
    return sum(v for i in range(max(0,m-b),min(a,m)+1) if (v:=comb(a,i)*comb(b,m-i))<=w)/d
def exact_cond_p(k,n,ta,tb):
    p=ta/(ta+tb)
    v=[comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1)]
    return min(1,sum(q for q in v if q<=v[k]*(1+1e-13)))
def bis(fn,y):
    lo,hi=0.,1.
    for _ in range(70):
        x=(lo+hi)/2
        if fn(x)<y:lo=x
        else:hi=x
    return (lo+hi)/2
def ci(k,l,ta,tb):
    n=k+l
    lo=bis(lambda p:sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1)),.025) if k else 0
    hi=bis(lambda p:sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k+1,n+1)),.975) if l else 1
    def tr(z):return 100*(1-z/(1-z)*tb/ta) if z<1 else -inf
    return [tr(hi),tr(lo)]
def nums(s):
    return [float(x) for x in re.findall(r'-?[0-9]+(?:[.][0-9]+)?',s.replace('−','-'))]
def display(s,x):
    if s.startswith('<'):return x<float(s[1:])
    return abs(x-float(s))<.5*10**(-len(s.partition('.')[2]))+1e-12
def pct(k,t):return 100*k/t
def eff(k,l,ta,tb):return 100*(1-(k/ta)/(l/tb))
out={}
fisher_summary={}
for key, rows in tbl.items():
    result=[]
    checks=Counter()
    cum={}
    for full in rows:
        group=full[:-13] if key=='tbl3' else full[:-11]
        label,a,k,ta,r,b,l,tb,r2,pr,p,*carry=full[len(group):]
        a,k,ta,b,l,tb=int(a),int(k),float(ta),int(b),int(l),float(tb)
        d={'group':group,'label':label,'cohort_N':[a,b],'cases':[k,l],'person_years':[ta,tb],
           'printed_incidence_per_100_PY':[r,r2],'recomputed_incidence_per_100_PY':[pct(k,ta),pct(l,tb)],
           'rate_match':[display(r,pct(k,ta)),display(r2,pct(l,tb))],'printed_ve_ci':pr,'printed_P':p}
        if pr!='NA':
            f=fisher(k,k+l,a,b);eb=equal_events(k,k+l);ep=exact_cond_p(k,k+l,ta,tb)
            calc_ci=ci(k,l,ta,tb)
            compatible={'equal_arm_binomial':display(p,eb),'participant_table_fisher':display(p,f),'person_time_conditional_poisson':display(p,ep)}
            d.update(efficacy=eff(k,l,ta,tb),eff_matches=abs(nums(pr)[0]-eff(k,l,ta,tb))<.05+1e-12,
                     central_exact_poisson_95=calc_ci,
                     ci_matches_at_display_precision=[abs(z-q)<.05+1e-12 for z,q in zip(nums(pr)[1:],calc_ci)],
                     exact_P=dict(equal_arm_binomial=eb,participant_table_fisher=f,person_time_conditional_poisson=ep),
                     matches_printed_P=compatible)
            for method,value in compatible.items():checks[method]+=value
            checks['testable']+=1
        if carry:
            g=tuple(group)
            q=cum.setdefault(g,[0,0,0.,0.]);q[0]+=k;q[1]+=l;q[2]+=ta;q[3]+=tb
            cc=equal_events(q[0],q[0]+q[1])
            d['cumulative']={'cases_and_person_years':q.copy(),'printed_ve_ci':carry[0],'printed_P':carry[1],
                             'equal_arm_binomial':cc,'P_matches':display(carry[1],cc),'efficacy':eff(*q),
                             'central_exact_poisson_95':ci(*q)}
            checks['cumulative_equal_arm_binomial']+=d['cumulative']['P_matches']
            checks['cumulative_testable']+=1
        result.append(d)
    out[key]=result
    fisher_summary[key]=dict(checks)
assert fisher_summary['tbl2']['equal_arm_binomial']==24 and fisher_summary['tbl2']['participant_table_fisher']==15
assert fisher_summary['tbl3']['equal_arm_binomial']==24 and fisher_summary['tbl3']['participant_table_fisher']==5
assert fisher_summary['tbl3']['cumulative_equal_arm_binomial']==24
out['test_comparison']=fisher_summary
late=out['tbl3'][15]
assert late['cases']==[0,1] and late['person_years']==[834.,784.5]
assert late['rate_match']==[True,False] and round(late['central_exact_poisson_95'][0],1)==-3568.5
assert out['tbl3'][8]['cohort_N']==[858,961] and out['tbl2'][18]['cohort_N']==[858,861]
label={}
for row in S['china_label_aggregate']:
    H=row['horizon']; k,l=row['events']; a,b=row['population']
    label[H]={'risk_ratio_efficacy_percent':eff(k,l,a,b),'raw_fisher':fisher(k,k+l,a,b),
              'label_printed_eff_CI':row['ve_CI']}
out['china_insert_positive_controls']=label
out['discussion_printed_point_lower_upper']=S['ext_discussion']
out['flow_and_protocol']=S['flow_and_protocol']
if args.raw_dir:
    class Words(HTMLParser):
        def __init__(self):super().__init__();self.out=[]
        def handle_data(self,d):self.out.append(d)
    def raw_text(p):
        if p.suffix=='.pdf':return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
        if p.suffix=='.xml':return ' '.join(E.parse(p).getroot().itertext())
        if p.suffix=='.docx':return ' '.join(E.fromstring(ZipFile(p).read('word/document.xml')).itertext())
        w=p.read_text(encoding='utf-8-sig')
        if p.suffix=='.json':return json.dumps(json.loads(w),ensure_ascii=False)
        w2=re.sub(r'\\u([0-9a-fA-F]{4})',lambda m: chr(int(m[1],16)),w)
        h=Words();h.feed(w);h.feed(w2);return ' '.join(h.out)+w+w2
    def norm(t):
        s=unicodedata.normalize('NFKC',t).replace('􀆰','.').replace('·','.').replace('−','-').replace('–','-').replace('􀆼','-')
        return re.sub(r'\s+','',s).lower()
    sources=json.loads((P/'sources.json').read_text())['machine_inputs']
    misses={};checked={}
    for s in sources:
        p=args.raw_dir/s['file']; b=p.read_bytes(); string=norm(raw_text(p))
        m=[a for a in s['anchors'] if norm(a) not in string]
        if m:misses[s['file']]=m
        z=hashlib.sha256(b).hexdigest()
        checked[s['file']]={'bytes':len(b),'sha256':z,'same_bytes_as_frozen':z==s['sha256'],'anchors':len(s['anchors'])}
    assert not misses,misses
    assert extract(args.raw_dir/'extension-jats-efetch.xml')==tbl
    out['raw_checks']=checked
    out['raw_table_cells']=sum(len(l) for u in tbl.values() for l in u)
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
