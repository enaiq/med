#!/usr/bin/env python3
"""Recompute aggregate checks, never output supplemental rows or record combinations."""
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from html.parser import HTMLParser
from pathlib import Path
from statistics import median
import argparse, hashlib, html, itertools, json, math, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
import zipfile
base=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
a=p.parse_args()
q=json.loads((base/'source-values.json').read_text())
w=q['wang']; t=q['trials']; x=w['reconstruct']
def R(z,d=1):
    return float(Decimal(str(z)).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP))
def norm(s):
    return re.sub(r'[\s\u00ad\u200b\u0007]+','',unicodedata.normalize('NFKC',html.unescape(s)).casefold()).replace('−','-').replace('–','-').replace('‐','-')
def chisq(x,y):
    a,b=sum(x),sum(y)
    n=a+b
    return sum((u-(u+v)*a/n)**2/((u+v)*a/n)+(v-(u+v)*b/n)**2/((u+v)*b/n) for u,v in zip(x,y) if u+v)
def chi_sf(x,df):
    y=x/2
    if df%2:
        r=math.erfc(math.sqrt(y)); k=.5
    else:
        r=math.exp(-y); k=1.
    while k<df/2:
        r+=math.exp(k*math.log(y)-y-math.lgamma(k+1))
        k+=1
    return r
def fisher_rows(x,y):
    a,n=sum(x),sum(x)+sum(y)
    ts=[u+v for u,v in zip(x,y)]
    inds=sorted(range(len(ts)),key=lambda i:-ts[i])
    obs=[x[v] for v in inds]
    ts=[ts[v] for v in inds]
    coeffs=[[math.comb(v,k) for k in range(v+1)] for v in ts]
    cut=math.prod(coeffs[i][k] for i,k in enumerate(obs))
    total=tail=0
    for later in itertools.product(*(range(z+1) for z in ts[1:])):
        first=a-sum(later)
        if 0<=first<=ts[0]:
            f=coeffs[0][first]*math.prod(coeffs[i][k] for i,k in enumerate(later,1))
            total+=f
            if f<=cut:tail+=f
    assert total==math.comb(n,a)
    return tail/total
def perc(n,d):return 100*n/d
def rd(e,n):
    ps=[u/v for u,v in zip(e,n)]; d=ps[0]-ps[1]; se=math.sqrt(sum(p*(1-p)/nj for p,nj in zip(ps,n)))
    z=1.6448536269514722
    return {'percent':[100*x for x in ps],'diff_and_90pct_CI':[100*d,100*(d-z*se),100*(d+z*se)]}
def km_upper(n,d):return 100*(n-d)/n
rate=[perc(e,n) for e,n in zip(x['local_by_intrabeam_mobetron'],x['table_tech_intrabeam_mobetron'])]
tab1=tuple(zip(x['local_by_intrabeam_mobetron'],[n-d for n,d in zip(x['table_tech_intrabeam_mobetron'],x['local_by_intrabeam_mobetron'])]))
d_lb=max(0,w['reported_age_astro_distant_events']-x['distant_n_at_printed_5'])
out={'wang':{'standard_unweighted_DFS_upper_pct':{'all_cohort_count_from_strict_local':km_upper(w['cohort'],x['local_strict_lt5']),
        'astro_min_strict_distant_given_article_n4':km_upper(w['age_or_astro_n'],d_lb),
        'age50_strict_local_from_S2':km_upper(w['age_or_astro_n'],x['local_age50_strict_lt5'])},
        'min_astro_strict_distant_before_5':d_lb,
        'technology_comparison':{'hospital_method_mobetron_intrabeam':[sum(x['institution_mobetron']),sum(x['institution_intrabeam'])],
          'table_method_mobetron_intrabeam':x['table_tech_intrabeam_mobetron'][::-1],
          'minimum_group_membership_difference_if_fixed_device_site':abs(sum(x['institution_mobetron'])-x['table_tech_intrabeam_mobetron'][1])},
        'maximum_calendar_elapsed_days':(date(*w['latest_cutoff_assumption'])-date(*w['earliest_date_assumption'])).days,
        'crude_LRR_positive_control':{'rate_percent':rate,'Fisher_2_sided':fisher_rows(*tab1)},
        'histology_PearsonP':chi_sf(chisq(*x['histology_table']),6),
        'histology_exact_conditional_P':fisher_rows(*x['histology_table']),
        'location_PearsonP':chi_sf(chisq(*x['position_table']),3),
        'location_exact_conditional_P':fisher_rows(*x['position_table'])},
    'targit':{'2014_arms':t['targit_2014_n'],'CSCO_parenthetical_fractions_pct':[perc(n,d) for n,d in zip(t['targit_2014_counts_csco_events'],t['targit_2014_counts_csco_n'])],
          'immediate_5y':rd(t['targit_immediate_2020_at_5'],t['targit_immediate_2020_n']),
          'immediate_table2_KM_5y':t['targit_immediate_2020_bmj_table2_KM_5'],
          'immediate_table3_full_time_crude_pct':[perc(n,d) for n,d in zip(t['targit_immediate_2020_candidates_alltime'],t['targit_immediate_2020_n'])],
          'delayed_5y':rd(t['targit_delayed_2020_at_5'],t['targit_delayed_2020_n']),
          'same_trial_strata_reconstitute_2014_arms':[u+v for u,v in zip(t['targit_immediate_2020_n'],t['targit_delayed_2020_n'])]},
    'eliot':{'15y_IBTR_difference_pp':round(t['eliot_2021_at_15'][0]-t['eliot_2021_at_15'][1],1),'event_excess':t['eliot_2021_events'][0]-t['eliot_2021_events'][1]}}
out['wang']['figure_display_curve_max_rows']=w['figure_display_curve_max_rows']
out['wang']['maximum_calendar_elapsed_years_36525']=out['wang']['maximum_calendar_elapsed_days']/365.25
assert out['targit']['same_trial_strata_reconstitute_2014_arms']==t['targit_2014_n']
assert R(out['wang']['crude_LRR_positive_control']['Fisher_2_sided'],3)==w['published_lrr_p']
assert out['wang']['standard_unweighted_DFS_upper_pct']['all_cohort_count_from_strict_local']<w['reported_dfs_pct']-.05
class HP(HTMLParser):
    def __init__(self,s):
        super().__init__();self.words=[];self.feed(s)
    def handle_data(self,s):self.words.append(s)
def xread(path):
    ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    with zipfile.ZipFile(path) as z:
        ss=[''.join(i.itertext()) for i in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)]
        ans={}
        for k in range(1,4):
            ob=ET.fromstring(z.read(f'xl/worksheets/sheet{k}.xml'))
            cells={}
            for c in ob.findall('.//s:c',ns):
                item=c.find('s:v',ns)
                if item is None:continue
                cells[c.get('r')]=ss[int(item.text)] if c.get('t')=='s' else item.text
            ans[k]=cells
        return ans
def extract_wang(raw):
    sr=xread(raw/'wang.xlsx'); s1,s2,s3=sr[1],sr[2],sr[3]
    assert 'Time to recurrence' in s2['J2'] and 'Time to distant' in s3['G2']
    i2=range(3,16); i3=range(3,9)
    fx=lambda s,k,r:float(s[f'{k}{r}'])
    age=lambda s,r:fx(s,'B',r)>=50
    early=lambda s,c,r:fx(s,c,r)<4.95
    counts2=[sum(norm(s2[f'C{r}'])==name for r in i2) for name in ('targit','eliot')]
    c2s=[sum(age(s2,r) and norm(s2[f'I{r}'])==norm(txt) for r in i2) for txt in ('Ipsilateral breast','Ipsilateral axillary lymph node','Ipsilateral chest wall')]
    colnum=lambda s,c,r:int(re.match(r'\d+',norm(s[f'{c}{r}'])).group())
    obs={'table_tech_intrabeam_mobetron':[colnum(s1,k,3) for k in 'CD'],'table_age50_intrabeam_mobetron':[colnum(s1,k,7) for k in 'CD'],
         'local_n':len(i2),'distant_n':len(i3),'local_strict_lt5':sum(early(s2,'J',r) for r in i2),
         'local_age50_count':sum(age(s2,r) for r in i2),'local_age50_strict_lt5':sum(age(s2,r) and early(s2,'J',r) for r in i2),
         'local_age50_sites':c2s,'local_by_intrabeam_mobetron':counts2,
         'distant_strict_lt5':sum(early(s3,'G',r) for r in i3),
         'distant_n_at_printed_5':sum(4.95<=fx(s3,'G',r)<5.05 for r in i3),
         'distant_age50_count':sum(age(s3,r) for r in i3),'distant_age50_strict_lt5':sum(age(s3,r) and early(s3,'G',r) for r in i3),
         'local_time_median':median(fx(s2,'J',r) for r in i2),'distant_time_median':median(fx(s3,'G',r) for r in i3),
         'histology_table':[[colnum(s1,k,r) for r in range(17,24)] for k in 'CD'],
         'position_table':[[colnum(s1,k,r) for r in range(12,16)] for k in 'CD']}
    assert all(abs(x[k]-v)<1e-10 if isinstance(v,float) else x[k]==v for k,v in obs.items())
    assert norm(s1['E24'])=='<0.001' and all(s1[k+'26']=='0' for k in 'BCD')
    return len(obs)+2
if a.raw_dir:
    raw=a.raw_dir; log={}
    sources=json.loads((base/'sources.json').read_text())
    for s in sources['pinned']:
        f=raw/s['file']; b=f.read_bytes(); assert hashlib.sha256(b).hexdigest()==s['sha256'],f.name
        typ=s['type']
        if typ=='xlsx':
            log[f.name]=extract_wang(raw);continue
        if typ=='docx':
            with zipfile.ZipFile(f) as arc:tr=ET.fromstring(arc.read('word/document.xml'))
            lines=[z.text for z in tr.iter() if z.tag.endswith('}t') and z.text]
            if len(lines)>0:txt=' '.join(lines)
        elif typ=='jpeg':
            assert b[:3]==b'\xff\xd8\xff'
            try:
                from PIL import Image
            except ImportError:
                log[f.name]='publisher image SHA; optional Pillow absent'
            else:
                im=Image.open(f).convert('RGB')
                assert im.size==(560,387)
                ys=[]
                for a0,b0,a1,b1 in w['all_axes']:
                    take={}
                    for xx in range(a0,a1):
                        for yy in range(b0,b1):
                            r,g,b=im.getpixel((xx,yy))
                            for name,on in [('green',g-r>25 and g-b>25),('red',r-g>30 and r-b>30),('blue',b-r>30 and b-g>30)]:
                                if on:take[name]=max(yy,take.get(name,0))
                    ys.append(take)
                assert ys==w['figure_display_curve_max_rows']
                log[f.name]='original size and six independently read color ranges'

            continue
        elif typ=='xml':
            parsed=ET.fromstring(b)
            if f.name=='bmj.xml':
                z=next(e for e in parsed.findall('.//table-wrap') if norm(e.findtext('label',''))=='table3')
                tab=[[' '.join(i.itertext()).strip() for i in r] for r in z.findall('.//tr')]
                arr=[[int(re.search(r'\d+',c).group()) for c in l[1:] if re.search(r'\d+',c)] for l in tab if l and re.match(r'local recurrence (?:was|type)',l[0].casefold())]
                cs=[sum(y) for y in zip(*arr)]
                assert [cs[0],cs[2]]==t['targit_immediate_2020_at_5']
                assert [cs[0]+cs[1],cs[2]+cs[3]]==t['targit_immediate_2020_candidates_alltime']
            txt=' '.join(parsed.itertext())
        elif typ=='json':
            txt=json.dumps(json.loads(b),ensure_ascii=False)
        elif typ=='pdf':
            txt=subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)
        else:
            txt=' '.join(HP(b.decode('utf8',errors='replace')).words)
        bad=[k for k in s['anchors'] if norm(k) not in norm(txt)]
        assert not bad,(f.name,bad)
        log[f.name]=len(s['anchors'])
    out['raw_checks']=log
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
