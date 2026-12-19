#!/usr/bin/env python3
"""Reproduce published aggregate crosswalks for the Chinese cancer-risk PAF report."""
from argparse import ArgumentParser
from decimal import Decimal as D
from pathlib import Path
import hashlib,json,re,subprocess,xml.etree.ElementTree as ET
HERE=Path(__file__).resolve().parent
def data(name):return json.loads((HERE/name).read_text())
def out(o):print(json.dumps(o,ensure_ascii=False,indent=2,sort_keys=True))
def pdf(f,p1,p2=None):
    return subprocess.check_output(['pdftotext','-q','-f',str(p1),'-l',str(p2 or p1),'-layout',str(f),'-'],text=True)
def text(c):return ' '.join(' '.join(c.itertext()).split())
def ital(s):return ' '.join(s.split())
def year(s,p):
    x=next(i for i,v in enumerate(s) if v==p)
    return [re.search(r'\d+\.\d+',v)[0] for v in s[x+2:x+17] if re.search(r'\d+\.\d+',v)]
KEYS=('all_risks','smoking','alcohol','low_fruit','low_vegetable','high_bmi','secondhand_smoke','low_activity')
def gbd_block(s,is_usa,require=True):
    labels=['All included risks',r'(?<!Tobacco )Smoking',r'Alcohol(?: use)?','Diet low in fruits','Diet low in vegetables','High body-mass index','Secondhand smoke','Low physical activity']
    ans={}
    for k,l in zip(KEYS,labels):
        m=re.search(r'(?m)'+l+r'\s+(\d+\.\d+) \((\d+\.\d+), (\d+\.\d+)\)\s*$',s)
        if require: assert m,(k,l)
        if m: ans[k]=list(m.groups())
    return ans
def gbd_current(p,t):
    row=next(l for l in t.splitlines() if re.match(r'^\s*'+p+r'\s+\d',l))
    v=re.findall(r'(\d+\.\d+) \((\d+\.\d+) to (\d+\.\d+)\)',row)
    assert len(v)==4,(p,row)
    return dict(zip(('deaths','age_standardized_mortality','dalys','age_standardized_dalys'),map(list,v)))
def two(j):
    m=re.findall(r'(\d[\d,]*) \(([\d,]+)-([\d,]+)\)\s+(\d+\.\d+) \((\d+\.\d+)-(\d+\.\d+)\)',j)
    return [{'count':list(map(lambda s:int(s.replace(',','')),v[:3])),'pct':list(v[3:])} for v in m]
def row(loc, label, pred=lambda x:True):
    return next(x for x in loc.splitlines() if x.lstrip().startswith(label) and pred(x))
def islami(raw):
    s3=raw/'islami-cn-mmc3.pdf'
    s4=raw/'islami-cn-mmc4.pdf'
    s5=raw/'islami-cn-mmc5.pdf'
    a3,a4=pdf(s3,2),pdf(s4,2)
    i3,i4=pdf(s3,5),pdf(s4,5)
    assert 'Attributable deaths' in i3 and 'Attributable cases' in i4
    assert 'All studied infections' in i3 and 'All studied infections' in i4
    footnote_in_original=bool(re.search(r'% of all cancer deaths \(excluding skin cancer, ICD-10 C44\)',pdf(s4,10)))
    s5t=pdf(s5,1)
    assert re.search(r'Infections.*20\.0 \(M\).*16\.7 \(MF\)',s5t)
    ds5=pctval(s5t,'Infections')
    return {
      'death_all_risks':two(row(a3,'Total',lambda x:'995,950' in x))[-1],
      'incident_all_risks':two(row(a4,'Total',lambda x:'1,388,810' in x))[-1],
      'death_infection':two(row(i3,'Total',lambda x:'414,820' in x))[-1],
      'incident_infection':two(row(i4,'Total',lambda x:'600,990' in x))[-1],
      'death_stomach_named_agent':two(row(i3,'Stomach',lambda x:'118,320' in x))[-1],
      'incident_stomach_named_agent':two(row(i4,'Stomach',lambda x:'171,910' in x))[-1],
      'as_printed_s4_footnote_deaths':footnote_in_original,
      's5_incident_infection_both_sexes_pct':ds5
    }
def pctval(s,k):
    return re.search(k+r'.*?(\d+\.\d+) \(MF\)',s)[1]
def native(raw):
    from lxml import html
    for v in data('sources.json')['files']:
        f=raw/v['file']
        b=f.read_bytes()
        if v['stable_object']:
            assert len(b)==v['bytes'] and hashlib.sha256(b).hexdigest()==v['sha256'],v['file']
    rg=html.fromstring((raw/'ji2024-rg.html').read_bytes())
    el=rg.xpath('//div[normalize-space(text())="所有风险因素"]')
    assert len(el)==1
    s=[''.join(x.itertext()).strip() for x in el[0].getparent().xpath('./div')]
    p=s.index('所有风险因素')
    assert any('表1 中美两国因潜在可改变因素导致恶性肿瘤死亡的人群归因分数' in x for x in s[p-3:p])
    s=s[p:]
    q=[i for i,v in enumerate(s) if v=='2019 年']
    assert len(q)==2,q
    # In the author-uploaded journal facsimile, one rendered year starts each column.
    block=lambda i:[re.search(r'\d+\.\d+',v)[0] for v in s[i+2:i+10]]
    first, second=map(block,q)
    assert s[13]=='中国' and '2013 年' in s[:q[0]]
    assert '美国' in s[q[0]:q[1]] and '2014 年' in s[q[0]:q[1]]
    assert s[s.index('18.8')-1]=='1.2'
    cn2013=year(s,'2013 年')
    ge=raw/'gbd2019-supp.pdf'

    past=pdf(ge,255,259)
    labels=['Australia, 2010','Canada, 2015','China, 2005','France, 2000','Japan, 2005','UK, 2010','UK, 2015','USA, 2014']
    assert 'country and year' in past
    li=past.splitlines()
    starts=[i for i,l in enumerate(li) if re.search(r'All included risks\s+\d+(?:\.\d+)?\s+All included risks',l)]
    assert len(starts)==len(labels)
    bylabel={}
    for i,(label,start) in enumerate(zip(labels,starts)):
        last=starts[i+1] if i+1<len(starts) else len(li)
        assert any(label in l for l in li[max(0,start-3):min(start+5,last)])
        key=label.replace(', ','_').replace(' ','_')
        bylabel[key]=gbd_block('\n'.join(li[start:last]),label.startswith('USA'),require=False)
    c=bylabel['China_2005']; u=bylabel['USA_2014']
    assert len(c)==len(u)==len(KEYS)
    h=pdf(ge,227)
    assert 'Appendix Table 28' in h and 'in 2019, both sexes combined, by country' in ital(h)
    current={'China':gbd_current('China',pdf(ge,228)), 'USA':gbd_current('USA',pdf(ge,234)), 'Global':gbd_current('Global',h)}
    root=ET.parse(raw/'nih-pub-records.xml')
    exp={a.findtext('./MedlineCitation/PMID'):a for a in root.findall('./PubmedArticle')}
    abstracts=(text(exp['38764329'].find('.//Abstract')),text(exp['38764329'].find('.//OtherAbstract')))
    assert all(all(v in t for v in ('2019','48.3%','49.8%','18.8%')) for t in abstracts)
    assert 'about 18.8% of malignant tumors' in abstracts[0]
    assert '18.8%的恶性肿瘤来源于' in abstracts[1].replace(' ','')
    pub=html.fromstring((raw/'ji2024-cma.html').read_bytes())
    m=pub.xpath('//meta[@name="citation_doi"]/@content')
    assert m==['10.3760/cma.j.cn112152-20240208-00068']
    native_text=re.sub(r'\s+', '', ''.join(''.join(x.itertext()) for x in rg.xpath('//div[@id="pdf-html-reader"]')))
    assert '18.8%' in native_text and '57.3%' in native_text
    p19=text(exp['30683243'].find('.//Abstract'))
    pu=text(exp['29160902'].find('.//Abstract'))
    assert '1 036 004' in ' '.join(re.sub(r'[^\w·%]', ' ',p19).split()) or re.search(r'1\s*036\s*004',p19)
    assert '45·2%' in p19 or '45.2%' in p19
    assert re.search(r'265[ ,]150 of 587[ ,]521',pu)
    ans={'risk_keys':list(KEYS),'ji2024_table1_2019_label_paf_percent':{'China':first,'USA':second},
      'ji_china_2013_death_column_pct':cn2013,
      'gbd_table34_model_historical':{'China_2005':c,'USA_2014':u},'gbd_table34_all_model_blocks':bylabel,
      'gbd_table28_2019_by_outcome':current,
      'islami2017_primary':islami(raw),
      'chen2019_primary_china_2014':{'age_min_year':20,'attributable_deaths':1036004,'paf_pct':'45.2'},
      'islami2018_primary_usa_2014':{'age_min_year':30,'attributable_deaths':265150,'deaths':587521,'paf_pct':'45.1'}}
    return ans
def pop(row):
    n=D(row['count'][0])
    p=D(row['pct'][0])
    return [(n-D(5))*100/(p+D('.05')),(n+D(5))*100/(p-D('.05'))]
def both(bounds):
    return [max(x[0] for x in bounds),min(x[1] for x in bounds)]
def solve(s):
    pairs=[]
    for country,year0 in [('China',2005),('USA',2014)]:
        a=s['ji2024_table1_2019_label_paf_percent'][country]
        b=s['gbd_table34_model_historical'][country+'_'+str(year0)]
        assert len(a)==len(KEYS)==len(b)
        matches=[(key,a[i],b[key][0],a[i]==b[key][0]) for i,key in enumerate(KEYS)]
        assert all(t[3] for t in matches)
        pairs.append({'country':country, 'source_reference_year':year0,'n_exact_cells':len(matches),'fields':matches})
    all_matches={}
    for country,vv in s['ji2024_table1_2019_label_paf_percent'].items():
        tt=[]
        for tag,vals in s['gbd_table34_all_model_blocks'].items():
            n=sum(key in vals and vv[i]==vals[key][0] for i,key in enumerate(KEYS))
            tt.append({'source_row':tag,'exact_over_eight':n,'available_of_eight':len(vals)})
        assert sum(x['exact_over_eight']==8 for x in tt)==1
        all_matches[country]=tt
    ost=s['ji2024_table1_2019_label_paf_percent']
    g=s['gbd_table28_2019_by_outcome']
    cd=D(ost['China'][0])-D(ost['USA'][0])
    gd=D(g['China']['deaths'][0])-D(g['USA']['deaths'][0])
    o=s['islami2017_primary']; dd=both([pop(o['death_all_risks']),pop(o['death_infection'])]); ii=both([pop(o['incident_all_risks']),pop(o['incident_infection'])])
    assert dd[0]<dd[1]<ii[0]<ii[1]
    assert o['s5_incident_infection_both_sexes_pct']==o['incident_infection']['pct'][0]
    assert o['as_printed_s4_footnote_deaths']
    num=D(o['incident_infection']['count'][0])
    used_wrong_death_note=[100*num/dd[1],100*num/dd[0]]
    trio=lambda seq:[str(x.quantize(D('.01'))) for x in seq]
    return {
      'year_crosswalk':pairs, 'all_table34_candidates':all_matches, 'exact_field_count_total':sum(x['n_exact_cells'] for x in pairs),
      'china_minus_us_paf_points_printed':str(cd),
      'china_minus_us_paf_points_gbd_2019_deaths':str(gd),
      'change_between_displayed_point_contrasts':str(gd-cd),
      'context_gbd_2019_age_standardised_china_minus_us_paf_points':str(D(g['China']['age_standardized_mortality'][0])-D(g['USA']['age_standardized_mortality'][0])),
      'islami_displayed_denominator_compatibility':{'death_interval':trio(dd),'new_case_interval':trio(ii),
       'incidence_cases_as_if_death_denominator_paf_interval':trio(used_wrong_death_note),
       'death_minus_incidence_infection_paf_percentage_points':str(D(o['death_infection']['pct'][0])-D(o['incident_infection']['pct'][0]))},
      'old_primary_usa_2014_reread_pct':str((100*D(s['islami2018_primary_usa_2014']['attributable_deaths'])/s['islami2018_primary_usa_2014']['deaths']).quantize(D('.0001'))),
    }
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    p.add_argument('--extract',action='store_true')
    args=p.parse_args()
    if args.extract:
        assert args.raw_dir
        out(native(args.raw_dir))
    else:
        s=data('source-values.json')
        if args.raw_dir: assert s==native(args.raw_dir)
        out(solve(s))
