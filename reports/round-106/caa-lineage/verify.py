#!/usr/bin/env python3
"""Rebuild aggregate-only checks from journal and bibliographic sources."""
import argparse
import hashlib
import html as std_html
import json
import re
import subprocess
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from urllib.request import Request, urlopen
from lxml import etree, html
from scipy.stats import chi2_contingency, t


def local(tag):
    return '*[local-name()="' + tag + '"]'


def txt(node, sep=''):
    return ' '.join(sep.join(node.itertext()).split())


def rows(table, jats=False):
    return [[txt(c, ' ' if jats else '') for c in r if isinstance(c.tag,str)]
            for r in table.xpath('.//' + (local('tr') if jats else 'tr'))]


def row(table, label):
    return next(r for r in table if r[0] == label)


def block(table, label, count):
    i = next(i for i,r in enumerate(table) if r[0] == label)
    return table[i+1:i+1+count]


def lead(x):
    return int(re.match(r'\d+', x)[0])


def pct(n,d,dec=1):
    q=Decimal(1).scaleb(-dec)
    return float((Decimal(100)*n/d).quantize(q,rounding=ROUND_HALF_UP))


def printed_pct(s):
    return float(re.search(r'\(([0-9.]+)\)',s)[1])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def agreement(general, ad_n, reported):
    # columns of reported are fixed [AD-or-CAA subgroup excluded, included]
    best=1<<30; answers=[]
    for a in range(min(ad_n,general[0])+1):
        for b in range(min(general[1],ad_n-a)+1):
            c=ad_n-a-b
            if not 0 <= c <= general[2]: continue
            x=[a,b,c]; y=[g-v for g,v in zip(general,x)]
            dist=sum(abs(f-j)+abs(s-k) for f,s,j,k in zip(y,x,*reported))
            if dist < best: best,answers=dist,[]
            if dist == best: answers.append(x[2])
    return {'min_cellwise_L1':best,'optimal_tabulations':len(answers),
            'AD_dementia_count_range':[min(answers),max(answers)],
            'AD_denominator':ad_n}


def yin(path):
    root=etree.parse(str(path))
    a=root.xpath('//*[(local-name()="article") and @id="dad270100"]')[0]
    tab1,tab2=[rows(a.xpath('.//*[@id=$x]',x='dad270100-tbl-000'+str(i))[0],True)
               for i in (1,2)]
    def extract_node(scope,needle):
        paths='descendant-or-self::'+local('p')
        return next(txt(x) for x in scope.xpath(paths) if needle in txt(x))
    abstract=extract_node(a.xpath('.//'+local('abstract'))[0],'98 of 483 (20%)')
    body=a.xpath('./'+local('body'))[0]
    main=extract_node(body,'78 of 330 (24%)')
    discussion=extract_node(body,'only 78 cases of subjects with CAA and without AD')
    normal=extract_node(body,'Among 399 individuals with normal cognition')
    headline=any('First reporting of cerebral amyloid angiopathy' in txt(p)
                 for p in a.xpath('.//'+local('list-item')))
    assert headline and 'only 78 cases' in discussion
    assert '98 of 151' in main and '98 of 176' in main
    patt=re.compile(r'(\d+) of 483')
    from_summary=list(map(int,patt.findall(abstract)))
    from_main=list(map(int,patt.findall(main)[-4:]))
    assert len(from_summary)==len(from_main)==4
    headers=[int(re.search(r'\d+',s)[0]) for s in tab2[2][:4]]
    n=483
    def colsum(m): return list(map(sum,zip(*m)))
    margins={}
    for name in ('A','B','C'):
        rs=block(tab1,name+' score',4)
        cells=[list(map(lead,r[1:4])) for r in rs]
        fl=[{'grade':lead(r[0]),'total':x[0],'strata':x[1:],'sum_strata':sum(x[1:]),
             'published_pct':printed_pct(r[1]),'pct_from_strata':pct(sum(x[1:]),n)}
            for r,x in zip(rs,cells) if x[0]!=sum(x[1:])]
        margins[name]={'sums_printed_total_CAAneg_CAApos':colsum(cells),'discordant':fl}
    abc=[[lead(k) for k in r[1:4]] for r in block(tab1,'General ABC score',4)]
    cog1=[[lead(k) for k in r[1:4]] for r in block(tab1,'Global ECog score',3)]
    c2=block(tab2,'Global ECog score',3)
    cog2=[[lead(k) for k in r[:4]] for r in [x[1:] for x in c2]]
    ec_den=colsum(cog2)
    pub_pct=[[printed_pct(k) for k in r[1:5]] for r in c2]
    calc_pct=[[pct(k,d) for k,d in zip(r,ec_den)] for r in cog2]
    assert calc_pct == pub_pct
    sex=colsum([[lead(k) for k in row(tab2,k)[1:5]] for k in ('Male','Female')])
    assert sex == headers
    assert all(f'{v} of 399' in normal for v in cog2[0])
    assert from_summary == [headers[i] for i in [1,2,3,0]]
    pearson=chi2_contingency(cog2,correction=False)
    fixed=[agreement([r[1] for r in cog1],headers[2],list(zip(*cog2))[::2]),
           agreement([r[2] for r in cog1],headers[3],list(zip(*cog2))[1::2])]
    for j,rr in enumerate(fixed):
        rr['AD_dementia_pct_range']=[pct(x,rr['AD_denominator'],4)
                                    for x in rr['AD_dementia_count_range']]
    return {'cohort_n':n,'CAA_n':151,'order_group4':['CAA_only','AD_only','both','neither'],
            'abstract_cells':from_summary,'results_3_3_cells':from_main,
            'abstract_sum':sum(from_summary),'results_3_3_sum':sum(from_main),
            'discussion_CAA_only_n':int(re.search(r'only (\d+) cases',discussion)[1]),
            'table2_group_order':['neither','CAA_only','AD_only','both'],
            'table2_headers':headers,'table2_sex_column_sums_positive_control':sex,
            'CAAneg_n_results_3_3':int(re.search(r'78 of (\d+)',main)[1]),
            'CAAneg_ABC4_counts':[r[1] for r in abc], 'ABC_sums_total_CAAneg_CAApos':colsum(abc),
            'ABC_component_totals':margins, 'table1_ECog_total_CAAneg_CAApos':cog1,
            'table2_ECog_cells':cog2,'table2_ECog_column_sums':ec_den,
            'table2_ECog_total':sum(ec_den),'table2_ECog_pct_reproduced':calc_pct,
            'table2_ECog_row_sums':[sum(r) for r in cog2],
            'table2_ECog_collapsed_CAAneg_CAApos':[[r[0]+r[2],r[1]+r[3]] for r in cog2],
            'ECog_Pearson_using_printed_cells_only':
                dict(chisq=round(float(pearson.statistic),10),df=int(pearson.dof),p=round(float(pearson.pvalue),12)),
            'ECog_nearest_tables_if_Table1_and_Table2_heads_both_fixed':fixed,
            'source_highlight_first_Chinese_autopsy_cohort':headline,
            'jats_article_c14n_sha256':sha(etree.tostring(a,method='c14n',exclusive=True))}


def p_t(r,n,k=0):
    df=n-2-k
    z=abs(r)*(df/(1-r*r))**.5
    return float(2*t.sf(z,df))


def p_span(r,n,k=0):
    return p_t(abs(r)+.0005,n,k),p_t(max(0,abs(r)-.0005),n,k)


def p_fits(lo,hi,op,p):
    return lo < p if op=='<' else lo < p+.0005 and hi >= p-.0005


def page(path,num):
    return subprocess.check_output(['pdftotext','-f',str(num),'-l',str(num),'-layout',str(path),'-'],
                                   stderr=subprocess.DEVNULL).decode()


def hebei(h,pdf,domestic,archive):
    ma=html.parse(str(h)); tables=[rows(x) for x in ma.xpath('//table')]
    t1,t2,t3=tables[:3]; p5=page(pdf,5);p6=page(pdf,6);p7=page(pdf,7)
    assert all(x in p6 for x in ('19 (38.78)','(14.29)','(6.12)','TABLE 2'))
    assert '19 (65.52%)' in p5
    assert all(x in p7 for x in ('-0.019','(0.652)','-0.171','(0.236)','TABLE 3'))
    n=int(re.search(r'\d+',t1[2][0])[0]); ca=lead(t2[1][0]); cau=[lead(x) for x in t2[1][1:4]]
    assert n==49 and ca==29 and 'Spearman' in txt(ma.getroot())
    if_pdf=domestic.read_bytes()
    assert if_pdf[:5]==b'%PDF-'
    def descriptions(x):
        parsed=html.parse(str(x))
        return std_html.unescape(parsed.xpath(
             '//meta[translate(@name,"ABCDEFGHIJKLMNOPQRSTUVWXYZ","abcdefghijklmnopqrstuvwxyz")="description"]/@content')[0])
    h20=descriptions(domestic.with_name('hebei.html')); h30=descriptions(archive)
    p20=[int(re.search(p,h20)[1]) for p in (r'样本(\d+)例',r'1型(\d+)例',r'2型(\d+)例')]
    p30=int(re.search(r'收集保存人脑样本(\d+)例',h30)[1])
    assert p20 == [20,6,14] and p30 == 30
    assert '2024年10月' in h20 and '2024年2月' in h30
    d2=[[lead(x) for x in r[2:5]] for r in t2[2:4]]
    assert list(map(sum,zip(*d2)))==cau
    assert [pct(v,n,2) for v in cau]==[printed_pct(x) for x in t2[1][1:4]]
    p_c=[pct(v,ca,2) for v in cau]
    assert all(f'{x:.2f}%' in txt(ma.getroot()) for x in p_c)
    q=[]; cols=t3[0][1:]
    for estimates,probs in zip(t3[1::2],t3[2::2]):
        for col,rs,ps in zip(cols,estimates[1:],probs):
            pho=float(re.search(r'-?[\d.]+',rs)[0])
            op='<' if '<' in ps else '='
            pv=float(re.search(r'\d+\.\d+',ps)[0])
            lo,hi=p_span(pho,n)
            q.append(dict(predictor=estimates[0],outcome=col,r=pho,printed_p=pv,op=op,
                compatible_rounded_standard_t_at_n49=p_fits(lo,hi,op,pv)))
    pmd_a=next(k for k in q if k['predictor']=='PMD' and k['outcome']=='A score')
    pr=pmd_a['r'];pp=pmd_a['printed_p']
    size=[x for x in range(3,2000) if p_fits(*p_span(pr,x),'=',pp)]
    return {'earlier_full_inventory_cutoff':'2024-02','earlier_full_inventory_n':p30,
            'domestic_CAA_only_cutoff':'2024-10','domestic_CAA_only_by_type_1_2':p20[1:],
            'domestic_CAA_only_n':p20[0],'domestic_native_pdf_sha256':sha(if_pdf),
            'later_autopsy_n':n,'CAApos_n':ca,'CAAneg_n':n-ca,
            'type_by_stage_counts':d2,'stage_counts':cau,
            'Table2_stage_pct_used_full_n49':[pct(v,n,2) for v in cau],
            'Results_stage_pct_used_positive_n29':p_c,
            'Table3_rechecks':q,'Table3_pairs_checked':len(q),
            'Table3_compatible_pairs_n49':sum(x['compatible_rounded_standard_t_at_n49'] for x in q),
            'PMD_A_score_t_two_sided_at_r_printed_n49':round(p_t(pr,n),10),
            'PMD_A_score_t_two_sided_min_with_rounding_and_n_at_most49':round(p_span(pr,n)[0],10),
            'PMD_A_score_t_two_sided_min_with_one_covariate_and_n_at_most49':round(p_span(pr,n,1)[0],10),
            'PMD_A_score_rounded_equivalent_n_range_simple_t':[min(size),max(size)],
            'frontiers_native_pdf_sha256':sha(pdf.read_bytes())}


def prior_articles(file):
    root=etree.parse(str(file))
    def abstract(pmid):
        return txt(root.xpath('//PubmedArticle[MedlineCitation/PMID=$p]//Abstract',p=pmid)[0])
    x={'CN_2003':abstract('14505543'),'EN_2003':abstract('12698265'),
       'CN_EN_1999':abstract('11593557'),'HK_1991':abstract('1651186'),
       'mainland_surgery_2013':abstract('23422175')}
    for k,keys in {'CN_2003':['362 archived brains','114 examined brains'],
                   'EN_2003':['362 archived brains','31.7%'],
                   'CN_EN_1999':['Of 362 autopsy cases, 17'],
                   'HK_1991':['210 randomly selected','49 consecutive']}.items():
        assert all(y in x[k] for y in keys)
    surg=re.search(r'CAA pathology severity \(OR (\d+\.\d+), 95%CI (\d+\.\d+) - (\d+\.\d+)',x['mainland_surgery_2013'])
    estimate,lo,hi=map(float,surg.groups())
    assert '367 consecutive' in x['mainland_surgery_2013'] and '71 hospitals' in x['mainland_surgery_2013']
    return {'2003_Zhonghua_Nei_Ke_Za_Zhi_PMID_14505543_total':362,
            '2003_Zhonghua_Nei_Ke_Za_Zhi_PMID_14505543_CAA_n':114,
            '2003_Zhonghua_Nei_Ke_Za_Zhi_archived_sample_pct':pct(114,362,4),
            '2003_Acta_Neuropathologica_PMID_12698265_total':362,
            '2003_Acta_Neuropathologica_PMID_12698265_printed_pct':31.7,
            '1999_Chinese_Medical_Journal_PMID_11593557_selected_CAA_and_dementia':17,
            '1999_Chinese_Medical_Journal_PMID_11593557_parent_autopsy_count':362,
            '1991_HK_PMID_1651186_random_autopsy_and_separate_ICH': [210,49],
            '2013_Chinese_Medical_Journal_abstract_PMID_23422175':
                {'surgical_n':367,'hospitals':71,'reread_OR':estimate,'printed_CI':[lo,hi],
                'estimate_inside_interval':lo<=estimate<=hi}}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,required=True)
    a.add_argument('--output',type=Path)
    a.add_argument('--fetch',action='store_true')
    opts=a.parse_args(); s=json.loads(Path(__file__).with_name('sources.json').read_text())
    if opts.fetch: opts.cache.mkdir(parents=True,exist_ok=True)
    for item in s['inputs']:
        f=opts.cache / item['filename']
        if opts.fetch and not f.exists():
            q=Request(item['fetch_url'],headers={'User-Agent':'Mozilla/5.0','Accept':'*/*'})
            with urlopen(q,timeout=30) as r:
                f.write_bytes(r.read())
        if not f.exists(): raise FileNotFoundError(f)
        if item.get('immutable_pdf'):
            assert sha(f.read_bytes())==item['snapshot_sha256'],f
    c=opts.cache
    results={'beijing':yin(c/'yin-oai.xml'),
             'hebei':hebei(c/'hebei-front.html',c/'hebei-front.pdf',c/'hebei-en.pdf',c/'hebei-30.html'),
             'historical_originals':prior_articles(c/'old-series.xml')}
    v=json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if opts.output: opts.output.write_text(v)
    else: print(v,end='')

if __name__=='__main__':
    main()
