"""Recompute aggregate checks from public journal source files pinned in sources.json."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
import re
from urllib.request import Request, urlopen

import fitz
from lxml import etree
import numpy as np
from PIL import Image
from scipy.stats import chi2_contingency, fisher_exact


def txt(node):
    return ' '.join(''.join(node.itertext()).split())


def pdf_text(doc, page):
    return ' '.join(doc[page - 1].get_text().split())


def rows(root, table):
    result = []
    for row in root.xpath(f'//table-wrap[@id="{table}"]//tr'):
        result.append([txt(cell) for cell in row.xpath('th|td')])
    return result


def choose(rr, heading, count):
    i = [j for j, row in enumerate(rr) if row[0] == heading]
    assert len(i) == 1, (heading, i)
    return rr[i[0]+1:i[0]+1+count]


def ncell(row):
    return int(row[1].split()[0])


def masks(a):
    r, g, b = a.astype(np.int16).transpose(2, 0, 1)
    return ((r-g >= 45) & (r-b >= 28) & (r >= 100) & (g <= 190),
            (b-r >= 32) & (b-g >= 18) & (b >= 85) & (r <= 190))


def band(mask, x):
    indexes = np.flatnonzero(mask[56:891,x]) + 56
    assert len(indexes) and len(indexes) == indexes[-1] - indexes[0] + 1
    return int(indexes[0]), int(indexes[-1])


def cn39(d):
    e, doc = etree.fromstring(d['cn39.xml']), fitz.open(stream=d['cn39.pdf'], filetype='pdf')
    tt = rows(e, 'T1')
    pd = {r[0]: ncell(r) for r in choose(tt, 'PD-L1 protein expression', 2)}
    met = {r[0]: ncell(r) for r in choose(tt, 'MET pathway', 2)}
    assert sum(pd.values()) == sum(met.values()) == 39 and met == {'Abnormal':6,'Normal':33}
    ps = [txt(p) for p in e.xpath('//body//p')]
    assert any('患者肿瘤组织PD-L1蛋白中位表达水平70%' in p for p in ps)
    assert any('PD-L1蛋白高表达（≥50%）的患者占41.03%（16例）' in p for p in ps)
    assert any('MET通路异常与患者较长的OS有关' in p for p in ps)
    assert any('P=0.049' in p and 'MET通路异常' in p for p in ps)
    gow=etree.fromstring(d['gow.xml'])
    gow_abstract=' '.join(txt(p) for p in gow.xpath('//abstract//p'))
    assert all(x in gow_abstract for x in ('stage IV PSC patients','similarly poor overall survival','0.429'))
    p7=pdf_text(doc, 7)
    assert '520' in p7 and 'Abnormal Normal' in p7 and 'P=0.049' in p7 and '70%' in p7
    assert 31 in [i[0] for i in doc[6].get_images(full=True)]
    pic = fitz.Pixmap(fitz.csRGB, fitz.Pixmap(doc,31))
    assert (pic.width,pic.height,pic.n)==(2656,942,3)
    red, blue = masks(np.frombuffer(pic.samples,np.uint8).reshape(pic.height,pic.width,3))
    bands=[band(red,x) for x in (1815,1822,1830,1842,1866,1949,2000,2120)]
    assert all(a[1]+20<b[0] for a,b in zip(bands,bands[1:]))
    assert all(hi-lo<=12 for lo,hi in bands[1:])
    drops=len(bands)-1
    # Same original page, comparator: one clearly falling blue level in the field.
    bx=[band(blue,x) for x in (1822,1842,1866,1949,2000,2120)]
    assert len(set(bx))==2 and bx[0][1]+20<bx[-1][0]
    a=np.asarray(Image.open(BytesIO(d['cn39-f5.jpg'])).convert('RGB'))
    assert a.shape==(234,647,3)
    jr,jb=masks(a)
    assert np.sum(jr[59:64,566:585]) > np.sum(jb[59:64,566:585])
    assert np.sum(jb[85:91,566:585]) > np.sum(jr[85:91,566:585])
    # Round to whole percentages because axes are reconstructed from print.
    # x (=2093) corresponds near month 30; y-axis is 61 (100%) to 889 (0%).
    # Red bar may include a short censor mark: use midpoint of bounded support
    # and report just whole percentages.
    # At this column compact color support is also checked independently.
    def p(m):
        lo,hi=band(m,2093)
        return round(100*(889-(lo+hi)/2)/(889-61))
    return {'n':39,'MET':dict(reported_P=.049,larger_OS_label_in_text='Abnormal',
            red_label='Abnormal',blue_label='Normal',arm_n=met,
            original_Gow_stageIV_METex14_comparison_P=.429,
            minimum_distinct_red_drops=drops,excess_over_abnormal_n=drops-met['Abnormal'],
            blue_comparator_downward_transitions_in_same_screen=len(set(bx))-1,
            survival_percent_near_common_30mo={'red':p(red),'blue':p(blue)},
            native_page=7,native_pdf_xref=31,native_rgb_sha256=sha256(pic.samples).hexdigest()),
            'PD_L1':{'below_1percent':pd['<1%'],'at_least_1percent':pd['≥1%'],
                     'at_least_50percent':16,'reported_median_percent':70,
                     'median_rank_for_full_printed_partition':(sum(pd.values())+1)//2,
                     'median_upper_bound_percent_strict':1}}


def jtd119(d):
    e,doc=etree.fromstring(d['jtd119.xml']),fitz.open(stream=d['jtd119.pdf'],filetype='pdf')
    t1,t2=rows(e,'t1'),rows(e,'t2')
    stage=[ncell(r) for r in choose(t1,'TNM',4)]
    m=[ncell(r) for r in choose(t1,'M',2)]
    assert stage==[ncell(r) for r in choose(t2,'TNM',4)]
    assert m==[ncell(r) for r in choose(t2,'M',2)]
    assert sum(stage)==sum(m)==119
    pp=[txt(p) for p in e.xpath('//body//p')]
    assert any('all of these patients were restaged based on the 8th edition' in p for p in pp)
    assert any('1-, 3-, and 5-year survival rates between the two lymph node statuses (P<0.05, Table 2)' in p for p in pp)
    assert '0.081' in pdf_text(doc,4) and 'P<0.05, Table 2' in pdf_text(doc,6)
    norm=fitz.open(stream=d['iaslc8.pdf'],filetype='pdf')
    stage_group_pdf_pages=[i for i in range(1,len(norm)+1)
                            if all(s in pdf_text(norm,i) for s in ('M1a','M1b','M1c','IVA','IVB'))]
    assert stage_group_pdf_pages
    n=choose(t2,'N',2)
    ps=[float(n[0][i]) for i in (3,6,9)]
    groups={'Tumor diameter':2,'TNM':4,'T':2,'N':2,'M':2}
    def risks(row):
        p=[float(row[i]) for i in ((2,5,8) if len(row)>5 else (2,3,4))]
        z=ncell(row)
        k=[]
        for v in p:
            matches=[x for x in range(z+1) if abs(100*x/z-v) < 0.050000001]
            assert len(matches)==1, (z,v)
            k.extend(matches)
        return k
    ctot={g:np.sum([risks(r) for r in choose(t2,g,k)], axis=0).tolist() for g,k in groups.items()}
    overall=next(row for row in t2 if row[0]=='Overall')
    assert all(risks(overall)==v for v in ctot.values())
    st2=[risks(r) for r in choose(t2,'TNM',4)]
    m2=[risks(r) for r in choose(t2,'M',2)]
    assert np.sum(st2[:3],axis=0).tolist()==m2[0] and st2[3]==m2[1]
    comparator=etree.fromstring(d['comment.xml'])
    comment=[txt(p) for p in comparator.xpath('//body//p') if 'Zhao' in txt(p)]
    assert any('119 patients' in pp and 'T staging and M staging' in pp for pp in comment)
    counts=[risks(r)[0] for r in n]
    endpoint=[[f,ncell(row)-f] for f,row in zip(counts,n)]
    return {'stage_counts_I_II_III_IV':stage,'M_counts_M0_M1':m,
            'minimum_discordant_if_same_AJCC8_staging_snapshot':abs(stage[-1]-m[-1]),
            'iaslc_pdf_pages_with_IV_mapping':stage_group_pdf_pages,
            'integer_count_agreement_at_1_3_5_year':{'TNM_I_II_III_and_M0':m2[0],'TNM_IV_and_M1':m2[1]},
            'N_table_P_at_1_3_5_year':ps,'N_1year_endpoint_counts':endpoint,
            'illustrative_endpoint_P_not_time_to_event':{
                 'Pearson':float(chi2_contingency(endpoint,correction=False).pvalue),
                 'Yates':float(chi2_contingency(endpoint,correction=True).pvalue),
                 'Fisher_two_sided':float(fisher_exact(endpoint).pvalue)},
            'all_5_partition_integer_sum_at_1_3_5_year':ctot}


def ngs7(d):
    e,doc=etree.fromstring(d['ngs7.xml']),fitz.open(stream=d['ngs7.pdf'],filetype='pdf')
    keys,*rr=rows(e,'Tab2')
    sums={name:int(sum(r[keys.index(name)]=='+' for r in rr)) for name in ('CK','CK7','Vimentin','EMA','P63','CK5/6','TTF-1','CgA')}
    cap=txt(e.xpath('//fig[@id="Fig2"]/caption')[0])
    pp=[txt(p) for p in e.xpath('//body//p')]
    assert any('Six cases were reactive to CK7 (85.7%)' in p for p in pp)
    assert 'negative for CK7 staining' in cap and 'All 7 cases were reactive to vimentin and cytokeratin' in cap
    assert 'Immunohistochemical results for the 7' in pdf_text(doc,5)
    assert 'negative for CK7 staining' in pdf_text(doc,6)
    assert any('cytokeratins, including cytokeratin (CK) and cytokeratin 7 (CK7)' in txt(p)
               for p in e.xpath('//abstract/p'))
    return {'n':len(rr),'table_positive_counts':sums,'CK7_results_or_Fig2_caption_positive':6,
            'CK7_abstract_positive':7,'CK_or_Vimentin_positive_in_Fig2_and_table':7}


def om86(d):
    e,doc=etree.fromstring(d['om86.xml']),fitz.open(stream=d['om86.pdf'],filetype='pdf')
    p=[txt(y) for y in e.xpath('//body//p')]
    ch=[txt(y) for y in e.xpath('//fig[@id="fig3"]/caption//p')]
    has=lambda s,series:any(s in z for z in series)
    assert has('1,681 differentially expressed proteins (Wilcoxon rank-sum test',p)
    assert has('3,221 differentially expressed phosphosites (Wilcoxon rank-sum test',p)
    assert has('all 74 tumor-NAT pairs',p)
    assert sum('Wilcoxon rank-sum test' in z for z in ch)>=2
    meth='Differential expression analysis was performed for tumors and paired NATs using the Wilcoxon signed-rank test'
    assert has(meth,p)
    assert pdf_text(doc,7).count('Wilcoxon rank-sum test')>=2 and meth in pdf_text(doc,26)
    ar=etree.HTML(d['omix.html'])
    ov=txt(ar)
    assert 'OMIX007422' in ov and re.search(r'controlled.?access',ov,re.I)
    return {'paired_tumor_NAT_n_reported':74,'discovery_patients':86,
            'differential_proteins_reported':1681,'differential_phosphosites_reported':3221,
            'fig3A_E_and_results_test':'Wilcoxon rank-sum','STAR_methods_test':'Wilcoxon signed-rank',
            'archive':'OMIX007422 Controlled-access'}


def main():
    a=ArgumentParser()
    a.add_argument('--cache',type=Path,default=Path('psc-sources'))
    a.add_argument('--output',type=Path)
    a.add_argument('--download',action='store_true')
    z=a.parse_args()
    spec=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    if z.download: z.cache.mkdir(exist_ok=True,parents=True)
    d={}
    for src in spec['inputs']:
        p=z.cache/src['file']
        if z.download and not p.exists():
            req=Request(src['url'],headers={'User-Agent':'Mozilla/5.0'})
            with urlopen(req,timeout=60) as r: p.write_bytes(r.read())
        b=p.read_bytes()
        assert (len(b),sha256(b).hexdigest())==(src['bytes'],src['sha256']), src['file']
        d[src['file']]=b
    out={key:fun(d) for key,fun in [('Chen39',cn39),('Zhao119',jtd119),('Tianjin7',ngs7),('Sun86',om86)]}
    s=json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False)+'\n'
    if z.output: z.output.write_text(s,encoding='utf-8')
    else: print(s,end='')


if __name__=='__main__':
    main()
