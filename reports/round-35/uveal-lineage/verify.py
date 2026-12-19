#!/usr/bin/env python3
"""Recover the aggregate public evidence without serializing clinical records."""
import argparse, csv, hashlib, json, re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile
import fitz
from lxml import etree, html
from scipy import stats

HERE=Path(__file__).resolve().parent
BASE='https://pmc-oa-opendata.s3.amazonaws.com/'
GEO='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='
S={}
def pm(f,n,p,loc):
    a='PMC'+n+'.1'
    S[f]=(f'{BASE}{a}/{p or a+"."+f.rsplit(".",1)[1]}',loc)
pm('sun.xml','11287857',None,'Sun 2024, Methods, Results, Fig 6–7 caption, Discussion')
pm('sun.pdf','11287857',None,'Sun 2024, original Fig 6E and 7D, and methods')
pm('sun-s7.csv','11287857','12967_2024_5421_MOESM7_ESM.csv','Supplement 7: independent publisher file replicating the Durante cohort mixed outcome and follow-up columns')
pm('cci.xml','13104511',None,'2026 Cancer Cell International, Data collection, Table 1, Fig 3; two lesions from the same patient')
pm('cci-supp.docx','13104511','12935_2026_4257_MOESM1_ESM.docx','Table S1 first Word table, eight primary entries under GSE139829 and the last column')
pm('durante-supp.pdf','6981133','41467_2019_14256_MOESM1_ESM.pdf','Supplementary Table 1 PDF p22, Metastasis and Months to Metastasis or Last Follow-up column')
pm('zhou.xml','12521093',None,'2025 Frontiers in Immunology Results §3.1 counts and Figure 1E categories')
pm('sun-f6.jpg','11287857','12967_2024_5421_Fig5_HTML.jpg','Fig 6E original figure: printed SVM AUC .813 and P .0022')
pm('sun-f7.jpg','11287857','12967_2024_5421_Fig6_HTML.jpg','Fig 7D original figure: CNN training and test comparison')
S['chinese-original.html']=('https://rs.yiigle.com/cmaid/1652387','Publisher bilingual metadata: both DC.description entries and manuscript DOI')
S['feasibility-pubmed.xml']=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21135111,22267972,25036109,34470851,31980621,33462406&retmode=xml','Six original studies: source tissue, sampling unit, and follow-up assignment')
for code in ('GSE22138','GSE58294','GSE139829','GSE138433','GSE176029'):
    for tag,arg in [('series','targ=self&view=full'),('quick','targ=gsm&view=quick')]:
        S[f'{code}-{tag}.txt']=(f'{GEO}{code}&{arg}&form=text','Official GEO series or per-GSM record: tissue, origin and groups')

def norm(el):return ' '.join(''.join(el.itertext()).split())
def read(c,f):return (c/f).read_text(encoding='utf-8-sig')
def xml(c,f):return etree.parse(str(c/f))
def one(x,pred):
    return next(z for z in x if pred(z))
def dc(c,g,head):
    s=read(c,g+'-quick.txt')
    return dict(Counter(re.findall(r'^!Sample_'+head+r' = (.*)$',s,re.M)))
def nrec(c,g):
    return len(re.findall(r'^\^SAMPLE = ',read(c,g+'-quick.txt'),re.M))
def doi(x):return x.xpath('//article-meta/article-id[@pub-id-type="doi"]/text()')[0]
def rp():
    x=xml(A,'feasibility-pubmed.xml')
    return {m.findtext('./MedlineCitation/PMID'):' '.join(norm(t) for t in m.xpath('./MedlineCitation/Article/Abstract/AbstractText')) for m in x.xpath('//PubmedArticle')}
def loci(d, words):
    return [i+1 for i,p in enumerate(d) if all(w in p.get_text() for w in words)]

def sun_bulk():
    x=xml(A,'sun.xml')
    m=one(map(norm,x.xpath('//body//p')),lambda t:'including 28 primary samples and 35 metastatic samples' in t)
    assert 'GSE58294 (including 18 primary samples and 11 metastatic samples)' in m
    p=one(map(norm,x.xpath('//body//p')),lambda t:'independent external validation dataset GSE58294' in t)
    assert '0.813' in p and '0.798' in p
    assert 'lung samples' in norm(x.xpath('//fig[@id="Fig1"]/caption')[0])
    ct=dc(A,'GSE22138','characteristics_ch1')
    ca=rp()
    assert nrec(A,'GSE22138')==63 and ct['tissue: Uveal Melanoma (eye)']==63
    assert 'enucleation of untreated patients' in read(A,'GSE22138-series.txt')
    assert '28 uveal melanomas from patients who developed liver metastases within three years' in ca['21135111']
    assert '35 tumors from patients without metastases or who developed metastases more than 3 years' in ca['21135111']
    st=dc(A,'GSE58294','characteristics_ch1')
    u=read(A,'GSE58294-series.txt')
    assert nrec(A,'GSE58294')==92 and st['tissue: blood']==92 and 'Following Cardioembolic Stroke' in u
    assert 'n = 23; 69 samples' in ca['25036109'].replace('\u200a',' ').replace('\u00a0',' ') or '69 samples' in ca['25036109']
    sizes={k:st[f'time after stroke (h): {k}'] for k in ('3','5','24','Control')}
    assert set(sizes.values())=={23}
    ids=Counter()
    for item in read(A,'GSE58294-quick.txt').split('^SAMPLE = ')[1:]:
        group=re.search(r'^!Sample_characteristics_ch1 = group: (.*)$',item,re.M)[1]
        sid=re.search(r'^!Sample_characteristics_ch1 = subject id: (.*)$',item,re.M)[1]
        ids[(group,sid)]+=1
    assert Counter((key[0],n) for key,n in ids.items())=={('Cardioembolic Stroke',3):23,('Control',1):23}
    with fitz.open(A/'sun.pdf') as d:
        loc={x:loci(d,w) for x,w in {'references_to_gse58294':['GSE58294'],'roc_figure_6_caption':['Fig. 6','Developing and validating'], 'roc_figure_7_caption':['Fig. 7','Creating a deep learning model']}.items()}
    return {'doi':doi(x),'source_Sun_printed_training_primary_metastatic_tissue':[28,35],
            'GSE22138_entire_primary_eye_samples':63,
            'GSE22138_later_recorded_metastasis_yes_no':[ct['metastasis: yes'],ct['metastasis: no']],
            'Laurent_original_early_liver_metastasis_at_most_three_years_vs_other':[28,35],
            'source_Sun_printed_validation_primary_metastatic':[18,11],
            'source_Sun_printed_external_AUC_SVM_CNN':[.813,.798],
            'GSE58294_tissue':'peripheral blood','GSE58294_sample_n':92,
            'GSE58294_case_repeated_records_and_controls':[st['group: Cardioembolic Stroke'],st['group: Control']],
            'GSE58294_independent_people_case_control':[23,23],'GSE58294_GEO_counts_by_hours_post_stroke_and_control':sizes,
            'PDF_printed_locations_1_based':loc}

def clinical_durante():
    with fitz.open(A/'durante-supp.pdf') as d:
        p=d[21].get_text(sort=True)
    compact=' '.join(p.split())
    assert 'Metastasis Follow-Up' in compact and '8 primary' in compact
    src=[]
    meta=0
    for ln in p.splitlines():
        vals=ln.split()
        if len(vals)>5 and vals[1]=='Primary':
            assert vals[-2] in ('Yes','No')
            src.append((vals[-2],int(vals[-1])))
        if len(vals)>5 and vals[1]=='Metastasis':meta+=1
    assert len(src)==8 and meta==3
    with (A/'sun-s7.csv').open() as f:
        z=list(csv.DictReader(f))
    root_head=one(z[0],lambda k:'Last' in k)
    secondary=[(j['Metastasis'],int(j[root_head])) for j in z if j['Sample\nType']=='Primary']
    assert src==secondary
    doc=ZipFile(A/'cci-supp.docx')
    xa=etree.fromstring(doc.read('word/document.xml'));w={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    tab=xa.xpath('//w:tbl',namespaces=w)[0]
    out=[]
    ge=''
    for rr in tab.xpath('./w:tr',namespaces=w):
        row=[''.join(td.xpath('.//w:t/text()',namespaces=w)).strip() for td in rr.xpath('./w:tc',namespaces=w)]
        if row[0]:ge=row[0]
        out.append((ge,row[2],row[-1]))
    assert out[0][-1]=='Months to Metastasis'
    imp=[int(t) for geo,typ,t in out if geo=='GSE139829' and typ=='Primary']
    assert imp==[t for _,t in src]
    x=xml(A,'cci.xml')
    m=one(map(norm,x.xpath('//body//p')),lambda t:'all primary UM samples in GSE139829' in t)
    assert 'progressed to metastasis within two years' in m and 'within five years' in m
    assert 'samples in GSE176029 were from one patient' in ' '.join(map(norm,x.xpath('//body//p')))
    kinds=dict(Counter((g,s) for g,s,_ in out[1:]))
    censor=[t for k,t in src if k=='No']
    return {'doi':doi(x),'original_primary_n':len(src),'original_metastatic_specimens_n':meta,
            'primary_documented_events':sum(k=='Yes' for k,_ in src),'primary_result_not_event_at_latest_visit':len(censor),
            'primary_right_censor_less_than_24_months':sum(k=='No' and t<24 for k,t in src),
            'all_time_ranks_identical_to_recoded_public_table':True,
            'source_same_flag_and_time_sequence_as_2024_independent_public_representation':True,
            'actual_input_specimens':{'primary_from_GSE138433':kinds['GSE138433','Primary'],
                                      'metastatic_from_GSE176029':kinds['GSE176029','Metastasis'],
                                      'metastatic_from_GSE139829':kinds['GSE139829','Metastasis']},
            'GSE176029_metastatic_tissues_from_one_donor':nrec(A,'GSE176029')}

def chinese():
    x=html.parse(str(A/'chinese-original.html'))
    source=x.xpath('//meta[@name="DC.description"]/@content')
    cn,en=source[0],source[1]
    z=x.xpath('//meta[@name="citation_doi"]/@content')[0]
    assert re.search(r'17例恶变低危和11例恶变高危.+?分别为(?:分别为)?5例和9例',cn)
    assert re.search(r'17 low-risk and 11 high-risk nevi.+?9 low-risk nevi \(29.4%\) and 5 high-risk nevi \(81.8%\)',en)
    assert re.search(r'²=7.34.+?0.018',en,re.S)
    def compare(k,l):
        p=stats.chi2_contingency([[k,17-k],[l,11-l]],correction=False)
        f=stats.fisher_exact([[k,17-k],[l,11-l]],alternative='two-sided')
        return {'positive_counts':[k,l],'percent_rounded':[round(k/17*100,2),round(l/11*100,2)],
                'Pearson_chisq_and_P':[float(p.statistic),float(p.pvalue)],'Fisher_p_two_sided':float(f.pvalue)}
    return {'doi':z,'low_high_total':[17,11],'recorded_result_percentages':[29.4,81.8],
            'Chinese_published':compare(5,9),'English_published':compare(9,5),
            'chi2_and_reported_P':[7.34,.018]}

def zhou():
    x=xml(A,'zhou.xml')
    p=one(map(norm,x.xpath('//body//p')),lambda t:'9 primary samples and 2 metastatic samples' in t)
    identifiers=[z.split(' = ')[1].split('_',1)[0] for z in read(A,'GSE139829-quick.txt').splitlines() if z.startswith('!Sample_title = ')]
    assert sum(v in p for v in identifiers)==11
    ct=dc(A,'GSE139829','characteristics_ch1')
    return {'doi':doi(x),'printed_opening_primary_metastatic':[9,2],'GEO_primary_metastatic':[ct['sample type: primary'],ct['sample type: metastatic']],
            'printed_Fig1E_legend_primary_metastatic':[8,3]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--cache',type=Path,default=HERE/'_cache')
    p.add_argument('--offline',action='store_true')
    p.add_argument('--record-manifest',action='store_true')
    p.add_argument('--out',type=Path,default=HERE/'results.json')
    a=p.parse_args()
    global A
    A=a.cache
    A.mkdir(parents=True,exist_ok=True)
    def get(k):
        u,l=S[k];f=A/k
        if not f.exists():
            if a.offline:raise FileNotFoundError(f)
            with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0','Accept-Encoding':'identity'}),timeout=65) as res:
                f.write_bytes(res.read())
        b=f.read_bytes()
        out={'url':u,'locator':l,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
        if k=='chinese-original.html':
            e=html.fromstring(b)
            normalized=e.xpath('//meta[@name="DC.description"]/@content')
            out['stable_bilingual_metadata_sha256']=hashlib.sha256(json.dumps(normalized,ensure_ascii=False).encode()).hexdigest()
        return k,out
    with ThreadPoolExecutor(12) as ex:r=dict(ex.map(get,S))
    s=HERE/'sources.json'
    if a.record_manifest:
        s.write_text(json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
    else:
        orig=json.loads(s.read_text())
        for key,v in orig.items():
            h='stable_bilingual_metadata_sha256' if key=='chinese-original.html' else 'sha256'
            if r[key][h]!=v[h]:raise ValueError(f'Recorded content changed: {key}')
    out={'sun_validation_source':sun_bulk(),'right_censoring_recoded':clinical_durante(),
         'Chinese_bilingual_risk_group':chinese(),'GSE139829_miscategorized_printed_n':zhou()}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
