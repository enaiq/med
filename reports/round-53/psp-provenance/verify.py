#!/usr/bin/env python3
"""Recompute an aggregate audit from the frozen public version of record.
Python 3.9+, Pillow, and Poppler pdftotext/pdfimages. No patient-level exports.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal as D, ROUND_HALF_UP
from hashlib import sha256
import json
from math import erfc, sqrt
from pathlib import Path
import re
import subprocess
from collections import Counter
from tempfile import TemporaryDirectory
from PIL import Image
import unicodedata as ud
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
META = json.loads((HERE / 'sources.json').read_text())['contents']
DOMAINS = ['PSPrs-' + s for s in ['I', 'II', 'III', 'IV', 'V', 'VI']]
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

def read_input(cache, name, offline):
    p = cache / name
    m = META[name]
    if not p.exists():
        if offline:
            raise FileNotFoundError(p)
        with urlopen(Request(m['url'], headers={'User-Agent': 'Mozilla/5.0 (reproducibility audit)'}), timeout=40) as resp:
            blob = resp.read()
        if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
            raise ValueError('Download changed: ' + name)
        p.write_bytes(blob)
    blob = p.read_bytes()
    if sha256(blob).hexdigest() != m['sha256'] or len(blob) != m['bytes']:
        raise ValueError('Source does not match frozen original: ' + name)
    return p

def flat(s):
    return ' '.join(ud.normalize('NFKC', s).split())

def compact(s):
    return ''.join(flat(s).split())

def text(element):
    return flat(''.join(element.itertext()))

def pdf(path, first=None, last=None):
    pages = ['-f', str(first), '-l', str(last or first)] if first is not None else []
    return ud.normalize('NFKC', subprocess.check_output(['pdftotext', '-layout', *pages, str(path), '-'], text=True, encoding='utf-8'))

def strip_suffix(s, marker):
    return s[:-1] if s.endswith(marker) else s

def rows_jats(r, id_, footnote=None):
    b = r.find(f'.//table-wrap[@id="{id_}"]')
    return b, {strip_suffix(text(row[0]), footnote) if footnote else text(row[0]): [text(x) for x in row[1:]]
               for row in b.findall('.//tbody/tr')}

def rows_word(b):
    def wc(cell):
        return flat(''.join(t.text or '' for t in cell.iter(W+'t')))
    return {wc(t[0]): [wc(x) for x in t[1:]] for row in b.findall(W+'tr') if (t := row.findall(W+'tc'))}

def mean(field):
    return D(re.match(r'\s*(-?\d+\.\d+)', field)[1])

def attested_means(table, col):
    return {name: mean(table[name][col]) for name in ['PSPrs (total)', *DOMAINS]}

def audit_sum(means, n):
    # Common score rows and unit weights. Inclusive rounding limits are conservative.
    quantum = D('.05')
    total = means['PSPrs (total)']
    domains = [means[k] for k in DOMAINS]
    s = sum(domains)
    a, b = (total - quantum, total + quantum), (s - 6*quantum, s + 6*quantum)
    return dict(header_n=n, reported_total=str(total), reported_domains=[str(d) for d in domains], domain_sum=str(s),
                reported_total_interval=list(map(str, a)), domain_sum_interval=list(map(str, b)),
                gap_min_same_rows=str(max(D('0.00'), a[0]-b[1], b[0]-a[1])), intervals_intersect=not (a[1]<b[0] or b[1]<a[0]))

def decimal_render(frac):
    return (D(frac[0])/D(frac[1])).quantize(D('.01'), rounding=ROUND_HALF_UP)

def chi(a,b,c,d,correct=False):
    n=a+b+c+d
    gap=abs(a*d-b*c)
    if correct:
        gap=max(0,gap-n/2)
    chisq=n*gap**2/((a+b)*(c+d)*(a+c)*(b+d))
    return erfc(sqrt(chisq/2))

def hong(files):
    h=ET.parse(files['HK.xml'])
    lu=ET.parse(files['LU.xml'])
    h_pdf=pdf(files['HK.pdf'],9)
    hk_t, hk=rows_jats(h,'tbl1','c')
    assert 'Healthy controls were assigned a score of 0 for these items.' in text(hk_t)
    assert 'Data are expressed as means (standard deviations)' in text(hk_t)
    for key in ['PSPrs (total)',*DOMAINS]:
        line_pat=r'^.*?\b'+re.escape(key)+r'c[^\S\n]+([^\n]*)$'
        s=re.search(line_pat,h_pdf,re.M)[1]
        pulled=[D(x) for x in re.findall(r'(\d+\.\d)\s*\(\d+\.\d\)',s)]
        assert pulled == [mean(v) for v in hk[key]], (key,pulled,hk[key])
    assert 'Table 1: The comparison between subtypes in the discovery set.' in flat(h_pdf)
    assert '84' in text(h.find('.//sec[@id="sec2.2"]')) and '64' in text(h.find('.//sec[@id="sec2.2"]'))
    assert 'May 2019 and January 2022' in text(h.find('.//sec[@id="sec2.2"]'))
    assert 'follow-up' in text(h.find('.//sec[@id="sec2.2"]'))
    assert '140 and 28' in text(h.find('.//sec[@id="sec2.5"]'))
    assert '10.1007/s00259-022-06104-0' in text(h.find('.//ref[@id="bib15"]'))
    assert 'A clinical rating scale for progressive supranuclear palsy' in text(h.find('.//ref[@id="bib24"]'))
    assert 'The PSPRS comprises 28 items in six areas.' in flat(pdf(files['GOLBE.pdf'],3))
    assert '0 (normal) to 100' in flat(pdf(files['GOLBE.pdf'],3))
    with ZipFile(files['HK-mmc1.docx']) as z:
        doc=ET.fromstring(z.read('word/document.xml'))
    word_tables=[rows_word(t) for t in doc.iter(W+'tbl')]
    s1,s2=word_tables[:2]
    assert ['20','148'] == s1['Number'][:2] and ['28','14'] == s2['Number'][:2]
    assert 'a Chi-square test' in flat(' '.join(t.text or '' for t in doc.iter(W+'t')))
    measurements = {f'T1_subtype{i}':audit_sum(attested_means(hk,i),n) for i,n in enumerate(map(int,hk['Number']))}
    measurements.update({'S1_PSP':audit_sum(attested_means(s1,1),int(s1['Number'][1])),
                         **{f'S2_subtype{i+1}':audit_sum(attested_means(s2,i),int(s2['Number'][i])) for i in (0,1)}})
    assert [k for k,v in measurements.items() if not v['intervals_intersect']] == ['T1_subtype1','S1_PSP','S2_subtype1']
    used_counts=[sum(map(int,s.split('/'))) for s in hk['Clinical subtypes (PSP-RS/PSP-non-RS)']]
    assert used_counts==[3,79,42] and [int(x) for x in hk['Number']]==[14,80,46]
    _, lt=rows_jats(lu,'Tab1')
    lp=pdf(files['LU.pdf'],5)
    assert '83/65' in lp and '6/14' in lp and '43/41' in lp and '40/24' in lp
    assert 'May 2019 and January 2022' in text(lu.find('.//sec[@id="Sec3"]'))
    assert lt['Number of subjects'][:4]==['148','84','64','20']
    assert lt['Sex (men/women)'][:4]==['83/65','43/41','40/24','6/14']
    source_n, control_n = 148,20
    f0 = int(lt['Sex (men/women)'][3].split('/')[1]); f1 = int(lt['Sex (men/women)'][0].split('/')[1]); display_f0, display_f1, display_p=map(mean,s1['Proportion female'])
    assert [display_f0, display_f1, display_p]==[D('.70'),D('.43'),D('.028')]
    assert [i for i in range(control_n+1) if decimal_render((i,control_n))==display_f0] == [f0]
    vals = []
    for count in range(1,source_n):
        p = chi(f0,control_n-f0,count,source_n-count)
        yates = chi(f0,control_n-f0,count,source_n-count,True)
        proportion = decimal_render((count,source_n))
        if proportion==display_f1 or D(str(p)).quantize(D('.001'))==display_p or count==f1:
            vals.append({'PSP_female_aggregate':count,'rounded_fraction':str(proportion),'pearson_p':round(p,12),'chi2_yates_p':round(yates,12)})
    assert [v['PSP_female_aggregate'] for v in vals]==[63,64,65]
    assert round(chi(41,43,24,40),2)==.17
    return dict(scoring=measurements, sample_flow=dict(enrolled_PSP=148,enrolled_HC=20,discovery=140,test=28,discovery_psp_by_subtype=used_counts,discovery_HC=16,test_PSP=24,test_HC=4),
                female=dict(S1_printed_PSP=str(display_f1), S1_printed_HC=str(display_f0),S1_printed_p=str(display_p),Liu2023_PSP_female=f1,Liu2023_HC_female=f0,compatible_when_read_columnwise=vals),
                controls=dict(Liu2023_female_ratio_pearson_rounded=round(chi(14,6,65,83),2),Liu2023_subtypes_pearson_rounded=round(chi(41,43,24,40),2)))

def history_panel(path):
    """Coordinates are of publisher rasters; 0-based axes, origin top left.
    Probe the history panel above its permissible scale, beyond axis/legend.
    Keep only the vertical displacement and segmentation diagnostics.
    """
    with Image.open(path) as original:
        im=original.convert('RGB')
    w,h=im.size
    sx,sy=w/789,h/816
    assert (w,h) in ((789,816),(1659,1715))
    def pixels(box):
        a,b,c,d=box
        return ((x,y,im.getpixel((x,y))) for x in range(round(a*sx),round(c*sx)) for y in range(round(b*sy),round(d*sy)))
    levels=(0,10,20,30,40)
    cursor=[]
    for level in levels:
        gp=354-level*139/40
        counts=Counter(y for _,y,p in pixels((28,gp-3,34,gp+4)) if max(p)<115)
        maximal=max(counts.values())
        assert maximal>=3
        ties=[y for y in counts if counts[y]==maximal]
        cursor.append((sum(ties)/len(ties),maximal))
    mean_y=sum(y for y,_ in cursor)/5
    slope=sum((level-20)*(y-mean_y) for level,(y,_) in zip(levels,cursor))/1000
    intercept=mean_y-20*slope
    assert max(abs(intercept+slope*t-y) for t,(y,_) in zip(levels,cursor)) <= .7
    # At least one publication marker lies well above the y=24 level.
    above={(x,y) for x,y,p in pixels((42,222,236,266)) if p[2]-p[0]>40 and p[1]-p[0]>30 and p[2]>160}
    found=set(above)
    n_components=0
    while found:
        todo=[found.pop()]; n_components+=1
        while todo:
            x,y=todo.pop()
            for dx in (-1,0,1):
                for dy in (-1,0,1):
                    n=(x+dx,y+dy)
                    if n in found:
                        found.remove(n);todo.append(n)
    assert n_components==1
    y_mean=sum(y for x,y in above)/len(above)
    ymin,ymax=min(y for x,y in above),max(y for x,y in above)
    est=(y_mean-intercept)/slope
    assert 32.8<=est<=33.2 and (ymax+sy-intercept)/slope>31
    scores=sorted((t-intercept)/slope for t in (ymin-sy,ymax+sy))
    return dict(width=w,height=h,tick_ordinates_y=dict(zip(levels,[y for y,_ in cursor])),
                axis_step_per_score=round(slope,5),axis_y_at_0_score=round(intercept,5), component_pixel_count=len(above),
                component_count_in_high_box=n_components,component_y_bounds=[ymin,ymax],component_y_centroid=round(y_mean,5),
                estimated_marker_y_value=round(est,5),conservative_pixel_interval=list(map(lambda s:round(s,5),scores)),
                input_sha256=sha256(path.read_bytes()).hexdigest())

def figure(files):
    h_pdf=pdf(files['HK.pdf'],10)
    assert 'Partial correlations between SuStaIn stages and PSPrs scores' in flat(h_pdf)
    label='maximum of 24 points, the mentation area'
    assert label in flat(pdf(files['GOLBE.pdf'],3))
    jpg=history_panel(files['HK-gr4.jpg'])
    with TemporaryDirectory() as d:
        prefix=Path(d)/'fig'
        subprocess.run(['pdfimages','-f','10','-l','10','-j',str(files['HK.pdf']),str(prefix)],check=True)
        alt=history_panel(prefix.with_name('fig-000.jpg'))
    return dict(fig4_history_label='PSPrs-I (history)',scale_history_max=24,PDF_page=10,PMCOA_figure_jpg=jpg,PDF_embedded_jpg=alt)

def liang(files):
    p=[None]+[compact(pdf(files['china-167.pdf'],i)) for i in range(1,7)]
    assert '64.5±9.0' in p[1] and '64.5±9.0' in p[2] and '64.9±9.0' in p[4]
    assert '诊断标准[7]及2003年修订版将PSP分为可疑、拟' in p[2]
    assert '167例患者中11例可疑,52例拟诊,104' in p[3]
    assert '仅5例患者经病理检查确诊' in p[4]
    assert '[41]ZHUMW,LIUJ,ARZBERGERT' in p[5]
    assert '[54]韩仲谋,王阳,张为西' in p[6]
    l=ET.parse(files['LITVAN.xml'])
    assert 'Definite PSP requires a history of probable or possible PSP and histopathologic evidence of typical PSP.' in text(l.find('.//Abstract'))
    z=flat(pdf(files['ZH-pub.pdf'],1))
    assert 'three Chinese cases' in z and 'Cervical spinal cords in cases 2' in z
    src=files['ZH2013.html'].read_text(encoding='utf-8')
    assert '临床确诊的PSP-RS' in src and '5例患者均符合2016年' in src
    # Fig. 1: document-level flow, used as a negative control for arithmetic errors.
    exclusions=(75,54,36,15,7,5,3,3,3)
    assert 612-320==292 and 292-sum(exclusions)==91 and 91-33==58 and 65-8+1==58
    return dict(total_case_entries=167,possible_named=11,probable_named=52,confirmed_named=104,pathology_confirmed_named=5,
                minimum_unmatched_to_pathology_definition=104-5,upper_bound_pathology_confirmed_of_104_percent=round(100*5/104,6),
                onset_age={'abstract_and_results':'64.5 (9.0)','discussion':'64.9 (9.0)','rounded_gap_min':'0.30'},
                literary_screen=dict(found=612,duplicates_documents=320,screen_titles=292,screen_full_text=91,included=58),
                positive_controls=dict(Zhu_2015_included_pathology_patients=3, Han_2018_clinically_classified_patients=5))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--cache-dir',type=Path,default=HERE/'_source-cache')
    ap.add_argument('--out',type=Path,default=HERE/'recomputed.json')
    ap.add_argument('--offline',action='store_true')
    args=ap.parse_args()
    args.cache_dir.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=7) as pool:
        files=dict(zip(META,pool.map(lambda n:read_input(args.cache_dir,n,args.offline),META)))
    result={'hong_pspni_2023':hong(files),'hong_fig4_image':figure(files),'liang_2022':liang(files)}
    args.out.write_text(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2)+'\n',encoding='utf-8')
    print(args.out)

if __name__=='__main__':
    main()
