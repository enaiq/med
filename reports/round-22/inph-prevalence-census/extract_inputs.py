#!/usr/bin/env python3
"""Re-extract the numeric inputs from Fang JATS and the native supplement DOCX."""
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

def plain(node):
    return ' '.join(''.join(node.itertext()).split())

def table(source, i):
    node = source.find(f'.//table-wrap[@id="alz14525-tbl-{i:04d}"]')
    return [[plain(c) for c in row if c.tag in ('th', 'td')] for row in node.findall('.//tr')]

def word_tables(path):
    with ZipFile(path) as archive:
        root = ET.fromstring(archive.read('word/document.xml'))
    return [[[ ''.join(t.text or '' for t in c.iter(W+'t')).strip()
             for c in row.findall(W+'tc')] for row in tab.findall(W+'tr')]
            for tab in root.findall(f'./{W}body/{W}tbl')]

def number(s):
    return int(s.replace(',', ''))

def ratio(s):
    m = re.fullmatch(r'([\d.]+)\s*\(([\d,]+)/([\d,]+)\)', s)
    assert m, s
    return {'pct': m[1], 'k': number(m[2]), 'n': number(m[3])}

def pct(s):
    m = re.fullmatch(r'([\d,]+)\s*\(([\d.]+)\)', s)
    assert m, s
    return {'pct': m[2], 'k': number(m[1])}

def cum_rows(rows, is_city):
    out = []
    for row in rows:
        if not row or not row[0].startswith('≥'):
            continue
        clean = [v for v in row if v]
        assert len(clean) == 10, (row, clean)
        age, *cols = clean
        record = {'age_min': int(age.strip('≥'))}
        for i, sex in enumerate(('male','female','total')):
            n, desh, radscale = cols[3*i:3*(i+1)]
            record[sex] = {'n': number(n),
                           'DESH': {'k': number(desh)} if is_city and sex != 'total' else ratio(desh),
                           'Radscale': {'k': number(radscale)} if is_city and sex != 'total' else ratio(radscale)}
            for metric in ('DESH','Radscale'):
                entry = record[sex][metric]
                if 'n' in entry:
                    assert entry.pop('n') == record[sex]['n']
        out.append(record)
    assert [row['age_min'] for row in out] == list(range(60,95,5))
    return out

def age_matrix(rows, column_count):
    sex = None
    out = []
    for row in rows:
        if len(row) != column_count:
            continue
        clean = [v for v in row[3:] if v]
        if len(clean) != 6 or not re.fullmatch(r'\d[\d,]*', row[2]):
            continue
        if row[0]:
            sex = row[0].lower()
        if sex not in ('male','female','total'):
            continue
        out.append({'sex': sex, 'age': row[1].replace('–','-'), 'n': number(row[2]),
                    'endpoints': [pct(t) for t in clean]})
    assert len(out) == 18, out
    return out

def extract(cache):
    jats = ET.parse(cache/'fang2025.xml').getroot()
    assert jats.find('.//article-id[@pub-id-type="doi"]').text == '10.1002/alz.14525'
    s1, s2, s3, s4, s5 = word_tables(cache/'s002.docx')
    t1 = table(jats, 1)
    i_gender = next(i for i,row in enumerate(t1) if row[0] == 'Gender, n (%)')
    sex_rows = t1[i_gender+1:i_gender+3]
    assert sex_rows[0][0] == 'Male, n = 960' and sex_rows[1][0] == 'Female, n = 531'
    missing_compare = {}
    for row in s2:
        if not re.fullmatch(r'(Male|Female|\d+-\d+)',row[0]):
            continue
        missing_compare[row[0]] = dict(zip(('not_imaged','DESH','Radscale'),map(pct,row[1:4])))
    return {
        'record': {'doi':'10.1002/alz.14525','pmid':39950414,'pmcid':'PMC11826331',
                   'main_methods':'2.1, 2.3 b/c and 2.5', 'main_results':'3.4, 3.5 and 4'},
        'table1_ei_male_female': {'recorded_p':t1[i_gender][6].split()[0],
            'male':{'n':960,'EI_gt_0_3':pct(sex_rows[0][2])['k'],
                    'EI_gt_0_3_no_secondary':pct(sex_rows[0][3])['k'],
                    'EI_gt_0_3_with_secondary':pct(sex_rows[0][4])['k']},
            'female':{'n':531,'EI_gt_0_3':pct(sex_rows[1][2])['k'],
                    'EI_gt_0_3_no_secondary':pct(sex_rows[1][3])['k'],
                    'EI_gt_0_3_with_secondary':pct(sex_rows[1][4])['k']}},
        't3_s3_endpoint_order': ['DESH≥4','DESH≥5','DESH≥6','Radscale≥5','Radscale≥6','Radscale≥7'],
        'table3_sample_age_matrix': age_matrix(table(jats,3),9),
        'table4_sample_cumulative': cum_rows(table(jats,4),False),
        'table5_city_cumulative': cum_rows(table(jats,5),True),
        'supplement_S2_not_imaged_comparison': missing_compare,
        'supplement_S3_sample_age_matrix': age_matrix(s3,10),
        'supplement_S4_sample_cumulative': cum_rows(s4,False),
        'supplement_S5_city_cumulative': cum_rows(s5,True),
        'consensus': {'doi':'10.3760/cma.j.cn112137-20260415-01033','pmid':42503918,
                      'section':'第二部分 iNPH的流行病学及病理生理机制 / 一、iNPH的流行病学',
                      'printed_page_claim':2797,'printed_page_reference':2812,'reference_number':4,
                      'age_60_prevalence_pct':['2.14','2.59'],'age_90_incidence_label_pct':'7.99',
                      'approximate_city_count':134000},
        'conference': {'pdf_page':39,'first_author':'Xuhao Fang','planned_n':1838,
                       'male_pct':'61.5','median_age':'77.0','city_n':5187254,
                       'DESH_at_6_k':43,'Radscale_at_7_k':36},
    }

if __name__ == '__main__':
    cache = Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')
    print(json.dumps(extract(cache),ensure_ascii=False,indent=2))
