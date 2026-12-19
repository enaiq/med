#!/usr/bin/env python3
"""Local-source AutoPET/citation audit. Emits only aggregate counts, statistics and publication positions."""
import argparse
import csv
from collections import Counter, defaultdict
from itertools import combinations, product
import json
import math
from pathlib import Path
import re
import statistics as stat
import subprocess
from lxml import html

here = Path(__file__).resolve().parent

def read_selected(p, keys, delimiter=','):
    """Read only the stated fields; never retain or print complete rows."""
    with p.open(encoding='utf-8-sig', newline='') as f:
        table = csv.reader(f, delimiter=delimiter)
        head = next(table)
        cols = [head.index(k) for k in keys]
        for row in table:
            if row:
                yield tuple(row[i] for i in cols)

def metadata(cache, pub):
    psma = defaultdict(Counter)
    studies = set()
    ages = []
    for donor, visit, tracer, age in read_selected(cache/'psma-meta.tsv',
            ['case_identifier_number','study_date','pet_radionuclide','Age_at_Imaging'],'\t'):
        assert (donor, visit) not in studies
        studies.add((donor,visit))
        assert tracer in ('18F','68Ga')
        psma[donor][tracer] += 1
        if tracer == '18F':
            ages.append(int(age))
    psma_summary = {}
    for tracer in ('18F','68Ga'):
        v = Counter(x[tracer] for x in psma.values() if x[tracer])
        psma_summary[tracer] = {
            'exams': sum(k*n for k,n in v.items()), 'donors': sum(v.values()),
            'exam_multiplicity_histogram': dict(sorted(v.items()))
        }
    f18 = [x['18F'] for x in psma.values() if x['18F']]
    assert len(f18) == 253 and sum(f18) == 369 and len(psma) == 378 and len(studies) == 597
    capacity = sum(k == 1 for k in f18)
    age = [stat.mean(ages),stat.pstdev(ages),min(ages),max(ages)]
    assert [round(v,2) for v in age] == pub['fang']['f18_age_printed']
    # Constructive limits: 100 singleton exams can be a clean test; all 100 can
    # also be chosen from multi-exam donors while reserving one exam per donor.
    assert capacity >= 100 and sum(k-1 for k in f18) >= 100
    fdg = {}
    for subject, study, label in read_selected(cache/'fdg-meta.csv',
            ['Subject ID','Study UID','diagnosis']):
        if study in fdg:
            assert fdg[study] == (subject,label)
        else:
            fdg[study] = (subject,label)
    fdgby = defaultdict(Counter)
    for person,label in fdg.values():
        fdgby[label][person] += 1
    fdg_summary = {k:{'exams':sum(v.values()),'donors':len(v),
                       'exam_multiplicity_histogram':dict(sorted(Counter(v.values()).items()))}
                   for k,v in sorted(fdgby.items())}
    assert len(fdg) == 1014 and len({p for p,l in fdg.values()}) == 900
    return {
      'PSMA_total_exams_and_donors':[len(studies),len(psma)], 'PSMA_by_tracer':psma_summary,
      'PSMA_donors_present_in_both_tracers':sum(len(c)==2 for c in psma.values()),
      'Fang_F18_aggregate_age_mean_population_SD_min_max':age,
      'Fang_F18_age_four_printed_values_match':True,
      'Fang_F18_if_visit_partition_269_vs100_test_exams_with_donor_in_269_possible_range':[0,100],
      'FDG_total_exams_and_donors':[len(fdg),len({p for p,l in fdg.values()})], 'FDG_by_diagnostic_label':fdg_summary,
    }

def text(node):
    return ' '.join(node.text_content().split())

def audit_fang(cache,pub):
    src = html.fromstring((cache/'fang-table1.html').read_bytes())
    rows = [[text(td) for td in tr.xpath('./th | ./td')] for tr in src.xpath('//table[1]//tr')]
    assert rows[0][0] == 'Number of subjects'
    assert [int(x) for x in rows[1]] == [pub['fang'][k] for k in
        ('f18_psma_subjects_printed','fdg_subjects_printed','ga68_subjects_printed')]
    assert [float(x) for x in re.findall(r'\d+(?:\.\d+)?',rows[3][1])] == pub['fang']['f18_age_printed']
    s=text(html.fromstring((cache/'fang.html').read_bytes()))
    assert '233: 36: 100' in s and 'bounding boxes were generated' in s and 'during training and testing' in s
    return {'checked_table1_row_labels':[rows[0][0],rows[2][0],rows[3][0],rows[4][0]],
            'printed_subject_counts_in_F18PSMA_F18FDG_Ga68PSMA_order':list(map(int,rows[1])),
            'prompt_generated_from_ground_truth_at_test':True}

def audit_hio(cache,pub):
    src = html.fromstring((cache/'hio.html').read_bytes())
    scopes = []
    row_huang = None
    for i in (1,2,3):
        t=html.fromstring((cache/f'hio-tab{i}.html').read_bytes())
        refs = []
        for tr in t.xpath('//table[1]//tbody/tr'):
            a = [text(c) for c in tr.xpath('./td')]
            if not a: continue
            m=re.search(r'\[(\d+)\]',a[0])
            if m:
                v=int(m[1]); refs.append(v)
                if v==30: row_huang=a
        assert len(refs)==len(set(refs))
        scopes.append(set(refs))
    assert row_huang is not None
    assert row_huang[1]=='DLBCL' and '310' in row_huang[2] and 'r = 0.91' in row_huang[-1]
    s=text(src)
    for literal in ('53 articles','segmentation and automated quantification (n = 22)',
                    'pathological subtyping (n = 11)','evaluation (n = 24)'):
        assert literal in s, literal
    unique=set.union(*scopes)
    doi_set=set()
    for n in unique:
        q=src.xpath('//*[@id=$ID]', ID='ref-CR'+str(n))
        assert len(q)==1
        x={u.partition('doi.org/')[2].lower() for u in q[0].xpath('.//a/@href') if 'doi.org/' in u}
        assert len(x)==1
        doi_set.update(x)
    return {'published_methods_included_and_domain_counts':pub['hio']['included_and_domain_counts_printed'],
            'table1_2_3_original_study_row_counts':[len(x) for x in scopes],
            'between_table_duplicate_reference_numbers':sorted(set.union(*(a&b for a,b in combinations(scopes,2)))),
            'unique_table_reference_count':len(unique),'unique_table_DOI_count':len(doi_set),
            'huang_hio_row_sample_and_correlation':' '.join((row_huang[1],row_huang[2],row_huang[-1]))}

def harmonic(x,y):
    return 2*x*y/(x+y)

def t_four_two_sided(t):
    y=t/math.sqrt(t*t+4)
    return 1-1.5*y+.5*y**3

def dice_tables(pubs):
    out={}
    for cohort, rows in pubs.items():
        ours=rows[-1]
        assert ours[0]=='Ours'
        items=[]
        tests=[]
        for row in rows:
            name,d,ds,r,rs,p,ps,mark_d,mark_r,mark_p,asd,asds,hd,hds,mark_asd,mark_hd=row
            e=.00005
            smin=p+r-2*e-2*(ps+rs+2*e)
            assert smin>0
            lo=(p+r-2*e)/2-((abs(p-r)+2*e)**2+(ps+rs+2*e)**2)/(2*smin)
            hi=harmonic(p+e,r+e)
            direction='below' if d+e<lo else 'above' if d-e>hi else 'inside'
            items.append({'method':name,'printed_Dice':d,'common_fold_Dice_interval':[lo,hi],
                          'printed_rounding_interval_relative_to_bound':direction})
            for j,k,l,m,w in (
                (1,2,7,'Dice',.00005),(3,4,8,'Sensitivity',.00005),(5,6,9,'Precision',.00005),
                (10,11,14,'ASD',.005),(12,13,15,'HD95',.005)):
                if not row[l]: continue
                threshold={'*':.05,'**':.01}[row[l]]
                delta=max(0,abs(row[k]-ours[k])-2*w)
                if not delta: continue
                t=math.sqrt(5)*(abs(row[j]-ours[j])+2*w)/delta
                lowp=t_four_two_sided(t)
                if lowp>=threshold:
                    tests.append({'method':name,'metric':m,'printed_mark':row[l],
                                  'smallest_possible_two_sided_p_bound':lowp})
        out[cohort]={'dice_rows':items,'star_rows_exceeding_bound_if_five_fold_pairs':tests}
    return out

def tmtv(h):
    out=[]
    for i,n in enumerate(h['region_sample_sizes']):
        mx,my,m=h['section32_mean_pred_gt_diff'][i]
        sx,sy,sd=h['section32_sd_pred_gt_diff'][i]
        a,reported=h['section32_mae_mean_sd'][i]
        corr=lambda x,y,z: (x*x+y*y-z*z)/(2*x*y)
        abssd=lambda s,d,u: math.sqrt(s*s+n/(n-1)*(d*d-u*u))
        # On the printed rectangular intervals here these functions are
        # monotone in each argument (derivatives have fixed signs).
        pc=[corr(x,y,z) for x,y,z in product(*((s-.005,s+.005) for s in (sx,sy,sd)))]
        ac=[abssd(x,y,z) for x,y,z in product(*((s-.005,s+.005) for s in (sd,m,a)))]
        q=h['figure8_fold_r2'][i]
        out.append({
          'pooled_r_from_variance_identity_if_same_cases':corr(sx,sy,sd),
          'pooled_r_input_rounding_interval':[min(pc),max(pc)],
          'fig8_equal_fold_mean_R_squared':stat.mean(q),
          'fig8_equal_fold_mean_positive_r_interval':[
              stat.mean(math.sqrt(v-.005) for v in q),stat.mean(math.sqrt(v+.005) for v in q)],
          'signed_error_mean_from_printed_mean_difference':mx-my,
          'abs_error_SD_recomputed_if_same_cases_and_sample_SD':abssd(sd,m,a),
          'abs_error_SD_recomputed_rounding_interval':[min(ac),max(ac)],
          'abs_error_SD_printed':reported
        })
    return dict(zip(('private','autopet'),out))

def checks_huang(cache,pub):
    original=subprocess.check_output(['pdftotext','-layout',str(cache/'huang-response.pdf'),'-'],text=True)
    assert len(original.split('\f'))>=42
    for x in ('123.42 ± 61.84','1069.17 ± 1699.52','360.03','1961.38','0.89 and 0.75',
              'We evaluated TMTV'):
        assert x in original, x
    publisher=cache/'huang-publisher-abstract.html'
    if publisher.exists():
        norm=text(html.fromstring(publisher.read_bytes()))
        for x in ('0.7441','0.7512','0.91 (private dataset)','0.86 (autoPET)','0.89 and 0.75'):
            assert x in norm, x
    for cohort, rows in pub['huang']['tables'].items():
        for row in rows:
            for mean,sd in zip(row[1:7:2],row[2:7:2]):
                pattern=rf'{mean:.4f}\s*±\s*{sd:.4f}'.replace('.','\\.')
                if mean==.6924: pattern=pattern.replace('0\\.6924','0\\.\\s*6924')
                assert re.search(pattern,original), (cohort,row[0],pattern)
    code=(cache/'huang-utils.py').read_text()
    main=(cache/'huang-main.py').read_text()
    assert all(x in code for x in ('2.0 * intersection / (union + 1e-7)','tp / (tp + fp + 1e-7)','tp / (tp + fn + 1e-7)'))
    assert 'test_outputs_list = torch.cat(test_outputs_list)' in main
    return {'tmtv':tmtv(pub['huang']),'fold_tables':dice_tables(pub['huang']['tables']),
            'released_test_code_uses_common_pooled_counts':True}

def main(cache):
    pub=json.loads((here/'published-values.json').read_text())
    return {'source_fdg_psma':metadata(cache,pub), 'fang':audit_fang(cache,pub),
            'hio':audit_hio(cache,pub),'huang':checks_huang(cache,pub)}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cache',type=Path,required=True)
    a=p.parse_args()
    print(json.dumps(main(a.cache),indent=2,sort_keys=True,ensure_ascii=False))
