#!/usr/bin/env python3
"""Deterministic reconstruction from publication aggregates; optional input authentication."""
from argparse import ArgumentParser
from datetime import date,timedelta
from hashlib import sha256
from itertools import product
from json import loads,dumps
from math import sqrt
from pathlib import Path
import re, subprocess, unicodedata
from lxml import etree,html
from scipy.stats import ttest_ind_from_stats,chi2_contingency,fisher_exact

here=Path(__file__).resolve().parent
v=loads((here/'source-values.json').read_text())
def flatten(s):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',s))
def ptext(path,*p):
    opts=['-f',str(p[0]),'-l',str(p[-1])] if p else []
    return subprocess.check_output(['pdftotext',*opts,'-layout',str(path),'-'],text=True)
def days(start,stop):
    a,b=map(date.fromisoformat,(start,stop))
    return [a+timedelta(days=i) for i in range((b-a).days+1)]
def expect(raw,*parts):
    s=flatten(raw)
    for a in parts:
        assert flatten(a) in s,a

def source_check(raw):
    sources=loads((here/'sources.json').read_text())
    for src in sources:
        if src.get('strict_bytes'):
            p=raw/src['file']
            assert sha256(p.read_bytes()).hexdigest()==src['sha256'],p
    c2=ptext(raw/'china2024.pdf',2)
    c3=ptext(raw/'china2024.pdf',3)
    expect(c2,'CT 值 <10 Hu','APW>60% 或 RPW','APW<60% 或 RPW<40%','RPW）>40% 和绝对廓清率','out，APW）>60%','>138 nmol/L','51～138 nmol/L')
    expect(c3,'当单侧肾上腺肿物影像学上具有良性特征，伴','有激素分泌过量，肿物直径 <6 cm 且无局部侵犯')
    e=ptext(raw/'ese.pdf')
    expect(e,'Hounsfield units [HU] ≤ 10','post dexamethasone ≤50 nmol/L','above 50 nmol/L','any further stratification based on the degree of cortisol','R.4.3 If surgery is indicated for a benign adrenal mass','findings suspicious of malignancy','eter ≤6 cm, but without evidence of local invasion','cluding 25 356 participants')
    c=ptext(raw/'cua.pdf')
    expect(c,'– 51–138 nmol/L possible','– >138 nmol/L evidence of cortisol','relative washout >40% and an absolute washout >60%')
    a=v['fan']
    f=html.fromstring((raw/'south.html').read_bytes())
    table=[t for t in f.xpath('//table') if 'Adenoma' in t.text_content()][0]
    rows=[[c.text_content().strip() for c in tr.xpath('./td|./th')] for tr in table.xpath('.//tr')]
    for name,n,pct in a['imaging']+a['endocrine']:
        assert [name,f'{n} ({pct:.1f})'] in rows,(name,n,pct)
    expect(f.text_content(),'110例','63例','18例','良性腺瘤140例，占70.3%', '76例（39.8%）','19004','939')
    l=v['liu']
    p=ptext(raw/'pla.pdf',3)
    expect(p,'合计(n=493)','(n=264)','(n=229)','(n=348)','(n=145)')
    for k in ('age','diameter'):
        s=l[k]
        expect(p,' '.join('±'.join(f'{x:.{s["decimals"]}f}' for x in row) for row in [s['reported'],*s['function']]),' '.join('±'.join(f'{x:.{s["decimals"]}f}' for x in row) for row in s['behavior']))
    pp=p.split('Disease spectrum of large adrenal mass',1)[1]
    lines=[ln for ln in pp.splitlines() if re.search(r'^\s*[\u4e00-\u9fff]+\s+\d+\(',ln)]
    # source rows omit parentheses in zero entries
    def row_nums(s):
        return [int(m.group(1) or m.group(2)) for m in re.finditer(r'(?<!\S)(\d+)\([0-9.]+\)(?=\s|$)|(?<!\S)(0)(?=\s|$)',s)]
    assert [row_nums(row) for row in lines]==l['table2_matrix']
    for n,pg in [('congress3177.pdf',1889),('congress-speaker.pdf',149)]:
        expect(ptext(raw/n,pg),'纳入 25456 例社区成人','351例','337例','212名')
    na=' '.join(etree.parse(str(raw/'jing-pubmed.xml')).xpath('//AbstractText/text()'))
    expect(na,'25 356 participants were screened','351','337','14','212')
    r=loads((raw/'registry.json').read_text())['protocolSection']; j=v['jing']
    assert r['identificationModule']['nctId']=='NCT04682938'
    assert r['designModule']['enrollmentInfo']['count']==j['annals_or_registry_screened']
    assert [r['statusModule'][key]['date'] for key in ('startDateStruct','completionDateStruct')]==j['registry_actual_dates']
    expect(r['armsInterventionsModule']['armGroups'][0]['description'],'On weekdays, the first 100 individuals')
    dates=[date.fromisoformat(x) for x in j['additional_official_weekend_workdays_in_registry_window_2021']]
    cal=html.fromstring((raw/'calendar.html').read_bytes()).text_content()
    expect(cal,*[f'{x.month}月{x.day}日（' for x in dates])
    fut=html.fromstring((raw/'followup.html').read_bytes()).text_content()
    expect(fut,'25,356','p=0.004','p=0.464','p=0.168')

def moments(n,m,s):
    total=sum(n); mu=sum(ni*mi for ni,mi in zip(n,m))/total
    q=sum((ni-1)*si*si+ni*(mi-mu)**2 for ni,mi,si in zip(n,m,s))
    return mu,sqrt(q/(total-1))
def intervals(n,ms,ss,delta):
    # For these two-group rows the between-group sum of squares is a positive constant
    # times the squared mean difference; extrema of the gap and the two SDs are at endpoints.
    assert abs(ms[0]-ms[1])>2*delta or (ms[0]-ms[1]+2*delta<=1e-12)
    rows=[moments(n,[ms[i]+delta*e[i] for i in (0,1)],
                 [ss[i]+delta*e[2+i] for i in (0,1)])
          for e in product((-1,1),repeat=4)]
    return [(min(z),max(z)) for z in zip(*rows)]
def combine(n,rows,overall,d,p):
    m,s=zip(*rows); delta=.5*10**(-d)
    vals=moments(n,m,s)
    bounds=intervals(n,m,s,delta)
    return {'mu_sd':[round(x,9) for x in vals],
      'mean_sd_possible_bounds': [[round(x,9) for x in z] for z in bounds],
      'overall_rounding_bounds': [[round(x-delta,9),round(x+delta,9)] for x in overall],
      'intersection_with_display':[max(a,x-delta)<=min(b,x+delta) for (a,b),x in zip(bounds,overall)],
      'two_sided_p_welch':round(float(ttest_ind_from_stats(m[0],s[0],n[0],m[1],s[1],n[1],equal_var=False).pvalue),9),
      'two_sided_p_pooled':round(float(ttest_ind_from_stats(m[0],s[0],n[0],m[1],s[1],n[1],equal_var=True).pvalue),9),'printed_p':p}
def pct(n,d):
    return 100*n/d
def refit_pct(rows,n):
    return all(f'{pct(k,n):.1f}'==f'{r:.1f}' for _,k,r in rows)
def chis(count,denoms):
    rows=[[a,b-a] for a,b in zip(count,denoms)]
    return [round(float(z),9) for z in (fisher_exact(rows).pvalue,chi2_contingency(rows,correction=False).pvalue,chi2_contingency(rows,correction=True).pvalue)]
def main():
    a=v['fan']; l=v['liu']; j=v['jing']; e=v['endocrine_2026']; g=v['guidelines']
    u,enh,d=[g['example_attenuation_HU'][k] for k in ('unenhanced','enhanced','delayed')]
    apw,rpw=100*(enh-d)/(enh-u),100*(enh-d)/enh
    m1,m2=g['washout_threshold_pct'].values()
    lat=a['laterality']; side=lat['left']+lat['right']+2*lat['bilateral']
    im=sum(n for _,n,_ in a['imaging']); en=sum(n for _,n,_ in a['endocrine'])
    lg=[sum(x) for x in zip(*l['table2_matrix'])]
    malign=l['strata']['behavior'][1]
    annex=j['annals_figure2_each_age_total_numerator_denominator']; ann=j['annals_or_registry_screened']; cn=j['two_chinese_proceedings_screened']
    dt=days(*j['registry_actual_dates']); dm=days(*j['paper_calendar_month_limit_sensitivity'])
    regular=sum(t.weekday()<5 for t in dt)
    supplemental=[date.fromisoformat(x) for x in j['additional_official_weekend_workdays_in_registry_window_2021']]
    assert all(x in dt and x.weekday()>=5 for x in supplemental)
    ordinary=sum(t.weekday()<5 for t in dm)
    functional=[sum(x) for x in zip(e['nonfunctioning'],e['cortisol'],e['aldosterone'])]
    calcs={}
    for lab,key in [('comparison_control','figure_comparison_control_other'),('cortisol','cortisol'),('aldosterone','aldosterone')]:
        k=e[key]
        calcs[lab]={'published':e['abstract_p'][lab],
         'fig1_remaining_counts':k,'fisher_pearson_yates':chis(k,e['fig1_remaining'])}
    nsets=[(bi,un) for bi in range(functional[0], e['all'][0]+1) for un in range(functional[1],e['all'][1]+1)]
    w=[(bi,un) for bi,un in nsets if f'{chis(e["cortisol"],[bi,un])[0]:.3f}'=='0.464']
    return {
      'guideline_logic_synthetic':{'HU':[u,enh,d],'absolute_relative_washout_pct':[apw,rpw],'both_positive':apw>m1 and rpw>m2,'either_positive':apw>m1 or rpw>m2,'either_below_threshold':apw<m1 or rpw<m2},
      'fan':{'patients':a['N_incidental'],'side_positions_if_one_per_side':side,'imaging_sum':im,'integer_denominators_1_to_939_fitting_all_7_printed_rates':[n for n in range(1,a['N_detected']+1) if refit_pct(a['imaging'],n)],
             'adenoma_prose_at_patient_or_imaging_denominator_pct':[pct(a['prose_adenomas'],a['N_incidental']),pct(a['prose_adenomas'],im)],
             'adenoma_table_pct':pct(a['imaging'][0][1],im),'suspicious_imaging_labels_sum_over_imaging_pct':pct(sum(a['imaging'][i][1] for i in (4,5)),im),
             'endocrine_sum':en,'endocrine_rate_rows_fit':refit_pct(a['endocrine'],a['N_endocrine'])},
      'liu':{k:{x:combine(l['strata'][x],l[k][x],l[k]['reported'],l[k]['decimals'],l[k]['P'][i]) for i,x in enumerate(('function','behavior'))} for k in ('age','diameter')} | {
        'table2_column_sums':lg,'table2_row_totals_match_both_partitions':all(a==b+c==d+e for a,b,c,d,e in l['table2_matrix']),
        'malignancy_within_incidentals_count_bounds_without_cross_tab':[max(0,malign-(l['total']-l['incidental'])),min(malign,l['incidental'])],
        'paper_malignant_group_number_in_first_three_pheo_or_para_rows':sum(x[-1] for x in l['table2_matrix'][:3])},
      'jing':{'figure1_screened_rebuilt':j['annals_figure1_invited']-sum(j['annals_figure1_exclusions']),
          'figure2_totals':[sum(x) for x in zip(*annex)],'raw_prevalences_pct':[pct(j['detected'],n) for n in (ann,cn)],'number_difference':cn-ann,
          'adenomas_with_endocrine_rebuilt':j['adenomas']-j['not_evaluated_among_adenomas'],'rounded_endocrine_pct':[round(pct(x,sum(j['adenoma_endocrine'])),1) for x in j['adenoma_endocrine']],
          'conditional_invitation_calendar':{'mon_to_fri_registry_window_days':regular,'generous_total_plus_official_makeup_days':regular+len(supplemental),
          'invitations_over_generous_cap':j['annals_figure1_invited']-(regular+len(supplemental))*100,
          'mon_to_fri_paper_full_calendar_months':ordinary,'full_calendar_months_cap':ordinary*100}},
      'endocrine_2026':{'all':e['all'],'remaining_rebuilt':[a-b for a,b in zip(e['all'],e['declined'])],
          'endocrine_groups_bilateral_unilateral':functional,'three_endocrine_totals':[sum(e[k]) for k in ('nonfunctioning','cortisol','aldosterone')],
          'fig1_comparisons':calcs,'cortisol_sensitivity_fisher_all_atlas':chis(e['cortisol'],e['all'])[0],
          'cortisol_sensitivity_fisher_only_adenoma_groups':chis(e['cortisol'],functional)[0],
          'denominator_sweep_combinations':len(nsets),'cortisol_denominators_yield_printed_p_fisher':w}
    }

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__);parser.add_argument('--raw-dir',type=Path)
    args=parser.parse_args()
    if args.raw_dir: source_check(args.raw_dir)
    print(dumps(main(),indent=2,ensure_ascii=False))
