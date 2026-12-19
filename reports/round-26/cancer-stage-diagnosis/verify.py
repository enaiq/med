#!/usr/bin/env python3
"""Recompute published aggregate stage denominators and the filing's arithmetic."""
from argparse import ArgumentParser
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
from pathlib import Path
import json, re, subprocess, unicodedata
from xml.etree import ElementTree as ET

here = Path(__file__).resolve().parent
parser = ArgumentParser()
parser.add_argument('--raw-dir', type=Path, help='Full source downloads named in sources.json; requires pdftotext')
args = parser.parse_args()
d = json.loads((here/'source-values.json').read_text())
c, b, g, m = (d[k] for k in ('cohort_2021','breast_2023','china_guideline_2022','prospectus_2030'))

def nrm(t):
    return unicodedata.normalize('NFKC', t).replace('‐','-').replace('–','-').replace('−','-').replace('⁃','-').replace('·','.')
def packed(t): return re.sub(r'\s+','',nrm(t)).casefold()
def dc(n): return Decimal(str(n))
def rv(x, places=6): return float(x.quantize(Decimal(10)**(-places), rounding=ROUND_HALF_UP))
def pct(a,b,places=6): return rv(dc(a)*100/dc(b),places)
def nearest_100(x): return int(x.quantize(Decimal('1E2'), rounding=ROUND_HALF_UP))
def assert_contains(txt, *parts):
    for p in parts: assert packed(p) in packed(txt), p

if args.raw_dir:
    raw = args.raw_dir
    source_manifest = json.loads((here/'sources.json').read_text())
    for s in source_manifest:
        if 'file' in s:
            assert sha256((raw/s['file']).read_bytes()).hexdigest()==s['sha256'],s['file']

    def pdf(name, a, z):
        return subprocess.check_output(['pdftotext','-layout','-f',str(a),'-l',str(z),str(raw/name),'-'],text=True)
    def pdfplain(name, a, z):
        return subprocess.check_output(['pdftotext','-f',str(a),'-l',str(z),str(raw/name),'-'],text=True)

    a=pdf('zeng-main-publisher-layout.pdf',1,11)
    for needle in ('41 671 patients with known stage', '22 009 (52·8%)', '1897 [21·6%] of 8767','9455 [67·4%] of 14 024','54 888 patients identified','53 166 patients identified','52 103 included in study','499 diagnosed outside of 2016–17','45 not initially treated at those hospitals','3 duplicate cases','25 missing detailed diagnostic information','491 diagnosed with in situ tumours'):
        assert_contains(a,needle)
    app=pdf('zeng-2021-app.pdf',18,18)
    for name, row in c['appendix_s5'].items():
        ln=next(s for s in app.splitlines() if re.match(r'^\s*'+re.escape(name)+r'\s+\d+\(',s))
        assert [int(x) for x in re.findall(r'(\d+)(?=\()',ln)]==row,(name,ln)

    node=ET.parse(raw/'breast2023.1.xml').getroot()
    txt=lambda n:' '.join(' '.join(n.itertext()).split())
    tb=next(t for t in node.iter('table-wrap') if txt(t.find('label'))=='TABLE 1')
    cols=list(b['table_1'])
    tr=[list(el) for el in tb.iter('tr')]
    idx=next(i for i,row in enumerate(tr) if txt(row[0])=='Stage at diagnosis' and len(row)==7)
    transpose=[]
    for label,row in zip(b['overall_columns'],tr[idx+1:idx+6]):
        assert txt(row[0]).lower()==label.split('_')[-1].lower()
        transpose.append([int(re.match(r'\d+',txt(x))[0]) for x in row[1:]])
    assert {k:list(v) for k,v in zip(cols,zip(*transpose))}==b['table_1']
    abstract=txt(next(node.iter('abstract')))
    assert_contains(abstract,'Of the 8767 patients with known stages','76.6%','73.2%','69.9%','62.3%')
    meth=next(txt(x) for x in node.iter('p') if 'nuclear staining intensity' in txt(x))
    assert_contains(meth,'HER2','2+','3+')
    assert any('10.1200/JCO.2018.77.8738' in txt(ref) for ref in node.iter('ref'))
    article23=pdf('breast2023.1.pdf',1,6)
    assert_contains(article23,'Of the 8767 patients with known stages','76.6%','complete dataset with full stage information','positive nuclear staining intensity')
    assert_contains(pdf('asco-cap-2018.pdf',1,2),'complete membrane staining','IHC 2+ (equivocal)')

    orig=pdfplain('chang2003.pdf',1,4)
    assert_contains(orig,'These patients had no evidence of distant metastases at the time of their diagnosis','1256 patients with recurrent disease','346 patients','299 deaths')
    engguide=pdf('guide2022-en.1.pdf',1,34)
    assert_contains(engguide,'recurrence or metastases','distant metastasis at the time of initial diagnosis','metastatic disease','10.1002/cncr.11083','Gonzalez-Angulo')
    cnfile=next(s['file'] for s in source_manifest if s['id']=='guideline_cn_pdf')
    cnguide=pdf(cnfile,1,26)
    assert_contains(cnguide,'在确诊时即有远处转移','最终发展为晚期乳腺癌','Chang J','Gonzalez-Angulo')

    assert_contains(pdf('hkex-20230611-draft-en.pdf',36,37),'372.4 thousand * 52.8%','49.9 thousand * 95.0%* 60.0% * 48.0%')
    assert_contains(pdf('hkex-20230901-draft-zh.pdf',39,42),'49,900例','370,600*52.8%','49,000*95.0%*60.0%*48.0%')
    assert_contains(pdf('hkex-20230913-zh.pdf',232,235),'49,900例','370,600*52.8%','49,900*95.0%*60.0%*48.0%','13,600')
    assert_contains(pdf('hkex-20230913-en2.pdf',232,235),'49.9 thousand','370.6 thousand * 52.8%','49.9 thousand * 95.0% * 60.0% * 48.0%','13.6')

assert c['after_sites']-sum(c['other_exclusions'].values())==c['final']
rows=c['appendix_s5']
overall=list(map(sum,zip(*rows.values())))
assert overall[0]==c['aggregate_known_stage_n'] and sum(overall[-2:])==c['aggregate_late_n']
assert overall[0]+overall[1]==c['final']
assert [pct(k,overall[0],1) for k in overall[2:]]==c['aggregate_pct']

def stage_summary(row):
    kn,unk,i,ii,iii,iv=row
    assert i+ii+iii+iv==kn
    n=kn+unk
    return {
      'eligible_n':n,'known_n':kn,'unknown_n':unk,'unknown_pct':pct(unk,n),
      'I_known_pct':pct(i,kn),'II_IV_known_pct':pct(ii+iii+iv,kn),
      'III_IV_n':iii+iv,'III_IV_known_pct':pct(iii+iv,kn),
      'IV_n':iv,'IV_known_pct':pct(iv,kn),
      'III_IV_full_cohort_extreme_pct':[pct(iii+iv,n),pct(iii+iv+unk,n)],
      'IV_full_cohort_extreme_pct':[pct(iv,n),pct(iv+unk,n)]}
staged={k:stage_summary(v) for k,v in {'All five':overall,**rows}.items()}
for k,v in c['fig4_stage_I_US_pct'].items():
    staged[k]['published_I_SEER_pct']=v

assert list(map(sum, zip(*(v for k,v in b['table_1'].items() if k!='Overall'))))==b['table_1']['Overall']
assert b['table_1']['Overall']==rows['Female breast'][2:]+[rows['Female breast'][1]]
assert sum(b['table_1']['Overall'][:-1])==b['abstract_named_known_n']
by={}
for k,(reported_n,reported_pct) in b['results_3_1_denominators_pct'].items():
    i,ii,iii,iv,u=b['table_1'][k]
    complete=i+ii+iii+iv
    total=complete+u
    count=ii+iii+iv
    assert count==reported_n
    assert pct(count,total,1)==reported_pct
    assert pct(count,complete,1)!=reported_pct
    by[k]={'II_IV_n':count,'known':complete,'all':total,'unknown_stage':u,
           'II_IV_known_pct':pct(count,complete),'II_IV_all_pct':pct(count,total),
           'III_IV_known_pct':pct(iii+iv,complete),
           'stage_unknown_extreme_pct':[pct(count,total),pct(count+u,total)],
           'difference_pct_points':rv(dc(count)*100/dc(complete)-dc(count)*100/dc(total))}
clinical={}
clinical['known_biomarker_n']=sum(sum(x) for k,x in b['table_1'].items() if k not in ('Overall','Subtype unknown'))
her2=[sum(x) for x in zip(b['table_1']['Luminal B'],b['table_1']['HER2-enriched'])]
clinical['recorded_luminal_B_plus_HER2_enriched_n']=sum(her2)
clinical['recorded_luminal_B_plus_HER2_enriched_III_IV_pct_known_stage']=pct(sum(her2[2:4]),sum(her2[:4]))
clinical['recorded_luminal_B_plus_HER2_enriched_III_IV_full_extreme_pct']=[pct(sum(her2[2:4]),sum(her2)),pct(sum(her2[2:5]),sum(her2))]
clinical['de_novo_guideline_ref_analysis_recurrence_subsample']=g['de_novo_reference']['complete_assay_analysis']
clinical['de_novo_guideline_ref_recurrence_candidates']=g['de_novo_reference']['recurrence_reference_cohort']
clinical['de_novo_guideline_ref_chang_deaths_from_recurrence']=g['de_novo_reference']['deaths_after_index_recurrence']

p0, prog, h=map(lambda v:dc(v)/100,[m['input_initial_advanced_pct'],m['input_other_cases_eventual_advancement_pct'],m['input_her2_positive_pct']])
r1,r2,r3=map(lambda v:dc(v)/100,m['input_rates_pct'])
rk=r1*r2*r3
def pipeline(n,p):
    initial=dc(n)*p
    initially_other=dc(n)-initial
    putative_progression=initially_other*prog
    mid=(initial+putative_progression)*h
    return dict(initial=rv(initial),initially_other=rv(initially_other),putative_progression=rv(putative_progression),
              her2_advanced=rv(mid),her2_advanced_rounded_nearest_100=nearest_100(mid),
              target=rv(mid*rk),target_rounded_nearest_100=nearest_100(mid*rk))
vers={}
for key in ('early_draft_en','september_draft_zh','final_both_languages'):
    e=m[key]
    z=pipeline(e['breast_incidence'],p0)
    assert z['her2_advanced_rounded_nearest_100']==e['table_intermediate']
    assert z['target_rounded_nearest_100']==e['printed_target']
    printed_note=dc(e['note_6_intermediate'])*rk
    total_bound= (dc(e['note_6_intermediate'])-50)*(r1-dc('.0005'))*(r2-dc('.0005'))*(r3-dc('.0005'))
    total_upper=(dc(e['note_6_intermediate'])+50)*(r1+dc('.0005'))*(r2+dc('.0005'))*(r3+dc('.0005'))
    z.update(note_inputs_result=rv(printed_note),note_base_and_all_rates_rounded_lower=rv(total_bound),
             note_base_and_all_rates_rounded_upper=rv(total_upper),
             note_inputs_rounded_nearest_100=nearest_100(printed_note),
             note_inputs_allow_any_unrounded_to_print_13600=(total_bound<dc(13650) and total_upper>=dc(13550)))
    if key=='september_draft_zh': assert total_upper<dc(13550)
    vers[key]=z

bn=rows['Female breast']
n=m['final_both_languages']['breast_incidence']
unknown=bn[1]
late=sum(bn[-2:])
sens={
 'same_formula_with_observed_III_IV_known_stage_share':pipeline(n,dc(late)/dc(bn[0])),
 'same_formula_with_full_sample_min_III_IV_share':pipeline(n,dc(late)/dc(bn[0]+unknown)),
 'same_formula_with_full_sample_max_III_IV_share':pipeline(n,dc(late+unknown)/dc(bn[0]+unknown)),
 'share_difference_printed_pct_points':rv((p0-dc(late)/dc(bn[0]))*100)
}
diff=vers['final_both_languages']['target']-sens['same_formula_with_observed_III_IV_known_stage_share']['target']
sens['target_difference_filing_minus_same_formula_illustration']=round(diff,6)
res={'fig2_flow_closes':True,'aggregate_known_stage_counts':overall,
     'aggregate_and_site_distributions':staged,'four_subtype_denominators':by,'stage_and_definition_controls':clinical,
     'prospectus_formula_versions':vers,'prospectus_sensitivity_not_forecast':sens}
print(json.dumps(res,ensure_ascii=False,indent=2))
