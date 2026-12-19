#!/usr/bin/env python3
"""Extract public clinical aggregates; verify byte snapshots and frozen inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as E

here = Path(__file__).resolve().parent
cli = argparse.ArgumentParser()
cli.add_argument("raw_dir", type=Path)
cli.add_argument("--emit-inputs", action="store_true")
args = cli.parse_args()
raw = args.raw_dir
man = json.loads((here/"sources.json").read_text())
hashes = {}
for entry in man["downloadable"]:
    f = entry["file"]
    sha = hashlib.sha256((raw/f).read_bytes()).hexdigest()
    assert sha == entry["sha256"], (f, sha)
    hashes[f] = sha


def phrase(text, anchors):
    normalized = lambda s: ''.join(s.split()).translate(str.maketrans('−–·','--.'))
    n = normalized(text)
    for a in anchors:
        assert normalized(a) in n, a
    return len(anchors)


def pdf(f, page):
    return subprocess.check_output(['pdftotext','-raw','-f',str(page),'-l',str(page),str(raw/f),'-'],
                                   text=True, encoding='utf-8')


def wording(t, sel):
    return ' '.join(' '.join(''.join(p.itertext()).split()) for p in t.findall(sel))


def gettable(t, tag):
    (tab,) = [p for p in t.findall('.//table-wrap') if p.findtext('label') == tag]
    return tab


def rows(t, label):
    return [[' '.join(''.join(c.itertext()).split()) for c in tr]
            for tr in gettable(t,label).findall('.//tr')]


def fs(s):
    return [float(n) for n in re.findall(r'-?\d+(?:\.\d+)?',
            s.translate(str.maketrans('−–·','--.')))]


def once(s):
    (n,) = fs(s); return n


def pmc(n):
    return E.parse(raw/(str(n)+'.xml'))


src_chinese = phrase(pdf('cjcm4.pdf',4),
 ['201','以全部受试者作为分析集','改善受试者认知水平','该结果有待大规模随',
  '机、对照临床试验证实','TRx0237 小分子药物','NCT03446001'])
src_refs = phrase(pdf('cjcm4.pdf',8),
 ['205','GAUTHIER S, FELDMAN H H, SCHNEIDER L S','2873-2884','WILCOCK G K, GAUTHIER S','435-457'])
src_second = phrase(pdf('jcpu.pdf',4), ['819','2015 年 完 成 的Ⅲ 期','研发中止','NCT01689246'])
g, w, luc, design = (pmc(k) for k in (5164296,5734125,12861207,9226274))
gb, wb, lb, db = [wording(x,'.//body//p') for x in (g,w,luc,design)]
ga, wa = [wording(x,'.//abstract') for x in (g,w)]
phrase(ga,['n=354, 6·32','891 participants'])
phrase(gb,['855 of these patients','Westfall’s method'])
phrase(wb,['both primary Comparisons A and B met','non-randomized observational','no evidence of any difference',
           '94/296','182/399','302/388','217/373','419 of 606', '100 of 155'])
phrase(wa,['Mild AD patients (n = 800)','monotherapy subgroup (n = 79)',
           'as randomized (n = 396)','as monotherapy (n = 76)',
           'as add-on therapy (n = 297)'])
phrase(db,['Week 52 in cognitive function measured by ADAS-Cog11','and functional abilities measured by ADCS-ADL23'])

gg = rows(g,'Table 2')
phrase(' '.join(gg[0]),['n=348'])
phrase(' '.join(rows(g,'Table 1')[0]),['n=354'])
g_lv=[r for r in gg if r[0].startswith('Lateralventricularvolume')][0][-1]
assert fs(g_lv) == [-.13,-.42,-.16,.6158]
g_p=[fs(r[i]) for r in gg if r[0] in ['ADAS-Cog','ADCS-ADL'] for i in (3,4)]
s_pdf = phrase(pdf('gauthier-author.pdf',6), ['baseline (n=348)','−0·13 (−0·42 to −0·16);','p=0·6158'])
g_inter = [fs(r[1])[0:1]+[fs(r[6])[0],fs(r[7])[0]/100] for r in rows(g,'Table 4') if r[0]=='ADAS-Cog']
# The NIH XML lost a middle dot for the second value; the printed page carries it.
assert g_inter == [[5.98,-6.25,-5.79]]
phrase(pdf('gauthier-author.pdf',9),['−5·79','5·98'])

res = {}
for label, comparisons in [('Table 2a',('A','B')),('Table 2b',('C',))]:
    tab=rows(w,label)
    res.update({c:{} for c in comparisons})
    for i, row in enumerate(tab):
        if not row or row[0] != 'Mean':
            continue
        end=tab[i-1][0]
        ci=tab[i+1]
        assert ci[0]=='95% CI'
        for j,c in enumerate(comparisons):
            a=4*j+1
            res[c][end]=dict(
                baseline=once(row[a]) if row[a] else None,
                reference_delta=once(row[a+1]), reference_ci=fs(ci[a+1]),
                difference=once(row[a+2]), difference_ci=fs(ci[a+2]), p_print=row[a+3],
            )
extra=rows(w,'Table 4b')
phrase(' '.join(extra[1]), ['(n = 79)'])
assert extra[2][0].startswith('LVV')
extra_lv = dict(reference_delta=once(extra[3][2]),reference_ci=fs(extra[4][2]))
m=rows(w,'Table 1')[0]
n=[int(fs(x)[-1]) for x in m[1:]]
assert n==[309,297,79,76]

sens = {}
for label, comps in [('Table 3a',('A','B')),('Table 3b',('C',))]:
    sens.update({k:[] for k in comps})
    for i, row in enumerate(rows(w,label)):
        if len(row)<6 or row[2]!='Mean':
            continue
        if row[0]:
            endpoint=row[0]
        ci=rows(w,label)[i+1]
        for j,c in enumerate(comps):
            a=4+3*j
            sens[c].append(dict(endpoint=endpoint,covariate=row[1],p_print=row[a+1],
                                difference=once(row[a]),ci=fs(ci[a])))
for c in 'ABC':
    assert len(sens[c])==18

l2=rows(luc,'Table 2')
l3=rows(luc,'Table 3')
lc=' '.join(''.join(gettable(luc,'Table 2').find('caption').itertext()).split())
phrase(lc,['ADAS-cog13'])
assert l2[2][0]=='ADAS-cog11'
assert l3[3][0]=='ADAS-cog13'
arms={}
for k in ['01689233','01689246','03446001']:
    j=json.loads((raw/('NCT'+k+'.json')).read_text())
    proto=j['protocolSection']
    status=proto['statusModule']
    assert proto['identificationModule']['nctId']=='NCT'+k
    arms['NCT'+k] = {'enrollment':proto['designModule']['enrollmentInfo'],
                      'first_post':status['studyFirstPostDateStruct']['date'],
                      'start':status['startDateStruct']['date'],
                      'end':status['completionDateStruct']['date'],
                      'results_posted':j['hasResults']}
    if k == '03446001':
        primary=[x['measure'] for x in proto['outcomesModule']['primaryOutcomes']]
        phrase(' '.join(primary),['ADAS-cog11','ADCS-ADL23'])
        flow=j['resultsSection']['participantFlowModule']['periods'][0]
        phen={m['type']:[int(g['numSubjects']) for g in m['achievements']] for m in flow['milestones']}
        arms['NCT'+k].update({'first_year_started':phen['STARTED'],'first_year_completed':phen['COMPLETED'],
                              'primary_labels':[name for name in ['ADAS-cog11','ADCS-ADL23'] if name in ' '.join(primary)]})
inputs={
    'wilcock':{
        'trial':'NCT01689233','abstract_total':800,
        'randomized_fig1_lo_hi':[396,399], 'final_visits_mitt_lo_hi':[302,217],
        'abstract_hi_mono_lo_mono_lo_add':[79,76,297],
        'EU_registry_source_manual':man['EU_registry_transcription'],
        'body_groups':dict(zip(('low_add','high_add','low_mono','high_mono'),n)),
        'table2':res,'table3':sens,'table4b_LVV':extra_lv,'table4b_high_mono_header':79,
        'withdrawal_pairs_printed':[[94,296,25],[182,399,46]]
    },
    'gauthier':{'trial':'NCT01689246','mITT_control':348,'abstract_control':354,'safety_control':354,
           'main_arms_control_75_125':[348,257,250], 'main_table2_tests_effect_lower_upper_p':g_p,
           'table2_mono_LVV_effect_lower_upper_p':fs(g_lv),'interaction_cognition_reference_then_diffs':g_inter[0]},
    'lucidity':{
        'trial':'NCT03446001','table2_caption_cognitive_version':'ADAS-cog13',
        'table2_row_cognitive_version':l2[2][0],'quoted_52_week_clinical_main_effect':{
        'ADAS-cog11':fs(l2[3][-1])+fs(l2[4][-1]),'ADCS-ADL23':fs(l2[6][-1])+fs(l2[7][-1])},
        'quoted_delayed_start_MCI_effect':{
        'ADAS-cog13':fs(l3[7][1])+fs(l3[7][2])+[once(l3[9][2]),once(l3[9][4])],
        'ADCS-ADL23':fs(l3[13][1])+fs(l3[13][2])+[once(l3[15][2]),once(l3[15][4])]}},
    'registry':arms,
}
def dump(d):
    print(json.dumps(d,ensure_ascii=False,indent=2,sort_keys=True))
if args.emit_inputs:
    dump(inputs)
else:
    assert inputs == json.loads((here/"inputs.json").read_text(encoding='utf-8'))
    dump({'sha256_verified':hashes,'public_anchors_verified':{
        'Chinese_article_and_references':src_chinese+src_refs,'Chinese_independent_followup_timeline':src_second,
        'Wilcock_comparison_effect_triplets':sum(len(x) for x in res.values()),
        'Wilcock_sensitivity_table_cells':sum(len(x) for x in sens.values()),
        'Gauthier_author_copy_PDF_page6':s_pdf,
        'registered_trial_ids':len(arms),
        'same_frozen_inputs_as_verified_snapshot': True,
        'manual_online_EU_registry_comparisons':2}})
