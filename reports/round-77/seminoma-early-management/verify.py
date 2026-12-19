#!/usr/bin/env python3
"""Reproduce aggregate arithmetic; optional cold checks use printed primary sources."""
import argparse, hashlib, html, io, json, math, re, statistics, subprocess, unicodedata
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from xml.etree import ElementTree as ET

base=Path(__file__).resolve().parent
p=argparse.ArgumentParser(); p.add_argument('--raw-dir',type=Path); args=p.parse_args()
S=json.loads((base/'source-values.json').read_text())
w,d,o,t=(S[k] for k in ('west','dong','te19','trisst'))
def pct(k,n): return 100*k/n
def rounded(k,n,dp): return (Decimal(100*k)/Decimal(n)).quantize(Decimal(1).scaleb(-dp),rounding=ROUND_HALF_UP)
def inverse(x,n,dp=1): return [k for k in range(n+1) if rounded(k,n,dp)==Decimal(str(x))]
def fisher(x,y,n,m):
    N=n+m; K=x+y
    z=[math.comb(n,k)*math.comb(m,K-k) for k in range(max(0,K-m),min(K,n)+1)]
    obs=math.comb(n,x)*math.comb(m,y)
    return sum(v for v in z if v<=obs)/math.comb(N,K)
draw=d['figure_pixels_160dpi']
blo,bhi=draw['baseline_axis']; zlo,zhi=draw['bottom_axis']; pl,ph=[min(draw['green_first_post'])-1,max(draw['green_first_post'])+1]
# Widen the selected post-drop and both axis tick ranges by one pixel in each direction.
bounds=[(post-y1)/(y0-y1) for post in (pl,ph) for y1 in (blo-1,bhi+1) for y0 in (zlo-1,zhi+1)]
a=o['random_c_rt']; r={}
r['west']={
 'flow_followed':sum(w['flow_followed_stage']),'flow_reconstructed_after_loss':w['recruited']-w['flow_lost'],
 'table5_total':w['table5_followed']+w['table5_lost'],'table5_minus_flow_lost':w['table5_lost']-w['flow_lost'],
 'discussion_ia_minus_table_ia':w['discussion_ia']-w['ia'],'discussion_ia_minus_flow_all_stage_I':w['discussion_ia']-w['flow_followed_stage'][0],
 'substage_sum':w['ia']+w['ib']+w['is'],'table4_column_totals':[sum(w['stageI_table4']),sum(w['stageIIIII_table4'])],
 'table4_stageI_vs_text_only_chemotherapy':[w['stageI_table4'][1],w['chemo_stage_counts_result'][0]],
 'ia_claimed_three_relapse_pct':pct(3,w['discussion_ia']),'only_death_KM_riskset_integer_candidates_for_98_6':
    [n for n in range(1,w['recruited']+1) if rounded(n-1,n,1)==Decimal(str(w['at_24m_os_pct']))],
 'absolute_minimum_terminal_OS_pct_under_same_KM_and_rounding':w['at_24m_os_pct']-0.05}
r['dong']={
 'as_printed_type_integer_counts':[[inverse(x,n) for x,n in zip(d['type_'+q],d['type_n'])] for q in ('3y','5y','10y')],
 'swapped_type_integer_counts':[[inverse(x,n) for x,n in zip(d['type_'+q],[29,16,13])] for q in ('3y','5y','10y')],
 'stage_control_counts':[[inverse(x,n) for x,n in zip(d['stage'+q],d['stage_n'])] for q in ('3y','5y','10y')],
 'overall_counts_if_unadjusted':[inverse(x,d['total']) for x in d['overall']],
 'green_first_step_amplitude_160dpi_in_pct':[pct(min(bounds),1),pct(max(bounds),1)],
 'smallest_possible_nonzero_first_step_if_green_is_n13_pct':pct(1,13),
 'smallest_possible_nonzero_first_step_if_green_is_n16_pct':pct(1,16)}
r['te19']={
 'sum_randomized':sum(a),
 'documented_multi_trial_overlap':sum(o['multi_trial_assignments_te10_te18_te19'])-o['multi_trial_unique'],'mature_abstract_deficit':sum(a)-o['mature_abstract_n'],
 'ci_lower_abstract_vs_figure_pct':[o['ci_abs_abstract_pct'][0],o['ci_abs_fig2_pct'][0]],
 'ci_lower_gap_pp':o['ci_abs_abstract_pct'][0]-o['ci_abs_fig2_pct'][0],
 'gfr_abstract_total':sum(o['gfr_abstract']),'gfr_body_total':sum(o['gfr_body']),
 'rfr_difference_from_rounded_points_pct':o['rfr_5y_pct'][1]-o['rfr_5y_pct'][0],
 'apply_cox_ci_to_rounded_RT_survival_for_signed_sanity_check_pct':[100*(.96-.96**v) for v in o['hr_ci90']],
 'hr_upper_below_original_margin':o['hr_ci90'][1]<o['hr_margin'],
 'all_new_primary_c_rt_from_subtypes':[o['contralateral_c_rt'][j]+o['new_other_cancer_c_rt'][j] for j in range(2)],
 'crude_two_sided_fisher':{k:fisher(*o[k],*a) for k in ('relapse_c_rt','contralateral_c_rt','new_other_cancer_c_rt','all_new_primary_c_rt')}}
r['trisst']={
 'arms_sum':sum(t['by_arm_in_order_7ct_3ct_7mri_3mri']),
 'severe_ct_mri_or_7_3_total':[sum(t['advanced_ct_mri']),sum(t['advanced_7_3'])],
 'all_relapses_ct_mri_or_7_3_total':[sum(t['all_relapse_by_ct_mri']),sum(t['all_relapse_by_7_3'])],
 'three_minus_seven_positive_CI_but_within_NI_margin':0<t['three_minus_seven_ci90'][0]<t['three_minus_seven_ci90'][1]<t['margin_pp'],
 'three_minus_seven_unadjusted_pct_diff':pct(9,333)-pct(1,336)}
sw=S['swenoteca']
r['swenoteca']={'all_from_two_periods':sw['index_n']+sw['historical_carboplatin'],
 'current_period_from_three_groups':sw['index_carboplatin']+sw['surveillance']+sw['other'],
 'carboplatin_all_periods':sw['index_carboplatin']+sw['historical_carboplatin'],
 'carboplatin_historical_percent':pct(sw['historical_carboplatin'],sw['paper_combined_carboplatin'])}
assert r['swenoteca']['carboplatin_all_periods']==sw['paper_combined_carboplatin']
assert r['swenoteca']['all_from_two_periods']==sw['paper_combined_n']
assert r['te19']['documented_multi_trial_overlap']==o['fig1_nested_radiotherapy_randomization']
assert r['west']['flow_followed']==r['west']['flow_reconstructed_after_loss']==83
assert r['west']['only_death_KM_riskset_integer_candidates_for_98_6']==list(range(69,75))
assert r['dong']['green_first_step_amplitude_160dpi_in_pct'][1]<r['dong']['smallest_possible_nonzero_first_step_if_green_is_n13_pct']
assert all(len(row[1])==len(row[2])==0 for row in r['dong']['as_printed_type_integer_counts'])
assert all(len(cell)==1 for row in r['dong']['swapped_type_integer_counts'] for cell in row)
assert [sum(v[0] for v in row) for row in r['dong']['swapped_type_integer_counts']]==[55,50,41]
assert r['te19']['all_new_primary_c_rt_from_subtypes']==o['all_new_primary_c_rt']
assert r['te19']['sum_randomized']==o['mature_body_n']==o['original_n']==1477

def norm(s):
    return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',html.unescape(s)).replace('−','-').replace('’',"'")).strip().casefold()
if args.raw_dir:
    R=args.raw_dir
    manifest=json.loads((base/'sources.json').read_text())['machine_sources']
    def plain(f,name):
        if f.suffix=='.pdf': return subprocess.check_output(['pdftotext','-layout',str(f),'-'],text=True)
        if f.suffix=='.json':
            x=json.loads(f.read_text()); return json.dumps(x,ensure_ascii=False)
        if f.suffix=='.xml':
            if name=='pubmed.xml':
                root=ET.parse(f).getroot()
                return ' '.join(' '.join(x.itertext()) for x in root.findall('.//AbstractText'))
            return re.sub('<[^>]+>',' ',f.read_text())
        s=f.read_text()
        s=re.sub(r'<(script|style)\b[^>]*>.*?</\1>',' ',s,flags=re.I|re.S)
        return re.sub('<[^>]+>',' ',s)
    audit={}
    for name,audit_data in manifest.items():
        fp=R/name
        assert fp.is_file(), fp
        h=hashlib.sha256(fp.read_bytes()).hexdigest(); assert h==audit_data['sha256'],(name,h)
        anchors=audit_data.get('anchors',[])
        if anchors:
            s=norm(plain(fp,name))
            miss=[a for a in anchors if norm(a) not in s]
            assert not miss,(name,miss)
        audit[name]={'sha256':h,'anchors_ok':len(anchors)}
    from PIL import Image
    pg=subprocess.check_output(['pdftoppm','-r','160','-f','4','-l','4','-singlefile','-png',str(R/'hebei.pdf')])
    im=Image.open(io.BytesIO(pg)).convert('RGB')
    def hit(xs,ys,which):
        d={}
        for y in ys:
            n=0
            for x in xs:
                a,b,c=im.getpixel((x,y))
                n+=int((b-a>20 and b-c>20) if which=='green' else max(a,b,c)<110)
            d[y]=n
        return [y for y,v in d.items() if v==max(d.values())]
    xx=range(draw['explicit_axis_pos'][0],draw['explicit_axis_pos'][1]+1)
    gx=range(draw['green_x'][0],draw['green_x'][1]+1)
    assert hit(xx,range(731,743),'black')==draw['baseline_axis']
    assert hit(xx,range(1040,1051),'black')==draw['bottom_axis']
    assert hit(gx,range(746,764),'green')==draw['green_first_post']
    r['raw_checks']={'sources':audit,'dong_figure_reconstructed':True}
print(json.dumps(r,ensure_ascii=False,indent=2,sort_keys=True))
