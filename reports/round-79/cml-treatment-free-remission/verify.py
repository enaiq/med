#!/usr/bin/env python3
"""Reproduce aggregate clinical calculations. Optional --raw-dir checks publication files."""
import argparse
import calendar
from datetime import date
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import tempfile
import unicodedata
from xml.etree import ElementTree as ET
from html.parser import HTMLParser

HERE=Path(__file__).resolve().parent

class HtmlText(HTMLParser):
    def __init__(self): super().__init__(); self.parts=[]
    def handle_data(self,data): self.parts.append(data)


def canon(s):
    return re.sub(r'[\s\u200b\ufeff\u00ad]', '', unicodedata.normalize('NFKC',s)).casefold()


def text_from(path, kind):
    if kind=='pdf':
        return subprocess.check_output(['pdftotext','-layout',str(path),'-']).decode()
    if kind=='xml':
        return ' '.join(ET.parse(path).getroot().itertext())
    if kind=='html':
        h=HtmlText(); h.feed(path.read_text(errors='replace')); return ' '.join(h.parts)
    return path.read_text()


def png_measure(src, spec):
    from PIL import Image
    with tempfile.TemporaryDirectory() as p:
        subprocess.run(['pdfimages','-f','3','-l','3','-png',str(src),p+'/figure'],check=True)
        q=Path(p+'/figure-001.png')
        pic=Image.open(q).convert('L')
        assert list(pic.size)==spec['shape_wh']
        def ink(y,minx=680,maxx=1700): return [x for x in range(minx,maxx+1) if pic.getpixel((x,y))<32]
        assert abs((min(ink(375))+max(ink(375)))/2-spec['axis_zero_center_at_y375'])<=1
        right=ink(295,1640,1680)
        assert abs((min(right)+max(right))/2-spec['axis_20_center_at_y295'])<=1
        assert [max(ink(y)) for y in spec['bar_center_y']]==spec['right_edge_x']
        return sha256(pic.tobytes()).hexdigest()


def raw_checks(raw, inp):
    out={}
    for s in json.loads((HERE/'sources.json').read_text())['sources']:
        f=raw/s['file']; h=sha256(f.read_bytes()).hexdigest()
        assert h==s['sha256'],(s['file'],'changed SHA-256',h)
        t=canon(text_from(f,s['format']))
        missing=[n for n in s['anchors'] if canon(n) not in t]
        assert not missing,(s['file'],missing)
        out[s['file']]={'sha256':h,'checked_anchors':len(s['anchors'])}
    out['zhupdf.pdf']['figure3_pixel_sha256']=png_measure(raw/'zhupdf.pdf',inp['zhu2018']['retreatment_plot'])
    for file,nct in [('euro-reg.json','NCT01596114'),('da-reg.json','NCT03573596'),('enest-reg.json','NCT01784068')]:
        assert json.loads((raw/file).read_text())['protocolSection']['identificationModule']['nctId']==nct
    return out


def pct(i,n): return round(100*i/n, 8)


def delta(x,y): return round(x-y,8)


def run(v):
    c=v['china2020_table9']; s=v['source_trials']; z=v['zhu2018']; h=v['china2022_274']; p=z['retreatment_plot']
    px_per_case=(p['axis_20_center_at_y295']-p['axis_zero_center_at_y375'])/20
    bars=[round((x-p['axis_zero_center_at_y375'])/px_per_case,6) for x in p['right_edge_x']]
    figure=[round(x) for x in bars]
    # Rounded arithmetic is intentionally separate from Kaplan-Meier estimates.
    mr=s['enestfreedom']; trial2024=s['euro_2024']; eu6=trial2024['paired_outcomes'][0][0]
    date_a=date.fromisoformat(h['study_earliest_stop']); date_b=date.fromisoformat(h['reported_followup_cutoff']);
    months=(date_b.year-date_a.year)*12+date_b.month-date_a.month-(date_b.day<date_a.day)
    adj_year=(date_b.year*12+date_b.month-1-h['followup_months'][1])//12
    adj_mon=(date_b.year*12+date_b.month-1-h['followup_months'][1])%12+1
    back=date(adj_year,adj_mon,min(date_b.day,calendar.monthrange(adj_year,adj_mon)[1]))
    cutoff=min(m for n,m in z['stratum_n_and_median_months']); below=sum(n//2 for n,m in z['stratum_n_and_median_months']); combinedidx=sum(n for n,m in z['stratum_n_and_median_months'])//2+1
    assert below<combinedidx
    return {
      'zhu_2018': {
        'sokal_totals': [sum(z[k]) for k in ('sokal_results','sokal_table1')],
        'sokal_minimum_changed_labels_if_same_55':sum(abs(x-y) for x,y in zip(z['sokal_results'],z['sokal_table1']))//2,
        'common_TKI_duration_median_lower_bound_mo': cutoff,
        'max_number_strictly_below_lower_bound':below,'overall_median_1_based_rank':combinedidx,
        'figure_3_axis_px_per_case':px_per_case,'figure_3_interpolated_counts':bars,'figure_3_counts':figure,
        'retreatment_counts_figure_prose_caption':[sum(figure),sum(z['retreatment_prose']),z['retreatment_caption']],
        'MMR_loss_crude_pct':pct(sum(z['relapse_times']),z['analyzed']),
        'conditional_relapse_time_pct':[pct(x,sum(z['relapse_times'])) for x in z['relapse_times']]},
      'china_2020': {
        'enest_raw_TFR_96_week_pct':pct(mr['observed_remaining_at_96_week'],mr['stopped']),
        'enest_raw_and_KM_different_estimands':[pct(mr['observed_remaining_at_96_week'],mr['stopped']),mr['km_treatment_free_survival_pct']],
        'enest_recovered_MMR_pct':pct(mr['regained_mmr'],mr['re_started']),
        'enest_recovered_MR45_pct':pct(mr['regained_mr45'],mr['re_started']),
        'enest_99p8_possible_through_88':any(99.75<=100*k/n<99.85 for n in range(1,mr['re_started']+1) for k in range(n+1)),
        'euro_2018_deltas_guideline_minus_trial_pp':[delta(a,b) for a,b in zip(c['euro_ski']['pct_at_6_and_24_months'],s['euro_2018']['pct_at_6_and_24_months'])],
        'euro_total_MMR_loss_pct':pct(s['euro_2018']['lost_mmr'],s['euro_2018']['evaluable']),
        'stop2G_deltas_guideline_minus_trial_pp':[delta(a,b) for a,b in zip(c['stop_2g']['pct_at_12_and_48_months'],s['stop_2g']['pct_at_12_and_48_months'])]},
      'china_2022': {
        'maximum_observed_window_days':(date_b-date_a).days,'maximum_whole_months':months,
        'latest_start_compatible_with_118_mo_and_cutoff':back.isoformat(),
        'raw_relapse_days_not_inferred':True,
        'sokal_table_column_sums':[sum(x) for x in h['sokal_columns']],
        'sokal_missing_cells_if_exhaustive':[n-sum(col) for n,col in zip([h['n'],h['im_n'],h['second_generation_n']],h['sokal_columns'])],
        'crudely_retained_TFR_pct':pct(h['counts_last_reported_status'][0],h['n']),
        'reported_IM_control_mg_multiple_of_source':h['cited_enestnd_imatinib_mg']/s['enestnd']['imatinib_daily_mg']},
      'china_2025_2026_trials': {
        'stim2_relapse_band_percent_all_losses':[pct(x,s['stim2']['mmr_loss']) for x in s['stim2']['interval_events']],
        'stim2_same_bands_relative_to_full_cohort_not_a_KM':[pct(x,s['stim2']['per_protocol']) for x in s['stim2']['interval_events']],
        'euro_final_correct_timepoint_denominators':[v[1] for v in trial2024['paired_outcomes']],
        'euro_final_observed_pct':[pct(i,n) for i,n in trial2024['paired_outcomes']],
        'euro_434_divided_by_728_wrong_n_pct':pct(eu6,trial2024['eligible']),
        'after_ski_late_loss_pct':pct(s['after_ski']['loss_after_landmark_n'],s['after_ski']['landmark_TFR_n']),
        'after_ski_months_consensus_vs_lowest_followup_landmark':[v['china2026_consensus']['late_mmr_loss_month_cut'],s['after_ski']['landmark_month']],
        'dastop2_latest_correct_values_match_consensus':s['dastop2']['figure_corrected']==v['china2026_consensus']['dastop2_pct']}}


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--raw-dir',type=Path); args=ap.parse_args()
    inp=json.loads((HERE/'source-values.json').read_text()); out=run(inp)
    if args.raw_dir: out['raw_checks']=raw_checks(args.raw_dir,inp)
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
if __name__=='__main__': main()
