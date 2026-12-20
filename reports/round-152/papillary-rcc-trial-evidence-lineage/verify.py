"""Reproduce paper-printed aggregate comparisons; run python3 -I verify.py."""
from math import comb, floor
from pathlib import Path
import json
import sys

raw = json.load(sys.stdin) if '--stdin' in sys.argv else json.loads(
    Path(__file__).with_name('evidence.json').read_text(encoding='utf-8'))
v = raw['values']
cn, fh, cal, pap, s = (v[k] for k in ('cn','fh','cal','pap','savoir'))

def pct(x, n):
    return 100*x/n

def rp(x, n):
    # Round percentages to nearest integer as displayed in these cases.
    return floor(pct(x, n)+0.5)

def lower(x, n):
    if x == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(90):
        p = (lo+hi)/2
        tail = sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(x,n+1))
        if tail < 0.025:
            lo = p
        else:
            hi = p
    return (lo+hi)/2

def cp(x, n):
    return [100*lower(x,n),100*(1-lower(n-x,n))]

def triple(x, n):
    return [rp(x,n),*(floor(p+0.5) for p in cp(x,n))]

assert cn['table3_fh'][0] == cn['body33_fh'][0]
assert cn['table3_fh'][1] != cn['body33_fh'][1]
assert cn['ref66_fh'] == cn['body33_fh'] == fh['registry_combination'] == fh['publication_combination']
assert [rp(x,n) for x,n in zip(fh['confirmed_responses'],fh['group_totals'])] == fh['percentage_printed']
assert fh['trial_id_used_in_hio_sintilimab_section'] == fh['trial_id_for_hio_citation_17_and_18']
assert fh['trial_id_used_in_hio_sintilimab_section'] != fh['safh']['trial_id']
assert fh['hio_52_2_cutoff_text'] < fh['safh']['abstract_cutoff'] < fh['safh']['final_cutoff']
c21, c23, c26 = (cal[k] for k in ('ascomet_2021','jco_2023','jco_2026'))
assert c21['enrolled'] == cn['caca_cal_enrolled'] == 42 and c21['treated'] == 41
assert rp(*c21['overall']) == cn['caca_cal_cRR_pct']
assert rp(*c21['met']) == cn['caca_cal_met_cRR_pct']
assert c21['pfs_month'][1] == cn['caca_cal_met_pfs']
assert c21['met_os_month'] == cn['caca_cal_met_os']
assert c23['met_printed'] == c23['pdl1_printed']
assert triple(*c23['overall']) == c23['overall_pct_ci']
assert triple(*c23['pdl1_printed']) == c23['pdl1_pct_ci']
met_x, met_n = c23['met_printed'][0], c26['met_population_n']
assert triple(*c23['met_printed']) != c23['met_pct_ci']
assert triple(met_x,met_n) == c23['met_pct_ci'] == c26['met_pct_ci']
candidate_denominators = [n for n in range(met_x,c26['itt']+1)
                         if triple(met_x,n) == c23['met_pct_ci']]
assert candidate_denominators == [17]

n = sum(pap['eligible_n_by_arm'])
ns = pap['eligible_n_by_arm']
i, f = (pap[k] for k in ('table_2021','table_2024'))
assert n == pap['randomized_n']-pap['excluded_n'] == 147
assert f['age_brackets_as_range'] == i['age_brackets']
assert f['age_median'][1:] == i['age_median'][1:]
assert f['age_brackets_as_range'][0] != i['prose_total_age_range']
assert sum(i['male_count'][1:]) == i['male_count'][0] == f['male_count'][0]
assert i['male_count'] == f['male_count']
assert rp(f['male_count'][-1],ns[-1]) == i['savolitinib_male_pct'] != f['savolitinib_male_pct']
assert f['other_count_by_arm'] == i['other_count_by_arm']
assert sum(i['other_count_by_arm']) == f['other_count_total'] == i['other_count_total']+i['unknown_count_total']
assert rp(i['other_count_total'],n) == i['other_pct_total'] == f['other_pct_total'] != rp(f['other_count_total'], n)
conditional_other_only = [narm-w-b-u for narm,w,b,u in zip(ns, i['white_count_by_arm'],
                         i['black_count_by_arm'], i['unknown_count_by_arm'])]
assert sum(conditional_other_only) == i['other_count_total']
assert [x+u for x,u in zip(conditional_other_only,i['unknown_count_by_arm'])] == f['other_count_by_arm']
results_rows = {}
for row in f['metastatic_rows']:
    counts = row['count']
    assert sum(counts) == row['total']
    assert rp(row['total'], n) == row['total_pct']
    arms = [rp(x,narm) for x,narm in zip(counts,ns)]
    pooled = [rp(x,n) for x in counts]
    print_pct = row['pct']
    if row['name'] == 'Bones':
        assert arms == print_pct
    else:
        assert pooled == print_pct
        assert all(x!=y for x,y in zip(arms,print_pct))
    results_rows[row['name']] = {'printed_pct':print_pct,'within_arm_pct':arms,'whole_set_pct':pooled}
assert cn['body_pap_pfs'] == [pap['initial_pfs_months_by_arm'][1],pap['initial_pfs_months_by_arm'][0]]
assert cn['body_pap_orr_pct'] == [pap['initial_orr_pct_by_arm'][1],pap['initial_orr_pct_by_arm'][0]]
assert sum(s['randomized']) == 60
assert sum(s['ch7_gain']) == 56 and sum(s['met_kinase_variation']) == 5
out={
 'calypso_9_over_27': {'pct':pct(9,27),'cp95':cp(9,27)},
 'calypso_9_over_17': {'pct':pct(9,17),'cp95':cp(9,17),'unique_rounded_ci_n':candidate_denominators},
 'calypso_2021_overall_and_met_pct':[pct(*c21['overall']),pct(*c21['met'])],
 'papmet_eligible_n':n,
 'papmet_savolitinib_male_pct':pct(f['male_count'][-1],ns[-1]),
 'papmet_other_total_pct_2021_2024':[pct(i['other_count_total'],n),pct(f['other_count_total'],n)],
 'papmet_conditional_other_only_by_arm':conditional_other_only,
 'papmet_metastatic_row_percentages':results_rows,
 'savoir_ch7_gain_and_met_variation_pct':[pct(sum(s['ch7_gain']),60),pct(sum(s['met_kinase_variation']),60)],
 'fh_hio_printed_id_and_safh_original_id':[fh['trial_id_used_in_hio_sintilimab_section'],fh['safh']['trial_id']],
 'fh_trial_group_cRR_pct':[pct(x,n) for x,n in zip(fh['confirmed_responses'],fh['group_totals'])],
}
print(json.dumps(out,ensure_ascii=False,indent=2))
