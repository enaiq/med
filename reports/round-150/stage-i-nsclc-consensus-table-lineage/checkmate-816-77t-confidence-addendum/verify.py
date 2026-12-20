"""Use python3 -I verify.py, or choose --stdin to parse evidence JSON from stdin."""
from math import log
from statistics import NormalDist
from pathlib import Path
import json
import sys
d = (json.load(sys.stdin) if '--stdin' in sys.argv
     else json.loads(Path(__file__).with_name('evidence.json').read_text(encoding='utf-8')))['published']
t = d['816']
c, i = t['chinese_2025_repeated'], t['ema_later_interim']
assert c['hr'] == i['hr']
assert c['limits'] == i['adj'] != i['nominal']
assert round(i['p'], 3) == c['p']
assert c['conf'] == i['nominal_conf'] != i['adj_conf']
assert i['p'] > i['boundary']
assert abs((1-i['adj_conf'])-i['boundary']) < 1e-12
assert sum(i['n']) == 358
s = d['77t']
assert s['chinese_2025_sister_efficacy']['limits'] == s['nejm_primary_efficacy']['limits']
assert s['chinese_2025_sister_efficacy']['conf'] == s['fda_primary_efficacy']['conf']
assert s['fda_primary_efficacy']['limits'] != s['nejm_primary_efficacy']['limits']
h = s['initial_pcr']
assert sum(h['itt']) == 461
assert [round(100*x/y,1) for x,y in zip(h['pcr_counts'],h['itt'])] == [25.3,4.7]
# Approximate nominal/adjusted model-scale uncertainty from rounded limits.
def se95(limits, level):
    return log(limits[1]/limits[0]) / (2*NormalDist().inv_cdf((1+level)/2))
result = {
    '816_early_OS_adjusted_alpha':round(1-i['adj_conf'],7),
    '816_early_OS_p_minus_boundary':round(i['p']-i['boundary'],7),
    '816_early_OS_p_to_boundary_ratio':i['p']/i['boundary'],
    '816_log_SE_from_adjusted_bounds':se95(i['adj'],i['adj_conf']),
    '816_log_SE_from_nominal_bounds':se95(i['nominal'],i['nominal_conf']),
    '816_log_SE_if_adjusted_bounds_mislabeled_95':se95(i['adj'],c['conf']),
    '77T_pCR_percent_by_randomized_arm':[round(100*x/n,1) for x,n in zip(h['pcr_counts'],h['itt'])]
}
print(json.dumps(result,indent=2))
