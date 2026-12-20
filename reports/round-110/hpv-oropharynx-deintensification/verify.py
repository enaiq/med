#!/usr/bin/env python3
"""Recalculate reported aggregate quantities. Optional local PDF check uses PyMuPDF."""
import argparse, hashlib, json, math, re, unicodedata
from fractions import Fraction as F
from pathlib import Path

base = Path(__file__).resolve().parent
arg = argparse.ArgumentParser()
arg.add_argument('--raw-dir', type=Path)
a = arg.parse_args()
d = json.loads((base / 'source-values.json').read_text())
pct = lambda n, N: 100 * n / N
r8 = lambda x: round(float(x), 8)

def fish2(e1, n1, e2, n2):
    """Exact two-sided conditional test; probability ordering uses integers."""
    k = e1 + e2
    c = lambda i: math.comb(n1, i) * math.comb(n2, k - i)
    seen = c(e1)
    return F(sum(c(i) for i in range(max(0, k - n2), min(n1, k) + 1) if c(i) <= seen),
             math.comb(n1 + n2, k))

def upper_bin(k, n, p):
    p = float(p)
    return sum(math.comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n + 1))

def lower_cp(k, n, alpha):
    lo, hi = 0., 1.
    for _ in range(70):
        m = (lo + hi) / 2.
        if upper_bin(k,n,m) < alpha: lo = m
        else: hi = m
    return (lo + hi) / 2.

def candidate_numerators(rate, N):
    want = F(str(rate))
    return [i for i in range(N+1) if want-F(1,20) <= F(100*i,N) < want+F(1,20)]

h = d['HN002']
k = [r[0] for r in h['failure_count_by_arm']]
q = [sum(r) for r in h['failure_count_by_arm']]
assert q == h['failure_total_fig2a_and_A5'] == h['figure_2_event_counts']['A']
assert [round(pct(i,N),1) for i,N in zip(k,q)] == h['china_section_423_local_recurrence_rate']
candidates = [candidate_numerators(x,N) for x,N in zip(h['china_section_423_local_recurrence_rate'],h['eligible'])]
assert candidates == [[],[]]
pfs = []
for n, e, printed, lcb in zip(h['evaluated_2y_pfs'],h['events_2y_pfs'],h['published_binary_pfs'],h['published_pfs_lcb']):
    s = n-e
    b = pct(s,n)
    p = upper_bin(s,n,h['published_pfs_alpha_null'])
    low = 100*lower_cp(s,n,.10)
    assert round(b,1) == printed and round(low,1) == lcb
    pfs.append({'surviving_without_pfs_event':s,'evaluable':n,'percentage':r8(b),'one_sided_p':r8(p),'exact_one_sided_lcb90_percent':r8(low)})
assert [round(i['one_sided_p'],2) for i in pfs] == [.04,.23]
pointer = []
for position, endpoint in h['figure_2_endpoints'].items():
    prose = h['efficacy_text_figure_pointers'][endpoint]
    pointer.append({'endpoint':endpoint,'text':prose,'printed_panel':position,'same':prose==position})
assert sum(not x['same'] for x in pointer) == 3
for position,x in h['figure_2_competing_and_censored'].items():
    assert [sum(i) for i in zip(h['figure_2_event_counts'][position],x['competing'],x['censored'])] == h['eligible']
hh = {int(j):v for j,v in h['cisplatin_dose_count_histogram'].items()}
assert sum(hh.values()) == h['cisplatin_assigned'] and sum(hh.values())-hh[0] == h['cisplatin_received']
counts = [hh[5]+hh[6],h['cisplatin_at_least_200']]
asgn = [round(pct(i,h['cisplatin_assigned']),1) for i in counts]
giv = [round(pct(i,h['cisplatin_received']),1) for i in counts]
assert asgn == [80.9,72.6] and giv == [83.6,75.0]
assert h['china_section_423_os'] == h['published_2y_os']
rr = d['RTOG1016']
l, u = [F(str(i)) for i in rr['raw_T_score']]
g = F(5,1000)
lt = 100*(1-l/u)
higher = 100*(u/l-1)
limits = [100*(1-(l+g)/(u-g)),100*(1-(l-g)/(u+g))]
assert not limits[0] <= rr['article_and_nl_claim_lower_percent'] <= limits[1]
assert round(float(higher)/10)*10 == rr['astro_claim_cisplatin_higher_percent']
toxs = {}
for name in ['acute','late']:
    to = rr[f'any_grade_3_4_{name}']
    ee, nn = to['events'], to['denominators']
    fp = fish2(ee[0],nn[0],ee[1],nn[1])
    assert round(float(fp),4) == to['published_p']
    toxs[name] = {'pct':[r8(pct(i,N)) for i,N in zip(ee,nn)], 'two_sided_fisher':r8(fp)}
assert rr['china_p']['PFS'] == rr['lancet_p']['PFS']
assert F(str(rr['china_p']['LRF'])) / F(str(rr['lancet_p']['LRF'])) == 10
e=d['E1308']
assert e['china_print_enrolled'] == e['evaluable'] < e['enrolled']
assert sum(e['posthoc_group_sizes']) == e['at_most_54_outcome_pool']
o=d['ORATOR2']
assert o['china_print_single_mdadi_value'] == o['one_year_mdadi'][0] and o['one_year_mdadi'][0] != o['one_year_mdadi'][1]
assert [round(pct(k,n)) for k,n in zip(o['tox_group_count'],o['allocated'])] == [67,71]
f=d['HN005']
assert f['sponsor_abstract_two_year_PFS']==f['2026_china_three_two_year_PFS']
result={
'hn002':{'failure_only_percent':[r8(pct(i,N)) for i,N in zip(k,q)],
 'failure_rate_if_dumped_on_full_arm_integer_matches':candidates,
 'same_local_only_numerator_over_all_eligible_pct':[r8(pct(i,N)) for i,N in zip(k,h['eligible'])],
 'first_failure_or_death_strata_totals':q,
 'two_year_local_regional_failure_pct_competing_risk':h['published_2y_lrf'],
 'two_year_pfs_binomial_check':pfs,'standalone_kaplan_meier_pct':h['published_km_pfs'],
 'nrg_2021_release_pct':h['sponsor_release_2021_binary_pfs'],
 'publication_figure_pointers':pointer,'cisplatin_5_to_6_and_200plus_numerators':counts,
 'cisplatin_assignment_denominator_pct':asgn,'cisplatin_exposure_denominator_pct':giv,
 'two_year_overall_survival_positive_control':h['published_2y_os']},
'rtog1016':{'participants_enrolled_randomized_eligible':[rr['enrolled'],sum(rr['randomized']),sum(rr['eligible'])],
 'reported_lr_p_factor':10,'toxicities':toxs, 'absolute_T_score_difference':r8(u-l),
 'cetuximab_lower_relative_to_cisplatin_pct':r8(lt),'rounding_extremes_pct':[r8(i) for i in limits],
 'cisplatin_higher_relative_to_cetuximab_pct':r8(higher)},
'e1308':{'enrolled_vs_evaluable_gap':e['enrolled']-e['china_print_enrolled'],
 'posthoc_pool':sum(e['posthoc_group_sizes']),
 'posthoc_pool_minimum_outside_cCR_exact54':e['at_most_54_outcome_pool']-e['cCR_exact_54_group']},
'orator2':{'two_mdadi_means':o['one_year_mdadi'],
 'rounded_grade_2_to_5_toxicity_pct':[round(pct(k,n)) for k,n in zip(o['tox_group_count'],o['allocated'])]},
'hn005':{'latest_phase2_and_additional_phase3_targets':f['A05_phase_II_target']+f['A05_additional_phase_III_target'],
 'two_year_PFS_downstream_positive_control':f['2026_china_three_two_year_PFS']}
}
def verify_pdf_sources(get_pdf):
    import fitz
    def norm(s):
        s=unicodedata.normalize('NFKC',s).casefold().replace('·','.').replace('\u00ad','')
        return re.sub(r'\s+', '',s)
    info=json.loads((base/'sources.json').read_text())['publication_sources']
    for k in ['china2023','hn002','rtog1016']:
        z=info[k]
        raw=get_pdf(z['local_pdf'])
        variants=[z]+([z['additional_verified_print_manifestation']] if 'additional_verified_print_manifestation' in z else [])
        assert any(len(raw)==p['bytes'] and hashlib.sha256(raw).hexdigest()==p['sha256'] for p in variants),k
        doc=fitz.open(stream=raw,filetype='pdf')
        for page,need in z['page_anchors'].items():
            text=norm(doc[int(page)-1].get_text())
            missing=[t for t in need if norm(t) not in text]
            assert not missing,(k,page,missing)
if a.raw_dir:
    verify_pdf_sources(lambda name:(a.raw_dir/name).read_bytes())
print(json.dumps(result,ensure_ascii=False,indent=2))
