#!/usr/bin/env python3
"""Reproduce all three publisher forest plots from displayed aggregate means, SDs and n."""
import json
from math import erfc, exp, gamma, lgamma, log, log1p, sqrt
from pathlib import Path
from statistics import NormalDist

here = Path(__file__).resolve().parent
data = json.loads((here / 'inputs.json').read_text(encoding='utf-8'))
Q975 = NormalDist().inv_cdf(.975)


def chi2sf(x, k):
    """Upper chi-square tail for integer degrees of freedom."""
    target = k/2
    u = x/2
    a = 1.0 if k%2 == 0 else .5
    sf = exp(-u) if a == 1.0 else erfc(sqrt(u))
    while a < target:
        sf += exp(-u) * (u ** a) / gamma(a+1)
        a += 1
    return sf


def beta_cf(a, b, x):
    """Continued fraction for the regularized incomplete beta."""
    tiny = 1e-300
    d = 1/max(tiny, 1-(a+b)*x/(a+1))
    c, ans = 1.0, d
    for m in range(1,601):
        for coef in (m*(b-m)*x/((a+2*m-1)*(a+2*m)),
                     -(a+m)*(a+b+m)*x/((a+2*m)*(a+2*m+1))):
            d0 = 1+coef*d
            d = 1/(d0 if abs(d0) > tiny else tiny)
            c0 = 1+coef/c
            c = c0 if abs(c0) > tiny else tiny
            delta = c*d
            ans *= delta
        if abs(delta-1) < 1e-14:
            return ans
    raise ArithmeticError("beta did not converge")


def ibeta(a, b, x):
    if not 0 < x < 1:
        return min(1,max(0,x))
    logfront = lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x)
    front = exp(logfront)
    if x < (a+1)/(a+b+2):
        return front*beta_cf(a,b,x)/a
    return 1-front*beta_cf(b,a,1-x)/b


def f_sf(val, dfn, dfd):
    return ibeta(dfd/2,dfn/2,dfd/(dfd+dfn*val))


def weighted(w, y):
    return sum(x*t for x, t in zip(w, y)) / sum(w)


def meta(f):
    r = f['rows_mean_sd_n_experimental_then_control']
    y = [a-b for _,a,_,_,b,_,_ in r]
    v = [sa**2/na + sb**2/nb for _,_,sa,na,_,sb,nb in r]
    w = [1/vj for vj in v]
    mu0 = weighted(w,y)
    q = sum(wj * (yj-mu0)**2 for yj,wj in zip(y,w))
    df = len(r)-1
    denom = sum(w)-sum(wj**2 for wj in w)/sum(w)
    tau2 = max(0,(q-df)/denom) if f['method'] == 'DL' else 0
    weights = [1/(v_i+tau2) for v_i in v]
    mu = weighted(weights, y)
    se = 1/sqrt(sum(weights))
    z = abs(mu/se)
    return {
        'k': len(r), 'n': [sum(z[col] for z in r) for col in (3,6)],
        'MD': mu, 'CI95': [mu-Q975*se, mu+Q975*se], 'SE': se,
        'Z_abs': z, 'effect_P_normal_two_sided': erfc(z/sqrt(2)),
        'Q': q, 'df': df, 'heterogeneity_P': chi2sf(q,df),
        'I2_pct': 100 * max(0,1-df/q),
        'tau2': tau2,'weights_pct':[100*w_i/sum(weights) for w_i in weights]
    }


a = data['jiao_2023']['published_abstract']
figs = data['jiao_2023']['figures']
out = {}
for outcome, f in figs.items():
    check = meta(f)
    assert check['n']==f['n'] and check['df']==f['df']
    assert abs(check['MD']-f['printed_MD']) < .006
    assert all(abs(a-b) < .006 for a,b in zip(check['CI95'],f['printed_CI95']))
    assert abs(check['Z_abs']-f['Z'])<.006
    assert abs(check['Q']-f['Q'])<.012
    assert check['effect_P_normal_two_sided'] < f['effect_P_upper']
    assert round(check['I2_pct']) == f['I2']
    check['abstract'] = a[outcome]
    if 'heterogeneity_P_printed' in f:
        assert abs(check['heterogeneity_P']-f['heterogeneity_P_printed']) < .005
        check['figure_heterogeneity_P_printed'] = f['heterogeneity_P_printed']
    out[outcome] = check
x=a['MMSE']
center = sum(x['CI95'])/2
out['MMSE_abstract_contrast'] = {
    'abstract_ci_midpoint':center,
    'distance_between_abstract_MD_and_its_ci_midpoint':round(x['MD']-center, 6),
    'minimum_distance_under_rounding_to_two_decimals':round(x['MD']-center-.01, 6),
    'abstract_MD_minus_rounded_forest_MD':round(x['MD']-figs['MMSE']['printed_MD'], 6),
}
i2_range = [(data['jiao_2023']['body_MMSE_heterogeneity']['I2_pct'] + d)/100 for d in (-.5,.5)]
df = figs['MMSE']['df']
q_range = [df/(1-i2) for i2 in i2_range]
p_range = [chi2sf(q,df) for q in reversed(q_range)]
assert p_range[1] < .025
out['MMSE_body_heterogeneity_contrast'] = {
    'df':df, 'Q_range_for_body_I2_rounding_to_51_percent':q_range,
    'Q_based_P_range_for_body_I2_rounding_to_51_percent':p_range, 'body_P':.03,
}
out['perez_2022_abstract'] = {}
shared = data['perez_2022_abstract']
for label in ('MMSE','MAT','FAB','QoL_AD','GDS_15'):
    r=shared[label]
    p_calc=f_sf(r['f'],*r['df'])
    eta=r['f']*r['df'][0]/(r['f']*r['df'][0]+r['df'][1])
    assert abs(p_calc-r['p'])<.0005 and abs(eta-r['eta2_partial'])<.0005
    out['perez_2022_abstract'][label]={'F_tail':p_calc,'eta2_partial':eta,'published_F':r['f'],'published_df':r['df'],'published_p':r['p']}
assert out['perez_2022_abstract']['QoL_AD']==out['perez_2022_abstract']['GDS_15']
out['remcare_f_df_controls'] = {
    key: {'F':val['f'],'df':val['df'],'F_tail':f_sf(val['f'],*val['df']),'published_p':val['p']}
    for key,val in data['remcare'].items() if isinstance(val, dict)
}
for row in out['remcare_f_df_controls'].values():
    fs = [f_sf(row['F']+d, *row['df']) for d in (-.005, .005)]
    assert min(fs) < row['published_p']+.005 and max(fs) >= row['published_p']-.005, row
    row['P_range_from_rounding_F_only'] = [min(fs), max(fs)]
out['remcare_2016_10m_endpoint_n'] = {
    key:sum(data['remcare']['completed_pairs_10months_2016'])-data['remcare'][key]['missing_in_350']
    for key in ('QoL_AD','caregiver_GHQ28_log')
}
print(json.dumps(out, ensure_ascii=False, indent=2))
