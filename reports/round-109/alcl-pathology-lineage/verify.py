#!/usr/bin/env python3
"""Reproduce ALCL checks from published aggregate inputs. Original files are optional and local."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import comb, erfc, exp, gamma, log, sqrt
from pathlib import Path
from statistics import median


def r(x):
    return round(float(x), 8)


def tail(x, df=1):
    z = x / 2
    d = 1 if df % 2 else 2
    p = erfc(sqrt(z)) if d == 1 else exp(-z)
    while d < df:
        a = d / 2
        p += exp(-z) * z**a / gamma(1+a)
        d += 2
    return p


def count_tests(totals, positives):
    """Pearson, likelihood ratio, Yates (2×2), and probability-ordered exact tests."""
    n, cr = sum(totals), sum(positives)
    pstat = ystat = lstat = 0.0
    for total, pos in zip(totals, positives):
        for a,e in zip((pos,total-pos),(cr*total/n,(n-cr)*total/n)):
            pstat += (a-e)**2/e
            ystat += max(0, abs(a-e)-.5)**2/e
            if a:
                lstat += 2*a*log(a/e)
    df = len(totals)-1
    def wt(k):
        out=1
        for a,b in zip(totals,k):
            out*=comb(a,b)
        return out
    observed=wt(positives)
    exact_weight=sum(wt(k) for k in product(*(range(v+1) for v in totals))
                     if sum(k)==cr and wt(k)<=observed)
    result={'Pearson_chi2':r(pstat),'Pearson_p':r(tail(pstat,df)),
            'likelihood_ratio_chi2':r(lstat),'likelihood_ratio_p':r(tail(lstat,df)),
            'Fisher_probability_ordered_p':r(exact_weight/comb(n,cr))}
    if df==1:
        result.update(Yates_chi2=r(ystat),Yates_p=r(tail(ystat)))
    return result


def km_states(n):
    """All finite transitions: either censoring, or d tied failures."""
    queue=[(n,F(1),F(0))]
    seen=set()
    while queue:
        risk,s,var=queue.pop()
        if (risk,s,var) in seen:
            continue
        seen.add((risk,s,var))
        if risk:
            queue.append((risk-1,s,var))
            for d in range(1,risk+1):
                queue.append((risk-d,s*F(risk-d,risk),var+F(d,risk*(risk-d)) if d<risk else F(0)))
    return seen


def chen():
    rows={
        'age':([14,14,12],[9,10,6],.523),'B symptoms':([15,25],[11,14],.433),
        'LDH':([15,25],[10,15],.673),'ECOG':([27,13],[18,7],.663),
        'extranodal sites':([13,27],[12,13],.019),'IPI':([17,23],[14,11],.026),
        'ALK':([22,18],[17,8],.033),'Ki-67':([14,26],[12,13],.040)}
    part={}
    for key,(nn,cr,p) in rows.items():
        q=count_tests(nn,cr)
        matching=[k for k in q if k.endswith('_p') and round(q[k],3)==p]
        assert (sum(nn),sum(cr))==(40,25)
        part[key]={'printed_n':nn,'printed_CR':cr,'CR_sum':sum(cr),'printed_p':p,
                   'replay_matching_print_precision':matching,'tests':q}
    wal=[]
    for hr,low,high,p in ((13.458,1.303,139.013,.029),(14.453,1.133,184.308,.040),
                          (3.928,.251,61.537,.330),(6.018,.452,80.078,.174)):
        se=log(high/low)/(2*1.959963984540054)
        q=erfc(abs(log(hr))/se/sqrt(2))
        assert round(q,3)==p
        wal.append({'OR':hr,'CI':[low,high],'printed_p':p,'back_calculated_Wald_p':r(q)})
    perturb={}
    for key in ('ALK','Ki-67'):
        nn,cr,_=rows[key]
        perturb[key]=[count_tests(nn,[v+(j==i) for j,v in enumerate(cr)])
                      for i in range(len(cr))]
    sv={str(s) for _,s,_ in km_states(2)}
    assert sv=={'0','1/2','1'}
    target,v=F(2,3),F(1,6)
    initial=[n for n in range(1,5) if any(s==target and vv==v for _,s,vv in km_states(n))]
    assert initial==[3,4]
    return {'cohort_n':40,'prose_CR_n':26,'table1_CR_partitions':part,
            'table1_B_symptoms_printed_p_matches_other_ECOG_Pearson_at_three_decimals':
                part['B symptoms']['printed_p']==round(part['ECOG']['tests']['Pearson_p'],3),
            'one_more_CR_in_first_or_second_group_sensitivity_only':perturb,'table2_independent_log_Wald_controls':wal,
            'clinical_Ki67_gte80':25,'table1_and_3_Ki67_gte80':26,
            'BCL2_prose_positive_tested':[2,23],'BCL2_table3_pos_neg':[4,19],
            'BCL2_table3_positive_PFS_pct_and_SE_points':[66.7,27.2],
            'KM_possible_S_at_n_two':['0','1/2','1'],'Greenwood_prior_risk3_single_event_S_SE':[r(target),r(float(target)*sqrt(v))],
            'initial_N_at_most4_with_matching_S_and_SE':initial,
            'PAX5_table3_pos_neg':[1,18],'PAX5_3Y_OS_nominal_logrank_p':.010,
            'PAX5_finest_nonrandomized_exact_p_if_single_label_is_exchangeable':r(1/19),
            'PAX5_asymptotic_p_given_printed_chi2_6_604':r(tail(6.604)),
            'CD56_same_positive_tested_control_across_prose_and_table':[4,15],
            'CHOP_ECHOP_counts_and_Fisher_control':{'n':[18,12],'CR':[7,10],'tests':count_tests([18,12],[7,10])}}


# Original aggregate-chart coordinates. Read flat bands beside x-axis ticks.
WEI_SOURCE_SHAPE=(3968,1293)
WEI_Y100_Y0=(82.5,1100.5)
WEI_PLATEAUS={
    'OS_12_month_tick_right': (443,365,386,376.5),
    'OS_36_month_tick_right': (840,447,465,457.0),
    'PFS_12_month_tick_right': (2472,670,690,681.0),
    'PFS_36_month_tick_right': (2897,670,690,681.0)}
WANG_SOURCE_SHAPE=(896,827)
WANG_X0_X60=(154.5,453.0)
WANG_Y100_Y0=(38.5,674.5)
WANG_PLATEAUS={
    'before_median':(415,343,357,352.0),
    'after_median':(433,356,374,361.5),
    'near_60_tick_right':(460,369,383,375.5)}


def survival_pct(y,axis):
    start,end=axis
    return r(100*(end-y)/(end-start))


def wei():
    rows={'age >60':(1,12,5.730,.046),'B symptoms':(11,22,1.454,.228),
          'advanced stage':(11,27,.087,.768),'ECOG >=2':(4,11,.011,.917),
          'LDH':(4,22,5.636,.022),'extranodal sites':(7,19,.022,.883),
          'IPI 3–5':(6,20,1.052,.305),'CR':(12,14,4.741,.003)}
    q={}
    for k,(a,b,c,p) in rows.items():
        q[k]={'positives':[a,b],'printed_chi2':c,'printed_p':p,
              'p_ordinary_df1_if_using_printed_chi2':r(tail(c)),
              'tests_using_printed_group_denominators':count_tests([14,34],[a,b])}
    alloc=[]
    for missing_pos in range(4):
        ns=[14-missing_pos,34-(3-missing_pos)]
        if ns[0]<12 or ns[1]<14:
            continue
        out=count_tests(ns,[12,14])
        alloc.append({'denominators':ns,'positive_CR':[12,14],
                      'rates_pct':[r(100*12/ns[0]),r(100*14/ns[1])],**out})
    assert round(q['CR']['tests_using_printed_group_denominators']['likelihood_ratio_p'],3)==.003
    assert round(alloc[1]['Fisher_probability_ordered_p'],3)==.003
    assert round(q['age >60']['tests_using_printed_group_denominators']['Pearson_p'],3)==.046
    assert round(q['LDH']['tests_using_printed_group_denominators']['Pearson_p'],3)==.022
    return {'printed_total_age_min_max':[18,79],'printed_ALK_pos_neg_age_min_max':[[13,66],[22,79]],
            'Table1_full_ALK_denominators':[14,34],'Table1_binary_rows':q,'CR_45_evaluable_possible_allocations':alloc,
            'treatment_flow_total_treated_CR_evaluable':[48,46,45],'CR_and_ORR_counts_among_45':[26,32],
            'matching_CR_and_ORR_pct_among_45':[r(100*26/45),r(100*32/45)],
            'public_figure_counts':{'Figure1_caption':46,'Figure2_ALK_pos_neg':[14,34],
                                    'Figure4_no_lung_lung':[37,11],'prose_end_followup_alive_dead':[30,18]},
            'Figure1_page':3,'Figure1_native_size':WEI_SOURCE_SHAPE,'Figure1_y_ticks_100_and_0':WEI_Y100_Y0,
            'Figure1_plateaus':{k:{'x':x,'band_y':(lo,hi),'line_y':y,'survival_pct':survival_pct(y,WEI_Y100_Y0)}
                                for k,(x,lo,hi,y) in WEI_PLATEAUS.items()}}


def wang():
    a, adults = [51,41], [23,31]
    kid=[n-x for n,x in zip(a,adults)]
    x0,x60=WANG_X0_X60
    points={k:{'x':x,'band_y':(lo,hi),'line_y':y,
               'months_from_tick_interpolation':r(60*(x-x0)/(x60-x0)),
               'survival_pct':survival_pct(y,WANG_Y100_Y0)}
            for k,(x,lo,hi,y) in WANG_PLATEAUS.items()}
    assert points['before_median']['survival_pct']>50>points['after_median']['survival_pct']
    assert sum(adults)==54 and sum(kid)==38 and a==[k+c for k,c in zip(kid,adults)]
    return {'cohort_ascertained_n':92,'figure_OS_evaluable_n':73,'caption_median_OS_month':67,
            'text_mean_OS_month':67,'text_3_5Y_OS_pct':[60,47],
            'latest_possible_KM_median_month_if_same_curve':60,
            'Figure1_page':5,'Figure1_native_size':WANG_SOURCE_SHAPE,
            'Figure1_axes_x0_x60':WANG_X0_X60,'Figure1_y_ticks_100_and_0':WANG_Y100_Y0,'Figure1_points':points,
            'ALK_all_children_adults_pos_neg':[a,kid,adults],'printed_child_adult_ALK_pct':[76,42],
            'ALK_child_adult_pct_from_published_table_margins':[r(100*v[0]/sum(v)) for v in (kid,adults)]}


def zhong():
    # Article Figure 1A uses separate tracks. Rows IHC +/−; columns NGS +/−.
    calls=[[12,2],[0,22]]
    return {'n':sum(map(sum,calls)),'IHC_vs_NGS_cross_table':calls,
            'IHC_fig1B_group_sizes_pos_neg':list(map(sum,calls)),
            'NGS_rearrangement_pos_and_not_detected':list(map(sum,zip(*calls))),
            'two_tracks_disagree_n':calls[0][1]+calls[1][0],
            'sensitivity_using_stated_IHC_reference':r(12/14),'specificity_using_stated_IHC_reference':1.0,
            'p_fig1B_explicit_IHC_and_abstract_rearrangement_wording':.027,
            'Figure1A_page':5,'Figure1A_native_size':[1688,1499]}


def optional_originals(args):
    spec=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    expected={row['verification_role']:row['sha256'] for row in spec['publications']}
    checked={}
    for role,name in args.original:
        p=Path(name)
        if role not in expected or role in checked or not p.is_file():
            raise ValueError('each recognized role expects one regular local file')
        h=sha256()
        with p.open('rb') as file:
            for x in iter(lambda:file.read(65536),b''):
                h.update(x)
        if h.hexdigest()!=expected[role]:
            raise ValueError('local fingerprint differs for '+role)
        checked[role]=p
    if not args.validate_figures:
        return
    import fitz
    def image(role,page_nr,shape):
        with fitz.open(checked[role]) as doc:
            candidates=[im[0] for im in doc[page_nr-1].get_images() if im[2:4]==shape]
            if len(candidates)!=1:
                raise ValueError('native chart dimensions differ')
            pix=fitz.Pixmap(doc,candidates[0])
        return pix
    for role,page,shape,bands in (
        ('wei-publication',3,WEI_SOURCE_SHAPE,WEI_PLATEAUS),
        ('wang-publication',5,WANG_SOURCE_SHAPE,WANG_PLATEAUS)):
        if role not in checked:
            continue
        pix=image(role,page,shape)
        a=pix.samples
        assert pix.n==1
        for k,(x,lo,hi,y) in bands.items():
            yy=[i for i in range(lo,hi+1)
                if sum(a[i*pix.stride+j]<116 for j in range(x-2,x+3))>=3]
            assert abs(median(yy)-y)<=.5, (role,k)
    if 'zhong-publication' in checked:
        pix=image('zhong-publication',5,(1688,1499))
        assert pix.n==3
        a=pix.samples
        for start in (94,95,96,97):
            for step in (25.55,25.60,25.65,25.70):
                pairs=[[0,0],[0,0]]
                for i in range(36):
                    x=round(start+step*i)
                    ihc=a[1470*pix.stride+3*x]<201
                    ngs=a[1420*pix.stride+3*x]<201
                    pairs[int(not ihc)][int(not ngs)]+=1
                assert pairs==zhong()['IHC_vs_NGS_cross_table']
    if not any(k in checked for k in ('wei-publication','wang-publication','zhong-publication')):
        raise ValueError('figure verification requires at least one relevant local original')


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--original',nargs=2,metavar=('ROLE','LOCAL_PATH'),action='append',default=[])
    p.add_argument('--validate-figures',action='store_true',help='verify aggregate chart features in supplied local originals with PyMuPDF')
    args=p.parse_args()
    if args.original or args.validate_figures:
        try:
            optional_originals(args)
        except (OSError,ValueError,ImportError) as e:
            p.error(str(e))
    out={'Chen_Zhejiang':chen(),'Wei_Beijing_Union':wei(),'Wang_Peking_University':wang(),'Zhong_Fujian':zhong()}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
