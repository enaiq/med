#!/usr/bin/env python3
"""Independent reconstruction using only published study margins, rounded estimates, and Python stdlib."""
import argparse,itertools,json,math
from decimal import Decimal as D,ROUND_HALF_UP
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def r(v,p=3):
    return str(D(str(v)).quantize(D(10)**(-p),rounding=ROUND_HALF_UP))

def rs(v,p=3): return float(r(v,p))
def delta(scene):
    a,b,c=scene
    return (c-a-b+1,(c-a-b+1)/c,(c-1)/(a+b-2))

def fourcell(total_cases,total_non,d,adl,x,y):
    return [(total_cases-d[0]-adl[0]+x,total_non-d[1]-adl[1]+y),
            (d[0]-x,d[1]-y),(adl[0]-x,adl[1]-y),(x,y)]

def sat(g):
    v=[1/i+1/j for i,j in g]
    cov=[[v[0]+(v[i+1] if i==j else 0) for j in range(3)] for i in range(3)]
    unadjusted_or=[c*g[0][1]/(n*g[0][0]) for c,n in g[1:]]
    b3=[r(math.log(x)) for x in unadjusted_or]
    return unadjusted_or,b3,cov

def delta_ci(rounded_b,cov):
    a,b,c=map(lambda e:math.exp(float(e)),rounded_b)
    pt=delta((a,b,c))
    grads=((-a,-b,c),(-a/c,-b/c,(a+b-1)/c),(-a/(a+b-2),-b/(a+b-2),c/(c-1)))
    ses=[math.sqrt(sum(g[i]*cov[i][j]*g[j] for i,j in itertools.product(range(3),repeat=2))) for g in grads]
    p=pt[2]
    out=[(x,x-1.96*y,x+1.96*y) for x,y in zip(pt[:2],ses[:2])]
    out.append((p,p*math.exp(-1.96*ses[2]),p*math.exp(1.96*ses[2])))
    return [[r(x) for x in a] for a in out]

def case(a,m):
    d=m['depression_marginals_case_noncases']; e=a['exposed_case_noncases'];n=m['N'];c=m['cases']
    g=a['reported_interactions_3dp']; targets=[v[0] for v in g]; tnc=n-c
    exact=[]; raw_match=[]; rr_match=[]; possible=0
    for x in range(max(0,d[0]+e[0]-c),min(d[0],e[0])+1):
        for y in range(max(0,d[1]+e[1]-tnc),min(d[1],e[1])+1):
            cells=fourcell(c,tnc,d,e,x,y)
            if any(k<1 for cell in cells for k in cell): continue
            ors=[i*cells[0][1]/(j*cells[0][0]) for i,j in cells[1:]]
            rrs=[i/(i+j)/(cells[0][0]/sum(cells[0])) for i,j in cells[1:]]
            possible+=1
            approx=[math.exp(rs(math.log(x0))) for x0 in ors]
            def is_match(vals):
                if abs(vals[0]+vals[1]-2)<1e-12:return False
                sur=delta(vals)
                return all(abs(z-float(t))<=0.00050001 and r(z)==t for z,t in zip(sur,targets))
            if is_match(rrs):rr_match.append([x,y])
            if is_match(ors):raw_match.append([x,y])
            if is_match(approx):
                ori,br,co=sat(cells);
                cival={}
                for prec in [2,3,4,5,6,7,8,9,None]:
                    cm=co if prec is None else [[rs(v,prec) for v in row] for row in co]
                    ints=delta_ci(br,cm)
                    if ints==g:cival['full' if prec is None else str(prec)]=ints
                exact.append({'joint_exposed_cases_and_noncases':[x,y],'four_cells_00_10_01_11_case_noncases':cells,
                              'exact_unadjusted_OR_10_01_11':[r(k,9) for k in ori],
                              'crude_coefficients_log_OR_at_three_decimals':br,
                              'unrounded_unadjusted_OR_derived_points':[r(p,9) for p in delta(ori)],
                              'unrounded_unadjusted_RR_derived_points':[r(p,9) for p in delta(rrs)],
                              'case_precise_observed_frequency_pct':[r(100*c0/(c0+nc),3) for c0,nc in cells],
                              'covariance_decimals_where_9_printed_numbers_equal':cival})
    ao=[D(x) for x in a['adjusted_OR_10_01_11']]
    point=[r(v) for v in delta(ao)]
    bounds=list(zip(*(delta(z) for z in itertools.product(*[(v-D('.0005'),v+D('.0005'))for v in ao]))))
    rbound=[[r(min(x),6),r(max(x),6)] for x in bounds]
    assert len(exact)==1 and exact[0]['covariance_decimals_where_9_printed_numbers_equal']
    assert not raw_match and not rr_match
    return {'positive_cell_candidate_tables':possible,'same_printed_points_unrounded_OR_matches':raw_match,
            'same_printed_points_raw_RR_matches':rr_match,'same_printed_points_three_dp_log_OR_matches':exact,
            'recomputed_from_adjusted_table3_printed_ORs':point,'adjusted_table3_print_rounding_induced_envelopes':rbound}

def main(d):
    l=d['Lin_CLHLS_2018']
    out={k:case(v,l) for k,v in l['study_ADL_groups'].items()}
    y=d['Yang_Twins_Sweden_2021']
    swiss={'depression_N':sum(y['depression_temporal_groups_N']),'dementia_union_cases':sum(y['dementia_case_types'].values()),
           'recombined_total_N':sum(y['depression_temporal_groups_N'])+y['no_depression_N']}
    assert swiss['recombined_total_N']==y['N']
    a,b=y['discordant_twin_pairs'][0][1],y['discordant_twin_pairs'][1][0]
    swiss['crude_pair_OR']=r(a/b,4)
    swiss['pair_total']=sum(sum(x) for x in y['discordant_twin_pairs'])
    swiss['GEE_allcause_relative_odds_increases_pct']=[
        r(100*(D(y[z][0][0])-1),0) for z in ('midlife_case_ORs_all_AD_VaD','late_case_ORs_all_AD_VaD')]
    u=d['Yang_UKB_2023']
    assert u['untreated_N']+u['treated_N']==u['table1_total_depression_n']
    hp=[r(100*(1-D(u['model2_HR_all_cause'][i])),0)for i in [0,2,1]]
    blue=d['Bluebook_2024']; rot=d['Geerlings_Rotterdam_2008']
    checks={'Yang_Twin':swiss,'UKB_2023':{'relative_hazard_decrease_model2_CI_pct':hp,
        'untreated_over_treated_HR_from_same_model2_reverse':r(1/D(u['model2_HR_all_cause'][0]),5),
        'untreated_over_treated_HR_from_same_model3_reverse':r(1/D(u['model3_HR_all_cause'][0]),5),
        'observed_cases_sum':sum(u['cases_treated_and_untreated']),
        'overall_dementia_case_types_sum':sum(u['overall_dementia_case_types']),
        'abstract_minus_reconstructed_treatment_cohort':u['abstract_depression_n']-u['table1_total_depression_n'],
        'table_treatment_groups_sum':sum(u['treatment_categories_table_forest']),
        'Fig3_caption_treatment_groups_sum':sum(u['treatment_categories_Fig3_caption'])},
        'Bluebook':{'Liou_four_admin_groups_sum':sum(blue['Liou_Schizophrenia_Bipolar_MDD_control_n']),
        'arithmetic_2015_all_age_times_3_4_percent_not_a_case_estimate':r(D(blue['national_population_2015_year_end'])*D(blue['Chinese_mental_health_survey_major_depression_lifetime_percent'])/100,0),
        'implied_lifetime_population_from_printed_count_and_rate':r(100*D(blue['Chinese_bluebook_lifetime_count'])/D(blue['Chinese_mental_health_survey_major_depression_lifetime_percent']),0)},
        'Geerlings':{'history_reported_groups_sum':sum(rot['history_early_late_n']),
        'late_AD_CI_includes_one': D(rot['late_AD_HR'][1])<=1<=D(rot['late_AD_HR'][2])}}
    return {'Lin_CLHLS_2018':out,'additional_source_controls':checks}
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--check',action='store_true')
    a=parser.parse_args();out=json.dumps(main(json.loads((ROOT/'inputs.json').read_text())),indent=2,ensure_ascii=False,sort_keys=True)+'\n'
    if a.check:
        assert out==(ROOT/'results.json').read_text()
        print('PASS: exhaustive published-margin and delta-interval fixtures match.')
    else: print(out,end='')
