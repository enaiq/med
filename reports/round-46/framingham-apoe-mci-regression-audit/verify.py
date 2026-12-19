#!/usr/bin/env python3
"""Recalculate publication aggregates and analytic model bounds; no participant data."""
from pathlib import Path
from decimal import Decimal
from itertools import product
import json,math
import numpy as np
from scipy.special import expit,logit
from scipy.stats import chi2, chi2_contingency, fisher_exact, norm, ttest_ind_from_stats

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'published-aggregates.json').read_text())
N0,N1=S['n']
c0,c1=S['results_section_2_apoe_carriers']
r0,r1=S['results_section_2_apoe_noncarriers']
APOE=S['table_3']['APOE']; FRS=S['table_3']['FRS']; ALPHA=S['table_3']['intercept']

def interval(v):
    v=Decimal(v); eps=Decimal('0.5')*Decimal(10)**v.as_tuple().exponent
    return float(v-eps),float(v+eps)

def nearest_compatible(n,label_pct):
    lo,hi=interval(label_pct)
    return [i for i in range(n+1) if lo<=100*i/n<=hi]

def wilson(k,n):
    z=norm.ppf(.975); p=k/n; a=1+z*z/n
    m=(p+z*z/(2*n))/a
    d=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/a
    return [m-d,m+d]

def param_bounds():
    ma=(r0,c0); nl=(r0+r1,c0+c1)
    precision_bound=math.sqrt(sum(1/j for j in [r0,r1,c0,c1]))
    groups_p=np.asarray(ma)/np.asarray(nl)
    design=np.asarray([[1,0],[1,1]])
    weights=np.asarray(nl)*groups_p*(1-groups_p)
    independent_binary_fit=np.linalg.solve(design,logit(groups_p))
    model_cov=np.linalg.inv(design.T@(weights[:,None]*design))
    assert abs(math.sqrt(model_cov[1,1])-precision_bound)<1e-14
    assert np.max(abs(design.T@(np.asarray(ma)-np.asarray(nl)*expit(design@independent_binary_fit))))<1e-13

    ua=interval(ALPHA['B'])[1]; ub=interval(APOE['B'])[1]; ux=interval(FRS['B'])[1]
    ranges=[]
    min_mass=0
    for g,nb,events,k in [(0,nl[0],ma[0],.32),(1,nl[1],ma[1],.42)]:
        a=ua+ub*g; root=math.sqrt(1-4*k/ux)
        critical=[0.,1.]
        for pp in [(1-root)/2,(1+root)/2]:
            xx=(logit(pp)-a)/ux
            if 0<xx<1: critical.append(float(xx))
        residual=[float(expit(a+ux*xx)-expit(a)-k*xx) for xx in critical]
        assert max(residual)<1e-14
        minscore=(events-nb*float(expit(a)))/k
        ranges.append(dict(coded_group=g,group_n=nb,observed_events=events,base_probability=float(expit(a)),slope=k,
            stationary_and_end_points=sorted(zip(critical,residual)),minimum_sum_FRS=minscore))
        min_mass+=minscore
    max_mass=sum(n*interval(m)[1] for n,m in zip(S['n'],S['table_1_frs_mean']))
    assert min_mass>max_mass
    conditional_ci=[math.exp(s*1.959964*precision_bound+float(APOE['B'])) for s in (-1,1)]
    or_table=chi2_contingency([[c0,r0],[c1,r1]],correction=False)
    return dict(APOE_2_by_2=dict(pearson_chi2=float(or_table.statistic),pearson_p=float(or_table.pvalue),
               unadjusted_binary_OR=math.exp(float(independent_binary_fit[1]))),
             standard_binary_SE_minimum=precision_bound,
             standard_binary_reported_SE_rounding_ceiling=interval(APOE['SE'])[1],
             standard_binary_se_ratio_minimum=precision_bound/interval(APOE['SE'])[1],
             standard_binary_model_max_wald_if_B_as_printed=(interval(APOE['B'])[1]/precision_bound)**2,
             narrowest_standard_wald_OR_CI_at_printed_B=conditional_ci,
             equality_positive_control_coefficients=independent_binary_fit.tolist(),
             equality_positive_control_SE=math.sqrt(model_cov[1,1]),
             two_predictor_fit_score_mass=dict(coefficient_rounding_upper=dict(intercept=ua,APOE=ub,FRS=ux),
                groups=ranges,minimum_sum_FRS=min_mass,maximum_sum_FRS=max_mass,gap=min_mass-max_mass))

def dosage_control():
    # Synthetic design, preserving only published 0 versus 1-or-2 genotype margins.
    # A post hoc illustrative assignment of 23 dose-2 records in each outcome group.
    # These artificial dosage allocations are neither inferred genotypes nor observed records.
    y=np.array([r0,c0-23,23],dtype=float)
    other=np.array([r1,c1-23,23],dtype=float)
    nt=y+other; design=np.column_stack([np.ones(3),[0,1,2]])
    beta=np.zeros(2,dtype=float)
    for _ in range(20):
        p=expit(design@beta); w=nt*p*(1-p)
        beta+=np.linalg.solve(design.T@(w[:,None]*design),design.T@(y-nt*p))
    p=expit(design@beta); w=nt*p*(1-p)
    cov=np.linalg.inv(design.T@(w[:,None]*design))
    return dict(synthetic=True,chart_only='counterexample to binary-bound extension to 0/1/2-dose coding',
       same_binary_margins=[int(y[1:].sum()),int(other[1:].sum()),int(y[0]),int(other[0])],
       per_copy_log_OR=float(beta[1]),per_copy_model_SE=math.sqrt(cov[1,1]),
       scores_zero_residual=float(np.max(abs(design.T@(y-nt*p)))))

def operating():
    p=S['figure_1_operating_point']
    tp=nearest_compatible(N0,p['sensitivity_percent'])
    tn=nearest_compatible(N1,p['specificity_percent'])
    assert len(tp)==len(tn)==1
    tp,tn=tp[0],tn[0]; fn,fp=N0-tp,N1-tn
    sens,spec=tp/N0,tn/N1
    return dict(tp=tp,fn=fn,tn=tn,fp=fp,sensitivity=sens,specificity=spec,
      ppv=tp/(tp+fp),npv=tn/(tn+fn),baseline_event_share=N0/(N0+N1),
      ppv_wilson=wilson(tp,tp+fp),npv_wilson=wilson(tn,tn+fn),
      youden=sens+spec-1,positive_likelihood_ratio=sens/(1-spec),negative_likelihood_ratio=(1-sens)/spec)

def publication_arithmetic():
    cat={}
    for k,(a,b,ch) in S['table_1_categorical'].items():
        observed=[[a,N0-a],[b,N1-b]]
        z=chi2_contingency(observed,correction=False)
        lo,hi=interval(ch)
        cat[k]=dict(pearson=float(z.statistic),pearson_p=float(z.pvalue),expected_display_compatible=bool(lo<=z.statistic<=hi))
        if k=='smoking':
            w=chi2_contingency(observed,correction=True)
            l=chi2_contingency(observed,correction=False,lambda_='log-likelihood')
            cat[k].update(published_chi2=float(ch),yates=float(w.statistic),yates_p=float(w.pvalue),
                          likelihood_ratio=float(l.statistic),likelihood_ratio_p=float(l.pvalue),
                          linear_by_linear=float(z.statistic)*(N0+N1-1)/(N0+N1),
                          fisher_two_sided_p=float(fisher_exact(observed).pvalue))
    tests={}
    for k,v in S['table_1_2_t_rows'].items():
        tl,th=interval(v[4]); row={}
        for m in (True,False):
            stat=lambda q: float(ttest_ind_from_stats(q[0],q[1],N0,q[2],q[3],N1,equal_var=m).statistic)
            vals=[stat(ct) for ct in product(*(interval(x) for x in v[:4]))]
            row['pooled' if m else 'Welch']=dict(interval=[min(vals),max(vals)],rounding_ok=max(vals)>=tl and min(vals)<=th)
        tests[k]=row
    wald={}
    for k,v in S['table_3'].items():
        b,se=float(v['B']),float(v['SE']); z=b/se
        row=dict(exp_B=math.exp(b),wald=z*z,nominal_p=float(chi2.sf(z*z,1)))
        if v['CI'] is not None:
            row['wald_OR_CI_at_centers']=[math.exp(b+d*1.959964*se) for d in (-1,1)]
        wald[k]=row
    return dict(categorical=cat,t_tests=tests,table3_wald_at_printed_centers=wald,
                scales_in_opposite_numeric_direction=S['table_2_higher_in_converters'])

def main():
    print(json.dumps(dict(precision_and_calibration=param_bounds(),dosage_synthetic_contrast=dosage_control(),
       fig_1=operating(),publication_controls=publication_arithmetic()),ensure_ascii=False,indent=2,sort_keys=True))
if __name__=='__main__':main()
