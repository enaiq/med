#!/usr/bin/env python3
"""Reproduce published aggregates and distinguish numerical constraints from sensitivity analyses."""
from itertools import product
from math import sqrt, erfc, exp, log, floor, comb
from pathlib import Path
from statistics import NormalDist
import json
D=json.loads(Path(__file__).with_name('inputs.json').read_text())
Q=NormalDist().inv_cdf(.975)

def delta_sd(pre,post,r):
    return sqrt(pre*pre+post*post-2*r*pre*post)

def rho(pre,post,sd_change):
    return (pre*pre+post*post-sd_change*sd_change)/(2*pre*post)

def pool(s1,s0,n1,n0):
    return sqrt(((n1-1)*s1*s1+(n0-1)*s0*s0)/(n1+n0-2))

def smd(row):
    _,m1,s1,n1,m0,s0,n0= row[:7]
    n=n1+n0
    g=(1-3/(4*n-9))*(m1-m0)/pool(s1,s0,n1,n0)
    return [g,n/(n1*n0)+g*g/(2*n)]

def md(row):
    _,m1,s1,n1,m0,s0,n0= row[:7]
    return [m1-m0,s1*s1/n1+s0*s0/n0]

def dl(data):
    base=[1/v for g,v in data]
    fixed=sum(w*gv[0] for w,gv in zip(base,data))/sum(base)
    q=sum(w*(gv[0]-fixed)**2 for w,gv in zip(base,data))
    df=len(data)-1
    c=sum(base)-sum(w*w for w in base)/sum(base)
    tau=max(0.,(q-df)/c) if c else 0.
    w=[1/(v+tau) for g,v in data]
    b=sum(x*gv[0] for x,gv in zip(w,data))/sum(w)
    se=sqrt(1/sum(w)); z=b/se
    return dict(estimate=b,ci=[b-Q*se,b+Q*se],p=erfc(abs(z)/sqrt(2)),z=z,q=q,df=df,tau2=tau,
                i2=max(0.,100*(q-df)/q) if q else 0,weight_percent=[100*x/sum(w) for x in w],rows=len(data))

def valid_coeffs(e,s,t,d=.0005):
    erange=[e-d,e+d]; sd=[s-d,s+d]
    assert sd[0]>0
    ratios=[x/y for x,y in product(erange,sd)]
    return min(ratios)<=t+d and max(ratios)>=t-d

def audit_wald(records):
    ans={}
    for dataset,rs in records.items():
        qs=[]
        for name,e,s,t,p,lo,hi in rs:
            # If the published interval is a plain Wald CI on the coefficient scale,
            # its midpoint equals the coefficient and it contains the coefficient.
            contains=lo-.0005 <= e+.0005 and hi+.0005 >= e-.0005
            qs.append(dict(name=name,est_over_sem=e/s,t_printed=t,t_possible=valid_coeffs(e,s,t),
                           wald_center_possible=abs((lo+hi)/2-e)<=.00100000001,point_in_reported_interval_possible=contains,
                           rounded_p_below_normal_two_sided_min=(p+.0005<erfc((abs(t)+.0005)/sqrt(2)))))
        ans[dataset]={'rows':len(rs),'t_compatible':sum(c['t_possible'] for c in qs),
                      'wald_midpoint_compatible':sum(c['wald_center_possible'] for c in qs),
                      'point_outside_interval':sum(not c['point_in_reported_interval_possible'] for c in qs), 'detail':qs}
    return ans

orig=D['ma6_table3_full_scale_iq']
xu=D['xu_fig5_mci']
metrics={}
for label,r in [('same_as_control_and_hcy',.5),('no_correlation',0.),('r_0_8',.8),('r_1',1.),('r_minus_1',-1.)]:
    m1,s1,n1,e1,z1=orig[0]; m0,s0,n0,e0,z0=orig[1]
    cf=['Ma 2016 scenario',e1-m1,delta_sd(s1,z1,r),n1,e0-m0,delta_sd(s0,z0,r),n0]
    rows=[smd(x) if x[0]!='Ma 2016' else smd(cf) for x in xu]
    metrics[label]=dict(r=r,arm_sds=[cf[2],cf[5]],individual_smd=smd(cf)[0],low_dose=dl(rows[-3:]),whole_figure=dl(rows))
hc=[D['ma6_table2_tHcy'],D['xu_fig6_ma2016']]
assert [round(delta_sd(v[1],v[4],.5),2) for v in hc[0]]==[hc[1][2],hc[1][5]]
assert [round(x[3]-x[0],2) for x in hc[0]]==[hc[1][1],hc[1][4]]
fsd=[v[1] for v in orig]; end=[v[4] for v in orig]
xy=xu[-2]; assert xy[0]=='Ma 2016'
ink_rho=rho(fsd[0],end[0],xy[2])
f_candidates=[rho(x,y,z) for x,y,z in product([fsd[0]-.005,fsd[0]+.005],[end[0]-.005,end[0]+.005],[xy[2]-.005,xy[2]+.005])]
assert min(f_candidates)>1 and abs(fsd[0]-end[0])-.01>xy[2]+.005
all_xu=dl([smd(x) for x in xu]); low_xu=dl([smd(x) for x in xu[-3:]])
assert abs(low_xu['estimate']-1.10)<.01 and abs(all_xu['estimate']-.64)<.02
vc=D['xu_vci_fig7']; assert vc['printed_ci'][0]<0<vc['printed_ci'][1] and vc['abstract_ci'][1]<0

chang=D['chang_figures']
analyses={}
for k, rows in chang.items():
    use=md if k=='pufa_attention' else smd
    result=dl([use(z) for z in rows]); analyses[k]={'from_printed_inputs':result}
    if 'vit' in k:
        for drop in ['de Jager 2012','Perla 2021','Ma Li 2019']:
            filt=[z for z in rows if z[0]!=drop]
            if len(filt)!=len(rows):
                analyses[k]['omit_'+drop]=dl([smd(x) for x in filt])
        if k=='vit_attention':
            revers=[[z[0],-z[1],z[2],z[3],-z[4],z[5],z[6]] if z[0]=='Perla 2021' else z for z in rows]
            analyses[k]['omit_Ma_Li_2019_and_reverse_Trail_Making_A']=dl([smd(z) for z in revers if z[0]!='Ma Li 2019'])
    if k=='vit_memory':
        filt=[z for z in rows if z[0] not in ('Ma Li 2019','Perla 2021')]
        analyses[k]['omit_Ma_Li_2019_and_keep_one_VITACOG']=dl([smd(x) for x in filt])
    if k=='pufa_attention':
        analyses[k]['same_data_in_standardized_units']=dl([smd(z) for z in rows])
vmd=analyses['pufa_attention']['from_printed_inputs']['estimate']
vsmd=analyses['pufa_attention']['same_data_in_standardized_units']['estimate']
assert abs(vmd-2.98)<.02 and abs(vsmd-.702)<.006
assert abs(smd(chang['vit_memory'][1])[0]-9.18)<.006
info=D['vitacog_nominal']
shared=[sum(max(0,a+b-c) for a,b,c in zip(info['de_jager'],info['perla'],info[k])) for k in ('large_randomized_conservative','cognitive_report_randomized')]
assert shared==[148,153]
assert D['wang_2024_fsiq_abstract']['smd']>D['wang_2024_fsiq_abstract']['ci'][1]
h=D['vitATOPS_reference']
rr=(h['events'][0]/h['denoms'][0])/(h['events'][1]/h['denoms'][1])
a,b=h['events']; n,m=h['denoms']
se=sqrt(1/a-1/n+1/b-1/m)
vitatops_ci=[exp(log(rr)-Q*se),exp(log(rr)+Q*se)]
assert round(rr,2)==1.01


# x_i <= mean+sqrt(n-1)*populationSD follows by minimizing everyone else's squared deviation.
# The reported sample SD, if sample divisor n-1, is an upper bound on the population SD.
case={}
for arm,(mean,sd,n) in D['case2017_table1_hcy_mean_sd_n'].items():
    t=D['case2017_fig3_fig4_threshold_and_ors']['threshold']
    mu,ss=mean+.005,sd+.005
    max_x=mu+ss*sqrt(n-1)
    d=t-mu
    # One-sided variance bound (empirical Cantelli inequality) on proportions.
    max_count=floor(n*ss*ss/(ss*ss+d*d))
    case[arm]={'upper_bound_for_group_max_even_with_rounding':max_x,'max_count_strictly_above_100':max_count}
assert case['ad']['max_count_strictly_above_100']==case['control']['max_count_strictly_above_100']==0
assert case['mci']['max_count_strictly_above_100']==1
ma=D['ma12_completion_printed']; a,c=ma['dropout']; n,m=ma['assigned']; b=n-a;d=m-c;N=n+m
def chisq(cross):return N*cross**2/(n*m*(a+c)*(b+d))
chi=chisq(abs(a*d-b*c))
yates=chisq(max(0,abs(a*d-b*c)-N/2))
def hyper(k):return comb(n,k)*comb(m,a+c-k)/comb(N,a+c)
fisher=sum(hyper(k) for k in range(max(0,a+c-m),min(n,a+c)+1) if hyper(k)<=hyper(a)+1e-14)
assert round(chi,3)==ma['reported_chi2']
flow=D['ma_project_enrollment_versions']['12months']
flow_decreases=[a-b for a,b in zip(flow['6m_followup'],flow['12m_followup'])]
assert flow_decreases==[3,4]
print(json.dumps(dict(
 ma12_flow_and_text={'figure_randomized':flow['flow_randomized_and_itt'],'prose_randomized':flow['body_randomized'],'events_lost_between_6_12_m':flow_decreases,'listed_reasons_between_6_12_m':flow['interval_listed_reasons_count']},
 case2017_Hcy_extreme_frequency_and_value_bounds=case,
 ma12_dropout={'chi2':chi,'pearson_df1_p':erfc(sqrt(chi/2)),'yates_df1_p':erfc(sqrt(yates/2)),'fisher_two_sided_p':fisher},

 xu2024={'implied_rho_reported_Ma_FS_IQ':ink_rho,'implied_rho_print_round_minmax':[min(f_candidates),max(f_candidates)],
         'change_SD_lower_bound':abs(fsd[0]-end[0]),'change_SD_min_allowing_print_round':abs(fsd[0]-end[0])-.01,
         'control_implied_rho':rho(fsd[1],end[1],xy[5]),'Ma_FSIQ_hedges_g_from_printed_xu_inputs':smd(xy)[0],
         'replicate_Ma_tHcy_SD_at_r_0_5':[delta_sd(z[1],z[4],.5) for z in hc[0]],
         'fig5_all_printed':all_xu,'fig5_low_dose_printed':low_xu,'single_row_sensitivity':metrics,'vci_print':vc},
 chang2024=analyses,vitacog_nominal_overlap_lower_bounds=shared,
 ma_published_mixed_models=audit_wald(D['ma_mixed_models']),
 wang_2024_abstract_point_excess_over_ci_hi=D['wang_2024_fsiq_abstract']['smd']-D['wang_2024_fsiq_abstract']['ci'][1],
 vitatops_exact_counts_RR_with_log_wald_CI=[rr,*vitatops_ci]
 ),ensure_ascii=False,indent=2,sort_keys=True))
