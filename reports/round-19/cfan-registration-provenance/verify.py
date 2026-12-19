"""Repeat the public aggregate audit; no patient data and no external dependencies."""
from pathlib import Path
import csv
import json
from math import sqrt, log
from decimal import Decimal, ROUND_HALF_UP
from statistics import mean,stdev

here=Path(__file__).resolve().parent
x=json.loads((here/'inputs.json').read_text())
def readcsv(n):
    with (here/n).open(encoding='utf-8',newline='') as f: return list(csv.DictReader(f))
def halfunit(s): return Decimal(".5")*Decimal(10)**(-max(0,-Decimal(s).as_tuple().exponent))
def r(p,adj=9):return round(float(p),adj)
def pct(a,b,d=2):
    return str((Decimal(a)*100/Decimal(b)).quantize(Decimal(10)**(-d),rounding=ROUND_HALF_UP))
def rounded_sum_candidates(target,n):
    m=Decimal(target); h=halfunit(target)
    low=(m-h)*n
    high=(m+h)*n
    return {"lower_closed":r(low),"upper_open":r(high),"ints":[a for a in range(int(low),int(high)+1) if low<=a<high]}
def rounded_pct_candidates(ps,n):
    d=max(0,-Decimal(ps).as_tuple().exponent)
    return [a for a in range(n+1) if pct(a,n,d)==ps]

proto=x['cfan_2020_registry_protocol']; pub=x['cfan_2020_publication']
pcts=pub['reported_pct']
assert pcts==proto['reported_pct']
b0,b1=[{s:rounded_pct_candidates(s,n) for s in pcts} for n in (pub['families'],proto['families'])]
assert list(b0.values())==[[53],[15],[336]]
assert all(not v for v in b1.values())
assert not rounded_pct_candidates(x['china_report_2023']['missense_pct'],pub['families'])
r0=readcsv('family_table2.csv')
assert [int(q['source_row']) for q in r0]==list(range(1,54))
r1=x['cfan_table_3']
agekey='reported_family_mean_onset_age'
fam={}
for g in ('all','PSEN1','APP','PSEN2'):
    z=[q for q in r0 if g=='all' or q['gene_category']==g]
    n=len(z); a=[Decimal(q[agekey]) for q in z]; h=sum(halfunit(q[agekey]) for q in z)/n
    aa=sum(a)/n
    gr={k:[int(v[k]) for v in z] for k in ('affected_generations','affected_members')}
    fam[g]={'n':n,'each_row_genotype_class_distinct':len({v['within_paper_variant_class'] for v in z}),'distinct_flagged_first_by_cfan':len({v['within_paper_variant_class'] for v in z if v['first_as_marked_in_cfan']=='1'}),'age_mean_mean':r(aa),'age_mean_sample_SD':r(stdev(a)),'age_mean_interval_rounding_only':[r(aa-h),r(aa+h)]}
    for k,arr in gr.items(): fam[g][k]={'total':sum(arr),'mean':r(mean(arr)),'sample_SD':r(stdev(arr))}
assert fam['all']['each_row_genotype_class_distinct']==40 and fam['all']['distinct_flagged_first_by_cfan']==11
assert fam['all']['affected_members']['total']==336 and fam['all']['affected_generations']['total']==133
mi={'affected_members':rounded_sum_candidates(r1['mean_affected_members'][0],53),'affected_generations':rounded_sum_candidates(r1['mean_affected_generations'][0],53)}
assert not any(v['ints'] for v in mi.values())
cf=x['cfan_figure_1']
af=[s[0]+s[1] for s in cf['examined_AD_MCI_normal']]
assert sum(af)==cf['examined_affected'] and sum(map(sum,cf['examined_AD_MCI_normal']))==cf['examined_total']
assert cf['enrolled_affected']-cf['deceased']-cf['not_examined']==cf['examined_affected']
assert cf['enrolled_normal']+cf['enrolled_affected']==cf['enrolled_all']
assert sum(cf['examined_AD_MCI_normal'][i][2] for i in range(3))==cf['enrolled_normal']
copies=r1['genotyped_e4_dose_0_1_2']
tabgen=[sum(a) for a in copies]
t1=x['cfan_table_1']
assert sum(t1['affected_with_genotype'])+t1['affected_missing_genotype']==cf['examined_affected']
eps={g:{'person_carrier_pct':pct(c[1]+c[2],sum(c)),'allele_freq_pct':pct(c[1]+2*c[2],2*sum(c))}
     for g,c in zip(r1['groups'],copies)}
families_count_weighted=sum(Decimal(a)*b for a,b in zip(r1['mean_family_onset_age'],pub['group_families']))/pub['families']
r0_count_weighted=sum(Decimal(a)*b for a,b in zip(r1['mean_affected_members'],pub['group_families']))/pub['families']

reg=readcsv('apoe_table3.csv'); a2=readcsv('apoe_table2.csv')
ag={w['group']:{i:int(j) for i,j in w.items() if i!='group'} for w in a2}
assert sum(p['n'] for p in ag.values())==15119
female={}
epi2={}
s_labels=x['apoe_followup_notes']
for j,(k,v) in enumerate(ag.items()):
    assert sum(v[l] for l in ('g22','g23','g24','g33','g34','g44'))==v['n']
    c=v['g24']+v['g34']+v['g44']
    al=c+v['g44']
    assert c==v['apoe4_carriers'] and al==v['apoe4_alleles']
    epi2[k]={'n':v['n'],'person_carrier_count':c,'person_carrier_pct':pct(c,v['n']),
             'allele_total':2*v['n'],'allele_count':al,'allele_freq_pct':pct(al,2*v['n'])}
    assert epi2[k]['person_carrier_pct']==x['china_report_2023']['four_reported_apoe_pct'][j]
    f,s=s_labels['sex_female'][j],s_labels['sex_pct_printed'][j]
    female[k]={'n':v['n'],'female_count':f,'pct_from_published_group_n':pct(f,v['n']),'source_pct':s,
               'rounding_compatible_denominators_within_group': [m for m in range(f,v['n']+1) if pct(f,m)==s]}
assert pct(148,333)=='44.44'
assert not female['FAD_unknown']['rounding_compatible_denominators_within_group']

zv=1.959963984540054
bycmp={'2/2': (('g22',),('g33',)), '2/3':(('g23',),('g33',)), '2/4':(('g24',),('g33',)), '3/4':(('g34',),('g33',)),
       '4/4':(('g44',),('g33',)), '4(+)':(('g24','g34','g44'),('g22','g23','g33')), '2(+)':(('g22','g23','g24'),('g33','g34','g44')),
       'One 4':(('g24','g34'),('g22','g23','g33')), 'Two 4':(('g44',),('g22','g23','g33'))}
contra, lowerbounds, ari=[],[],[]
for m in reg:
    g=m['group']; t=m['contrast']
    o,L,U = [Decimal(m[k]) for k in ('odds_ratio','lower_95','upper_95')]
    p=Decimal(m['p'])
    label=[g,t]
    if 2*o==L+U: ari.append(label)
    if not L<=1<=U and m['p_operator']=='=' and p>=Decimal('.05'): contra.append([g,t,str(o),str(L),str(U),str(p)])
    z=bycmp[t]
    cells=[sum(v[i] for i in zz) for v in (ag[g],ag['NC']) for zz in z]
    bound=sqrt(sum(1/i for i in cells))
    logse=log(float(U/L))/(2*zv)
    logse_hi=log(float((U+halfunit(m['upper_95']))/(L-halfunit(m['lower_95']))))/(2*zv)
    if logse_hi<bound:
        lowerbounds.append({'group':g,'model_contrast':t,'case_x_case_ref_control_x_control_ref':cells,
                            'upper_of_log_wald_implied_SE_allowing_rounding':r(logse_hi,8),
                            'nominal_log_wald_implied_SE':r(logse,8),'min_possible_model_SE_if_usual_logistic':r(bound,8)})
assert len(reg)==len(ari)==25 and len(contra)==2
out={'reconstructed_counts_for_three_pct_at_n404':b0,'same_three_pct_counts_at_n514':b1,
     'china_report_13_2_candidates_at_404':rounded_pct_candidates('13.2',404),
     'china_report_correct_one_decimal_for_53_404':pct(53,404,1),
     'table2_family_row_summary':fam,'table3_missense_integer_mean_feasibility':mi,
     'overall_table_1_member_mean_integer_total_bounds':rounded_sum_candidates(t1['affected_members_mean'],pub['families']),
     'affected_participant_cohort_mean_if_all_1330_counted_in_404':r(1330/404),
     'table3_all_family_weighted_if_common_scope':{'affected_members_mean':r(r0_count_weighted),'onset_age_years':r(families_count_weighted)},
     'figure1_examined_affected_by_family_group':af,'table3_cfan_apoe_denoms':tabgen,'table3_cfAN_apoe_e4':eps,
     'minimum_genotyped_nonpatient_members_if_table3_subset_of_figure1':[max(0,i-j) for i,j in zip(tabgen,af)],
     'table3_early_onset_totals':[sum(a[0] for a in r1['early_onset']),sum(a[1] for a in r1['early_onset'])],
     'apoe_followup_frequency_vs_carriage':epi2,'apoe_sex_denominators':female,'apoe_table3_arithmetic_symmetric_ci_count':len(ari),
     'apoe_table3_CI_excludes_1_while_reported_p_at_least_05':contra,
     'apoe_table3_conditional_logistic_log_Wald_halfwidth_evidence':lowerbounds}
print(json.dumps(out,ensure_ascii=False,indent=2))
