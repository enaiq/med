#!/usr/bin/env python3
"""Offline recalculation from published PLEC aggregates; optional reader-held originals."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import ceil, comb, erfc, exp, log, sqrt
from pathlib import Path
import json


def r(x):
    return round(float(x),8)


# Hou, printed PDF page 4, Figure 1. The rows follow the native reading order.
MAIN={
 'PFS':[[201,123,89,69,49,35],[141,86,69,55,44,34],[418,254,165,109,73,47],[346,112,47,17,7,3]],
 'OS':[[201,165,130,112,85,71],[141,125,116,97,81,71],[418,351,270,204,154,117],[346,237,145,74,43,30]]}
SUB={
 'PFS':[
     [[145,85,62,48,33,22],[56,38,27,21,16,13]],
     [[37,22,17,15,11,10],[104,64,52,40,33,24]],
     [[213,141,102,68,50,34],[132,78,46,33,17,11],[73,35,17,8,6,2]],
     [[123,45,24,12,3,1],[223,67,23,5,4,2]]],
 'OS':[
     [[145,115,88,74,53,44],[56,50,42,38,32,27]],
     [[37,34,31,28,25,25],[104,91,85,69,56,46]],
     [[213,183,148,116,91,76],[132,112,83,65,49,35],[73,56,39,23,14,6]],
     [[123,93,63,35,23,15],[223,144,82,39,20,15]]]}

# Printed Table 3 columns: enrollment, PD patients, LR, LR+M, M, death, unknown.
FAIL_PARENTS=[
    [141,34,18,3,7,6,0],[142,37,17,2,11,7,0],
    [143,200,81,23,55,33,3],[144,253,77,42,77,50,7]]
FAIL_CHILDREN=[
    [[145,18,9,0,4,5,0],[56,16,9,3,3,1,0]],
    [[37,8,5,0,1,2,0],[104,29,12,2,10,5,0]],
    [[213,89,40,10,23,15,1],[132,76,26,9,24,15,2],[73,35,15,4,13,3,0]],
    [[123,84,33,15,18,15,3],[223,169,44,27,59,35,4]]]


def hou():
    nested={k:[list(map(sum,zip(*children))) for children in groups] for k,groups in SUB.items()}
    assert MAIN==nested
    n0=[row[0] for row in MAIN['PFS']]
    assert n0==[row[0] for row in MAIN['OS']]
    total=[201,141,518,346]
    caps=[list(map(sum,zip(*g))) for g in FAIL_CHILDREN]
    assert [v[0] for v in caps]==n0 and sum(n0)==1106
    assert all(m[1]==s[1] for m,s in zip(FAIL_PARENTS,caps))
    assert all(sum(z[2:])==z[1] for g in FAIL_CHILDREN for z in g)
    pd=[28,77,35,64,902]
    tested=sum(pd[:-1])
    pos=sum(pd[1:4])
    assert sum(pd)==1106 and tested==204 and pos==176
    return {'Figure1_page':4,'Figure1_aggregates':MAIN,'Figure1_substage_aggregates':SUB,
            'matched_parent_child_risk_cells':sum(len(t) for v in nested.values() for t in v),
            'Table1_major_stage_n':total,'Table1_stage_sum':sum(total),'article_reported_N':1106,
            'Table1_printed_III_pct':37.8,'Figure1_table3_III_pct':r(100*n0[2]/1106),
            'printed_III_n_share_of_N':r(100*total[2]/1106),
            'Table3_parent_rows':FAIL_PARENTS,'Table3_substage_rows':FAIL_CHILDREN,
            'Table3_aggregated_substage_rows':caps,'Table3_printed_enrollment_sum':sum(x[0] for x in FAIL_PARENTS),
            'Table3_parent_progression_over_parent_enrollment':[
                {'stage':k,'excess':z[1]-z[0],'printed_row_rate_pct':r(100*z[1]/z[0])}
                for k,z in zip(('I','II','III','IV'),FAIL_PARENTS) if z[1]>z[0]],
            'Table3_III_distant_only_printed_vs_sum':([FAIL_PARENTS[2][4],caps[2][4]]),
            'Table3_III_printed_partition_sum_vs_PD':[sum(FAIL_PARENTS[2][2:]),FAIL_PARENTS[2][1]],
            'PDL1_table_counts_neg_three_positive_bins_unknown':pd,'PDL1_printed_fraction':[pos,tested],
            'PDL1_resolved_pct':r(100*pos/tested),'PDL1_printed_pct':71.6,
            'IA_5Y_OS_highlight_and_Table2':[95.1,95.7],'IVB_5Y_OS_highlight_and_Table2':[34.1,34.1],
            'central_conditional_exact_pct':r(100*169/269),'known_position_n':269,'no_position_record_n':837}


JTD_AXIS={'OS':{0:120.335701,20:284.372381,60:625.072389},
          'DFS':{0:997.894817,20:1163.703170,60:1502.653122}}
JTD_DROP={'OS':[620.5,704.0],'DFS':[1455.5,1497.5,1580.5]}


def jtd():
    out={}
    for kind,xx in JTD_DROP.items():
        ax=JTD_AXIS[kind]
        out[kind]=[{'native_x':x,'months_0_to_60':r(60*(x-ax[0])/(ax[60]-ax[0])),
                    'months_20_to_60':r(20+40*(x-ax[20])/(ax[60]-ax[20]))} for x in xx]
    assert all(v['months_20_to_60']>49 and v['months_0_to_60']>49 for a in out.values() for v in a)
    return {'followed_n':40,'missing_followup_n':3,'followup_months_range_and_median':[4,49,30.5],
            'caption_5_year_months':60,'caption_5_year_OS_DFS_pct':[74,47],
            'median_followup_and_last_observation_are_distinct':True,
            'Figure1_native_chart_shape':[1628,487],'Figure1_page':3,'Figure1_native_x_axis_tick_centers':JTD_AXIS,
            'Figure1_visible_drops_after_reported_maximum_followup':out,
            'female_results_n_total':[23,43],'female_discussion_fraction_and_pct':[23,42,53.49]}


def two_by_two(a,b,c,d):
    n=a+b+c+d
    chi=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    row,col=a+b,a+c
    def weight(k):
        return comb(col,k)*comb(n-col,row-k)
    w0=weight(a)
    p=sum(weight(k) for k in range(max(0,row+col-n),min(row,col)+1) if weight(k)<=w0)/comb(n,row)
    return {'Pearson_chi2':r(chi),'Pearson_p':r(erfc(sqrt(chi/2))),'Fisher_two_sided_p':r(p)}


def xie():
    info={'Nonsmoking':[99,83,26],'Smoking':[330,204,116],
          'Radical_resection_yes':[330,215,111],'Radical_resection_no':[99,72,31],
          'Visceral_pleural_yes':[195,139,65],'Visceral_pleural_no':[234,148,77],
          'Regional_nodes_yes':[266,170,87],'Regional_nodes_no':[163,117,55]}
    control=[[68,53,19],[191,135,52],[93,49,44],[77,50,27]]
    assert [z[0]-sum(z[1:]) for z in control]==[-4,4,0,0]
    assert [sum(z) for z in zip(*control)]==[429,287,142]
    pairs={k:{'printed':v[0],'initial':v[1],'confirmatory':v[2],
              'implied_total_from_subgroups':sum(v[1:]),'delta_from_printed':sum(v[1:])-v[0]}
           for k,v in info.items()}
    return {'Table1_cohort_counts':[429,287,142],'Table1_stage_rows_combined_initial_confirmatory':control,
            'Table1_combined_and_summed_subgroups':pairs,
            'Nonsmoking_combined_printed_pct':23.1,'Nonsmoking_sum_from_subgroups_pct':r(100*(83+26)/429),
            'Nonsmoking_subgroup_difference_printed_p':.02,'Nonsmoking_subgroup_tests':two_by_two(83,204,26,116),
            'Hou_citation_scope_number':429}


def jiang():
    n,le34,gt34=159,27,132
    assert le34+gt34==n
    median_index=(n+1)//2
    return {'cohort_n':n,'comparison_text_count_in_Hou':139,
            'Table1_centrals_n_and_pct':[42,26.4],'central_pct_n159':r(100*42/n),
            'central_pct_n139':r(100*42/139),
            'counts_rounding_to26_4_at_fixed_n139':[i for i in range(140) if round(100*i/139,1)==26.4],
            'P63_tested_n':139,'Table1_examined_node_median_printed':22,
            'examined_node_counts_le34_and_gt34':[le34,gt34],
            'median_order_index':median_index,'minimum_median_from_counts_if_integer_same_patients':35,
            'at_least_reclassified_to_le34_for_compatible_median':median_index-le34,
            'bilobectomy_printed_n_pct':[10,16.3],'bilobectomy_share_of_159_pct':r(100*10/n)}


def chen():
    d=4+5
    se_min=2/sqrt(d)
    def one(hr,l,u,p,l_delta):
        se=log(u/l)/(2*1.959963984540054)
        se_max=log((u+.005)/(l-l_delta))/(2*1.959963984540054)
        return {'HR':hr,'bounds':[l,u],'printed_p':p,'center_for_symmetric_log_Wald':r(sqrt(l*u)),
                'log_Wald_SE_from_endpoints':r(se),'largest_SE_from_display_rounding':r(se_max),
                'minimum_binary_event_count_if_unweighted_model_based_95pct_logWald':ceil(4/se**2),
                'minimum_events_using_maximum_SE_allowed_by_rounding':ceil(4/se_max**2),
                'p_from_reported_HR_and_log_interval_width':r(erfc(abs(log(hr))/se/sqrt(2))),
                'minimum_Wald_p_with_at_most_nine_events_and_reported_HR':
                    r(erfc(abs(log(hr))/se_min/sqrt(2)))}
    return {'total_patients':103,'rich_poor_cases':[75,28],'rich_poor_deaths':[4,5],
            'TIL_binary_bound_not_applicable_if_continuous_units':True,
            'Cox_binary_covariate_upper_observed_information_if_nine_events':r(d/4),
            'Cox_minimum_logHR_SE_for_binary_01_if_nine_events':r(se_min),
            'Table3_stage_III_IV_vs_I_II':one(1.62,.50,2.48,.002,.05),
            'abstract_early_TIL_reporting_conditional_on_binary_01':one(.42,.23,.78,.002,.005),
            'Table1_stage_counts_PPLEC_and_comparator':[[89,14],[60,26]],
            'Table1_printed_stage_p':.043,'Table1_stage_tests':two_by_two(89,14,60,26)}


def optional_verify(o):
    if not o.original and not o.validate_figures:
        return
    meta=json.loads(Path(__file__).with_name('sources.json').read_text(encoding='utf-8'))
    roles={p['role']:p['sha256'] for p in meta['publications'] if p.get('sha256')}
    files={}
    for role,file in o.original:
        p=Path(file)
        if role not in roles or role in files or not p.is_file():
            raise ValueError('supply one existing local file per recognized role')
        h=sha256()
        with p.open('rb') as q:
            for b in iter(lambda:q.read(65536),b''): h.update(b)
        if h.hexdigest()!=roles[role]: raise ValueError('local original fingerprint differs: '+role)
        files[role]=p
    if not o.validate_figures: return
    import fitz
    if 'hou-publication' in files:
        ticks=[]
        with fitz.open(files['hou-publication']) as d:
            s=d[3].get_text().splitlines()
        st={'I','II','III','IV','IA','IB','IIA','IIB','IIIA','IIIB','IIIC','IVA','IVB'}
        for i,k in enumerate(s):
            if k in st and len(s[i+1:i+7])==6 and all(z.isdecimal() for z in s[i+1:i+7]):
                ticks.append(list(map(int,s[i+1:i+7])))
        expected=MAIN['PFS']+MAIN['OS']
        for i in range(4):
            for k in ('PFS','OS'): expected+=SUB[k][i]
        assert ticks==expected
    if 'jtd-publication' in files:
        with fitz.open(files['jtd-publication']) as d:
            pg=d[2]
            match=[x for x in pg.get_images() if x[2:4]==(1628,487)]
            assert len(match)==1
            box=pg.get_image_rects(match[0][0])[0]
            w=fitz.Pixmap(d,match[0][0])
            if w.n!=3: w=fitz.Pixmap(fitz.csRGB,w)
            vec=pg.get_text('words')
        for t in (0,20,60):
            centers=sorted(((a+c)/2-box.x0)*1628/box.width for a,b,c,*z in vec
                           if 623<b<625 and z[1]==str(t))
            assert len(centers)==2 and all(abs(a-JTD_AXIS[k][t])<.001 for a,k in zip(centers,('OS','DFS')))
        b=w.samples
        for xs in JTD_DROP.values():
            for x in xs:
                counts=[sum(sum(b[y*w.stride+3*i:y*w.stride+3*i+3])<450 for y in range(26,415))
                        for i in range(int(x)-1,int(x)+3)]
                assert max(counts)>=18,'expected sustained vertical segment in the original'
    if not {'hou-publication','jtd-publication'} & files.keys(): raise ValueError('figure check requires a relevant local source')


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--original',nargs=2,metavar=('ROLE','LOCAL_PATH'),action='append',default=[])
    p.add_argument('--validate-figures',action='store_true')
    o=p.parse_args()
    try: optional_verify(o)
    except (OSError,ValueError,ImportError) as e:p.error(str(e))
    out={'Hou_multicenter':hou(),'Jiang_JTD_2016':jtd(),'Jiang_SYSUCC_2021':jiang(),'Xie_JTO':xie(),'Chen_Shanghai':chen()}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=='__main__':main()
