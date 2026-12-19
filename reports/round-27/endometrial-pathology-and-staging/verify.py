#!/usr/bin/env python3
"""Endometrial carcinoma publication audit. Only public aggregate tables and printed figures."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import date
from hashlib import sha256
from itertools import product
from io import BytesIO, StringIO
import json
from math import exp,log,sqrt,comb,prod
from pathlib import Path
import re
import subprocess
import fitz
from lxml import etree as E
import numpy as np
from PIL import Image
from scipy.stats import chi2,chi2_contingency,fisher_exact,norm

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'sources.json').read_text())


def get(k,d,refresh):
    p=d/k;q=S['files'][k]
    def valid(b):
        if q.get('dynamic_xml'): return all(x.encode() in b for x in q['markers'])
        return sha256(b).hexdigest()==q['sha256']
    if refresh or not p.exists():
        pending=p.with_suffix(p.suffix+'.part')
        for u in [q['url'],*q.get('alt_urls',[])]:
            cmd=['curl','-fLsS','--compressed','--retry','1','--retry-delay','1','--max-time','55','-A',S['user_agent'],'-o',str(pending),u]
            rp=subprocess.run(cmd,capture_output=True)
            if not rp.returncode and valid(pending.read_bytes()):
                pending.replace(p);break
        else: raise RuntimeError('Cannot verify source '+k)
        if pending.exists():pending.unlink()
    b=p.read_bytes()
    assert valid(b),k
    return b


def text(e):return ' '.join(' '.join(e.itertext()).split())
def tree(b):return E.fromstring(b)
def im(b):return np.array(Image.open(BytesIO(b)).convert('RGB'),dtype='int16')
def tabs(t):
    return [[[text(c) for c in row.xpath('./th|./td')] for row in tab.xpath('./table//tr')] for tab in t.xpath('.//table-wrap')]


def cell_tests(T):
    a=chi2_contingency(T,correction=False); b=chi2_contingency(T,correction=True)
    row={'pearson_statistic':float(a.statistic),'pearson_p':float(a.pvalue),'min_expected':float(a.expected_freq.min())}
    if len(T)==len(T[0])==2: row.update(yates_statistic=float(b.statistic),yates_p=float(b.pvalue),fisher_two_sided_p=float(fisher_exact(T).pvalue))
    return row


def rgb_stripe(a,x,y0,y1,palette):
    src=np.median(a[y0:y1,x-2:x+3,:],axis=1)
    cnt={}
    for name,p in palette.items():cnt[name]=int(np.count_nonzero(np.linalg.norm(src-np.array(p),axis=1)<=28))
    return cnt


def pixels_fig3(b):
    a=im(b);assert a.shape==(2215,3780,3)
    A_pal={'negative':(15,53,222),'positive':(144,2,40)}
    B_pal={'missense':(6,73,90),'synonymous':(255,57,12),'wild_type':(71,97,114),'other':(85,40,255)}
    D_pal={'with_node':(118,1,19),'without_node':(8,31,223)}
    coords={'A_WT':(445,60,920),'A_MT':(844,60,920),'B_positive':(2290,110,920),'B_negative':(2660,110,920),'D_positive':(2350,1195,2030),'D_negative':(2730,1195,2030)}
    raw={k:rgb_stripe(a,*c,{'A':A_pal,'B':B_pal,'D':D_pal}[k[0]]) for k,c in coords.items()}
    A={k:{n:round(v*12/sum(raw[k].values())) for n,v in raw[k].items()} for k in ('A_WT','A_MT')}
    # Fig 3B has baseline source y≈903 and tick 15 y≈34, step ≈58px per case.
    B={k:{n:round(v/58) for n,v in raw[k].items()} for k in ('B_positive','B_negative')}
    D={k:{n:round(v*N/sum(raw[k].values())) for n,v in raw[k].items()} for k,N in [('D_positive',13),('D_negative',11)]}
    assert A=={'A_WT':{'negative':9,'positive':3},'A_MT':{'negative':2,'positive':10}}
    assert B=={'B_positive':{'missense':7,'synonymous':2,'wild_type':3,'other':1},'B_negative':{'missense':5,'synonymous':1,'wild_type':5,'other':0}}
    assert D=={'D_positive':{'with_node':6,'without_node':7},'D_negative':{'with_node':1,'without_node':10}},D
    mA=[list(reversed(list(A[k].values()))) for k in ('A_MT','A_WT')]
    # Outcome columns positive, negative; exposure groups mutated-listed, wild-type.
    mB=[[sum(v for k,v in B[q].items() if k!='wild_type') for q in ('B_positive','B_negative')],[B[q]['wild_type'] for q in ('B_positive','B_negative')]]
    mD=[list(D[q].values()) for q in ('D_positive','D_negative')]
    mDprint=[[7,6],[1,10]]
    ds=[i for i in range(14) if round(cell_tests([[i,13-i],[1,10]])['fisher_two_sided_p'],3)==.078]
    return {'source_width_height':[3780,2215],'rgb_stripe_x_y0_y1':coords,'raw_segment_pixel_counts':raw,'panels':{**A,**B,**D},
            'A_and_B_same_24_alternative_matrices':{'figure3A':mA,'figure3B':mB},'A_tests':cell_tests(mA),'B_tests':cell_tests(mB),
            'D_printed_labels_matrix':mDprint,'D_printed_labels_tests':cell_tests(mDprint),
            'D_bar_height_matrix':mD,'D_bar_height_tests':cell_tests(mD),
            'D_pixel_with_node_fraction':{k:raw[k]['with_node']/sum(raw[k].values()) for k in ('D_positive','D_negative')},'given_D_negative_group_1_of_11_fisher_candidates_matching_printed_0_078':ds,
            'given_D_negative_group_and_6_in_positive_fisher_p':cell_tests([[6,7],[1,10]])['fisher_two_sided_p']}


def odds(a,n,b,m):
    if min(a,n-a,b,m-b)<=0:return None
    o=a*(m-b)/((n-a)*b)
    s=sqrt(sum(1/q for q in (a,n-a,b,m-b)))
    z=float(norm.ppf(.975)); return {'or':o,'wald_lo':exp(log(o)-z*s),'wald_hi':exp(log(o)+z*s),'wald_p':float(2*norm.sf(abs(log(o))/s))}


def inverse(cap,events,targets):
    scored=[]
    for tup in product(*(range(1,min(n,events+1)) for n in cap[:-1])):
        c=list(tup)+[events-sum(tup)]
        mets=[odds(a,n,c[0],cap[0]) for a,n in zip(c[1:],cap[1:])]
        if not all(x is not None for x in mets):continue
        if all(round(x['or'],2)==v for x,v in zip(mets,targets)):
            scored.append({'node_events':c,'alternatives_vs_first':mets})
    return scored


def hua(b):
    T=tree(b);tb,mo=tabs(T)
    def at(tab,label,x=1,y=1):return next(row for row in tab if row and row[0]==label)[x:y+1]
    def number(t):return int(re.match(r'\d+',t)[0]);
    stages=['Ⅰ','Ⅱ','Ⅲ']; mclasses=['POLE mut','MSI-H','CN-L','CN-H']; cap=[number(at(tb,q)[0]) for q in stages]
    nodes=next(i for i,r in enumerate(tb) if r[0]=='Lymph node metastasis/case (%)')
    n=number(tb[nodes+2][1]); mut_n=number(tb[nodes+2][3]); wt_n=number(tb[nodes+2][2]);assert (n,mut_n,wt_n)==(13,10,3)
    nc=[number(at(tb,q)[0]) for q in mclasses];
    def effects(rows):
        ans=[]
        for r in rows:
            v=next(row for row in mo if row and row[0]==r);i=v[1];t=re.match(r'([\d.]+)\s*\(([\d.]+)-([\d.]+)\)',i)
            ans.append({'print_raw':i,'numeric_or':float(t[1].replace('..','.')),'lo':float(t[2]),'hi':float(t[3]),'p':float(v[2])})
        return ans
    s=effects(stages[1:]);m=effects(mclasses[1:]); ss=inverse(cap,n,[r['numeric_or'] for r in s]);mm=inverse(nc,n,[r['numeric_or'] for r in m]);
    assert len(ss)==len(mm)==1 and ss[0]['node_events']==[6,2,5] and mm[0]['node_events']==[1,3,5,4]
    for vals,printing,strict in [(ss,s,True),(mm,m,False)]:
        for f,o in zip(vals[0]['alternatives_vs_first'],printing):
            assert round(f['wald_p'],3)==o['p'], (f,o)
            for a,b in [('wald_lo','lo'),('wald_hi','hi')]:
                assert (round(f[a],2)==o[b] if strict else abs(f[a]-o[b])<.011),(f,o,a,b)
    txt=text(T);assert '2023 International Federation of Gynecology and Obstetrics' in txt
    assert '盆腔淋巴结转移（9/10）' in txt and '盆腔伴腹主动脉旁淋巴结转移' in txt
    assert '仅有3例发生了淋巴结转移，且均为盆腔淋巴结转移' in txt
    main=[[10,37],[3,47]];roc=.5*(10/13+47/84);
    return {'stage_FIGO_2023_row_totals_I_II_III':cap,'reported_node_count':n,'printed_stage_intervals':s,'stage_joint_candidates':ss,
            'Molecular_class_counts_POLE_MSI_CNL_CNH':nc,'printed_molecular_intervals':m,'molecular_joint_candidates':mm,
            'mutation_by_nodal_status':main,'mutation_association':cell_tests(main),'binary_marker_AUC':roc}


def pdfchecks(A,B):
    d={}
    for k,b in [('publisher',A),('NLM',B)]:
        t=fitz.open(stream=b,filetype='pdf');p=[' '.join(z.get_text().split()) for z in t]
        assert len(t)==8 and '2023 International Federation of Gynecology and Obstetrics' in p[3]
        assert '3..97 (1.05-15.01)' in p[4] and '2.30 (0.40-13.17)' in p[4]
        assert 'PIK3CA-WT: n = 12' in p[5] and '0.078' in p[5]
        vec={}
        words=t[5].get_text('words')
        B_words=[]
        for a0,a1 in [(350,371),(390,410)]:
            B_words.append([int(w[4]) for w in sorted(words,key=lambda w:w[1]) if a0<w[0]<a1 and 349<w[1]<440 and w[4].isdigit()])
        assert B_words==[[1,3,2,7],[5,1,5]],(k,B_words)
        for name, xlo,xhi,ylo,yhi,denom in [('A_wild',117,123,340,445,12),('A_mut',165,172,340,445,12),('D_ihc_pos',345,352,478,580,13),('D_ihc_neg',393,401,478,580,11)]:
            bands={}
            for path in t[5].get_drawings():
                ff=path.get('fill');rr=path['rect']
                if (not ff) or not(xlo<rr.x0<xhi and ylo<rr.y0<rr.y1<yhi and 28<rr.width<33 and rr.height>5):continue
                cc='red' if ff[0]>ff[2] else 'blue'
                bands[cc]=list(map(float,rr))
            assert set(bands)=={'red','blue'},(k,name,bands)
            rH=bands['red'][3]-bands['red'][1];bH=bands['blue'][3]-bands['blue'][1]
            frac=rH/(rH+bH)
            label={}
            for cc,(x0,y0,x1,y1) in bands.items():
                n=[w for w in words if x0<(w[0]+w[2])/2<x1 and y0<(w[1]+w[3])/2<y1 and re.fullmatch(r'\d+\.\d',w[4])]
                assert len(n)==1,(k,name,cc,n)
                label[cc]=float(n[0][4])
            vec[name]={'PDF_x0_y0_x1_y1':{c:[round(v,5) for v in bb] for c,bb in bands.items()},
                'PDF_percentage_words_in_fills':label,'red_case_count_from_label':round(denom*label['red']/100),
                'red_fraction_from_visible_fills':round(frac,7),'red_case_count':round(denom*frac)}
        assert [v['red_case_count'] for v in vec.values()]==[3,10,6,1]
        assert [v['red_case_count_from_label'] for v in vec.values()]==[3,10,7,1]
        d[k]={'pages':len(t),'table_1_page':4,'table_2_page':5,'figure_3_page':6,'B_visible_printed_cases_top_to_bottom':B_words,'vector_bar_check':vec}
    return d


def survival_fig(b):
    p=im(b);assert p.shape==(688,1945,3); boxes=[(1108,1162),(1245,1333),(1407,1481),(1561,1632),(1713,1784),(1865,1945)]
    ticks=[]
    for lo,hi in boxes:
        cc=np.where(np.all(p[608:635,lo:hi]<100,axis=2).any(axis=0))[0]+lo
        ticks.append((float(cc.min())+float(cc.max()))/2)
    t=np.arange(0,61,12); slope,intercept=np.polyfit(t,ticks,1)
    a=p[26:41,1829:1880,:]; bs=(a[:,:,2]>a[:,:,0]+20)&(a[:,:,0]<195)
    xx=int(np.argmax(bs.sum(axis=0))+1829); assert xx in (1849,1850,1851)
    return {'image_width_height':[1945,688],'tick_label_centers':ticks,'tick_values_months':t.tolist(),
            'panel_B_censor_stroke_x':xx,'tick_fit_px_per_month':round(float(slope),5),
            'panel_B_censor_months_approx':round(float((xx-intercept)/slope),3)}


def endpoints(xml,figure):
    t=tree(xml);full=text(t)
    assert 'between June 2018 and June 2022' in full and 'December 31, 2022' in full and '70.7 months' in full
    en= date(2022,12,31); st=date(2018,6,1); days=(en-st).days;
    return {'eligible_first_possible_surgery':st.isoformat(),'reported_last_follow_up':en.isoformat(),'upper_days':days,
            'upper_months_36525_12':days/(365.25/12),'reported_max_months':70.7,
            'excess_months_on_average_month_scale':70.7-days/(365.25/12),
            'full_figure2_visual_cross_check':survival_fig(figure)}


def csvgo(b,t):
    G=list(csv.DictReader(StringIO(b.decode('utf-8-sig'))));GO=list(csv.DictReader(StringIO(t.decode('utf-8-sig')),delimiter='\t'));
    assert len(G)==903 and all(float(r['P.Value'])<.05 for r in G)
    genes=sorted({r['genename'] for r in G if float(r['adj.P.Val'])<.05})
    x=G[0]; total=float(x['adj.P.Val'])/float(x['P.Value']); p=Counter(r['ONTOLOGY'] for r in GO if float(r['p.adjust'])<.05)
    return {'gene_rows':len(G),'nominal_p_lt_0_05':len(G),'adjusted_p_lt_0_05':len(genes),'genes_adjusted_p_lt_0_05':genes,
            'total_tests_implied_by_top_rank_p_and_adjusted_p_ratio_if_BH':int(round(total)),
            'export_column_logFC_min_max':[min(float(x['logFC']) for x in G),max(float(x['logFC']) for x in G)],
            'GO_term_count_adjusted_p_lt_0_05_by_ontology':dict(p)}


def pubcontrols(B):
    T=tree(B);ss={p.findtext('MedlineCitation/PMID'):text(p) for p in T.xpath('./PubmedArticle')};assert set(ss)=={'34823319','37849254','37849256','39187409'}
    for i,marks in {'34823319':['Sixty-six EC patients','December 2018 to March 2021'],
            '37849254':['295','12.524','8.0%','10.3%','25.5%','2016','2022'],
            '37849256':['200/212','214','94.3%'],
            '39187409':['15/46','12/43','26/154','7.79','0.044','5/26','7/128','12/54','13/203']}.items():
        assert all(m in ss[i] for m in marks),(i,[m for m in marks if m not in ss[i]])
    return {'Nodal_analysis_2023_published_percentage_integer_controls':{'class_N':[15,50,175,55],'events':[0,4,18,14],
             'recalculation':cell_tests([[0,4,18,14],[15,46,157,41]])},
            'LVSI_2024_overall_relapse':cell_tests([[12,42],[13,190]]),'LVSI_2024_CNL_relapse':cell_tests([[5,21],[7,121]]),
            'LVSI_2024_subtypes_Pearson':cell_tests([[1,12,26,15],[13,31,128,31]]),
            'if_reported_7_79_is_ordinary_chisquare_df3_p':float(chi2.sf(7.79,3)),
            'MMR_IHC_MSI_NGS_agreement_distinct_third_hospital':200/212}


def main():
    q=ArgumentParser();q.add_argument('--cache',type=Path,default=HERE/'download-cache');q.add_argument('--out',type=Path,default=HERE/'reproduced.json');q.add_argument('--refresh',action='store_true');a=q.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
    keys=list(S['files']);
    with ThreadPoolExecutor(max_workers=8) as e: b=dict(zip(keys,e.map(lambda x:get(x,a.cache,a.refresh),keys)))
    f=tree(b['figo.xml']);t1=text(f.xpath('.//table-wrap')[0]);whole=text(f);assert 'IIIC1' in t1 and 'pelvic' in t1 and 'paraaortic' in t1.replace('para-aortic','paraaortic')
    assert 'isolated tumor cells are not considered metastatic' in whole
    out={'Sichuan_tables':hua(b['sichuan.xml']),'Sichuan_Fig3':pixels_fig3(b['sichuan-fig3.jpg']),
            'Sichuan_alternate_PDFs':pdfchecks(b['sichuan-publisher.pdf'],b['sichuan-NLM.pdf']),
            'Li_CNL_followup':endpoints(b['li.xml'],b['li-fig2.png']),
            'Li_CNL_transcriptomic_public_supplements':csvgo(b['li-s1.csv'],b['li-s2.txt']),
            'Chinese_Journal_Peking_controls':pubcontrols(b['pubmed.xml'])}
    a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':main()
