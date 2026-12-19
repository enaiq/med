#!/usr/bin/env python3
"""Audit only published aggregate tables and figure pixels; outputs no individual records."""
import argparse
import hashlib
import io
import json
import math
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import fitz
import numpy as np
from lxml import etree, html
from PIL import Image
from openpyxl import load_workbook
from scipy.stats import fisher_exact, chi2_contingency

HERE = Path(__file__).resolve().parent
def norm(t):
    return ' '.join(t.split())

def node(n):
    return norm(' '.join(n.itertext()))

def xml(cache, stem):
    return etree.parse(str(cache / (stem+'.xml')))

def table(root, name):
    t, = root.xpath(f'//table-wrap[@id="{name}"]//table')
    return [[node(c) for c in row] for row in t.xpath('.//tr')]

def mask_for(a, hue, scheme):
    r,g,b = np.moveaxis(a.astype(np.int16),-1,0)
    if scheme=='west':
        if hue=='blue': return (b>199)&(r<140)&(g>115)&(b>g+35)
        if hue=='red': return (r>205)&(g<120)&(b<125)&(r>g+100)
        if hue=='green': return (g>100)&(r<105)&(b<175)&(g>r+70)
    else:
        if hue=='blue': return (b>r+28)&(b>g+17)&(b<170)&(g<130)
        if hue=='red': return (r>g+55)&(r>b+44)&(r<195)&(g<115)
        if hue=='green': return (g>r+15)&(g>b+18)&(g<150)&(b<120)
    raise ValueError(hue)

def pic(cache, stem, page, xref, size):
    d = fitz.open(cache / (stem+'.pdf'))
    assert any(i.get('xref')==xref for i in d[page-1].get_image_info(xrefs=True))
    px = fitz.Pixmap(d,xref)
    assert (px.width,px.height)==size and px.n==3
    return np.frombuffer(px.samples,dtype=np.uint8).reshape(px.height,px.width,3), {
        'pdf_page':page,'pdf_image_xref':xref,'size_px':list(size),
        'pixels_rgb_sha256':hashlib.sha256(px.samples).hexdigest()
    }

def mode_y(m, xa, xb, ya, yb):
    profile=m[ya:yb,xa:xb].sum(axis=1)
    assert profile.max()>0, (xa,xb,ya,yb)
    return int(profile.argmax()+ya)

def survival(y,y1,y0):
    return round(100*(y0-y)/(y0-y1),4)

def median_or_none(m, box, axis):
    """Find first unmistakable curve descent across the whole 48–52% band.
    A dashed/raster curve can leave small holes; two pixels per side are tolerated.
    A prolonged plateau exactly at 50% is not asserted to be a decisive crossing.
    """
    xa,xb,ya,yb=box
    x0, xe, span, y1, y0=axis
    y50=(y0+y1)/2
    yy0=int(round(y50-.025*(y0-y1))); yy1=int(round(y50+.025*(y0-y1)))
    counts=m[yy0:yy1+1,xa:xb].sum(axis=0)
    cand=np.flatnonzero(counts >= max(7, int((yy1-yy0+1)*.48)))
    if len(cand)==0:return None
    best=cand[0]
    return round((xa+best-x0)*span/(xe-x0),4)

def west(cache):
    root=xml(cache,'west')
    rows=table(root,'Tab2')
    assert any('Median' in r for r in rows)
    def row(label): return next(x for x in rows if x[0]==label)
    assert row('GTR')[1:]==['92.68','(72.65, 112.72)','60.66','(44.89, 76.44)']
    assert row('STR')[1:]==['88.57','(65.59, 111.55)','36.73','(22.60, 50.85)']
    assert '86.00' in row('Grade I')
    assert all(x in ('–','—','-') for x in row('Grade II')[1:3])
    p,meta=pic(cache,'west',5,87,(1946,1069))
    # x0 / last labeled x / labeled time, y at 100% and 0%.
    a=(111,629,120,76,417); b=(1115,1632,120,75,415)
    c=(111,629,120,627,968); d=(1115,1626,100,627,968)
    config=[
        ('3a GTR OS','blue',a,92.68,(600,645,72,411)),
        ('3a red NTR OS','red',a,88.57,(600,645,72,411)),
        ('3d Grade I PFS','blue',d,86.00,(1510,1575,622,966)),
        ('3c Grade II OS control','green',c,None,(592,629,620,965)),
        ('3b STR PFS crossing control','red',b,36.73,(1480,1523,73,414)),
    ]
    out={}
    for label,color,ax,reported,tail in config:
        m=mask_for(p,color,'west')
        x0,xe,span,y1,y0=ax
        y_end=mode_y(m,*tail)
        want=x0+round((xe-x0)*reported/span) if reported is not None else None
        row={'axis_px':ax,'tail_box_px':tail,'tail_y_px':y_end,
             'tail_percent':survival(y_end,y1,y0),'table_median_month':reported,
             'at_table_median_percent':None if want is None else survival(mode_y(m,want-6,want+7,y1-4,y0),y1,y0)}
        # compare the full isolated colored step within plot bounds against the 50% horizontal level
        mx=int(np.max(np.where(m[y1-5:y0,x0+3:tail[1]])[0])+y1-5)
        row['lowest_colored_pixel_percent']=survival(mx,y1,y0)
        if label.startswith('3b'):
            # For a dashed plot, use adjacent 1-2 month plateau samples bounding the first crossing.
            row['bracket_percent']={t:survival(mode_y(m,x0+round((xe-x0)*t/span)-3,x0+round((xe-x0)*t/span)+4,y1-3,y0),y1,y0) for t in (25,28)}
        out[label]=row
    assert all(out[k]['lowest_colored_pixel_percent']>51 for k in ('3a GTR OS','3a red NTR OS','3d Grade I PFS'))
    assert out['3b STR PFS crossing control']['bracket_percent'][25]>50>out['3b STR PFS crossing control']['bracket_percent'][28]
    return {'pdf_figure':meta,'readings':out,
            'group_label_fact':'3a legend red=NTR; table and methods STR; 3b legend STR',
            'table_grade_II_OS_printed_missing':True}

def gou(cache):
    root=xml(cache,'gou')
    r1=table(root,'T1')
    r2=table(root,'T2')
    groups={
      'age': ('≤ 40','> 40'), 'sex':('Male','Female'),
      'location':('Supratentorial','Infratentorial','Both'),
      'resection':('GTR','STR','Unknown'),'recurrence':('0','1','2','≥3'),
      'liver':('No','Yes'), 'bone':('No','Yes'), 'other':('No','Yes'),
    }
    def count(raw):
        return int(re.findall(r'^(\d+)\s*(?:\(|$)',raw)[0])
    def cell(raw):
        q=re.findall(r'(\d+)\s*\(([\d.]+)\)',raw)
        return [(int(a),float(b)) for a,b in q]
    totals={}
    body_counts={}
    indices={}
    for field,sc in groups.items():
        first=indices.get('last',0) if field in ('liver','bone','other') else 0
        pos=next(i for i,r in enumerate(r1) if i>=first and r[0]==sc[0])
        sel=r1[pos:pos+len(sc)]
        assert [r[0].replace('≥ ','≥') for r in sel]==list(sc)
        indices['last']=pos+len(sc)
        counts=[[cell(r[j])[0] for r in sel] for j in (2,3)]
        totals[field]=[sum(r[0] for r in col) for col in counts]
        body_counts[field]=[[n for n,_ in col] for col in counts]
        for c, n in zip(counts,totals[field]):
            assert all(abs(100*k/n-v)<.051 for k,v in c), (field,c,n)
    grade=next(r for r in r1 if r[0] in ('II III','II'))
    if grade[0]=='II': 
        i=r1.index(grade)
        body_counts['grade']=[[count(r[j]) for r in r1[i:i+2]] for j in (2,3)]
        totals['grade']=list(map(sum,body_counts['grade']))
    else:
        body_counts['grade']=[[n for n,v in cell(grade[j])] for j in (2,3)]
        totals['grade']=list(map(sum,body_counts['grade']))
    assert all(x==[23,19] for x in totals.values()),totals
    printed_p={'age':'.976','sex':'.408','grade':'.976','location':'.211','resection':'.629','recurrence':'<.001',
               'liver':'.265','bone':'.667','other':'.890'}
    pp={k:round(float(chi2_contingency(body_counts[k], correction=False).pvalue),10) for k in printed_p}
    agree=[k for k,reported in printed_p.items() if (pp[k]<.001 if reported=='<.001' else format(pp[k],'.3f')=='0'+reported)]
    assert len(agree)==8, (agree,pp)

    header=r1[0]; assert 'n=20' in header[2].replace(' ','') and 'n=22' in header[3].replace(' ','')
    trec=[next(r for r in r2 if r[0]==k)[1:3] for k in ('IMRT','SRS')]
    cox_group=[int(row[0]) for row in trec]; cox_event=[int(row[1]) for row in trec]
    t1_event=[totals['recurrence'][j]-count(next(r for r in r1 if r[0]=='0')[j+2]) for j in (0,1)]
    assert cox_group==[20,22] and cox_event==t1_event==[5,17]
    def descriptive(n):
        x,y=t1_event
        p=float(fisher_exact([[x,n[0]-x],[y,n[1]-y]]).pvalue)
        return {'group_n':n,'events':t1_event,'event_percent':[round(100*e/k,5) for e,k in zip(t1_event,n)],
                'event_risk_ratio_SRS_over_IMRT':round(y/n[1]/(x/n[0]),5),
                'Fisher_binary_2sided':round(p,10)}
    s=lambda p: norm(' '.join(p))
    body=s(root.xpath('//body//text()')); ab=s(root.xpath('//abstract//text()'))
    assert '46.0%' in ab and '27.5%' in ab and '46.0%' in body and '27.5%' in body
    assert '8.33 years' in ab and '3.04 years' in ab and '1.25 years' in ab
    assert '96 months' in body and 'p=0.035' in body.replace('p = ','p=')
    cap2=node(root.xpath('//fig[@id="f2"]/caption')[0])
    cap3=node(root.xpath('//fig[@id="f3"]/caption')[0])
    assert '0.003' in cap2 and '0.003' in cap3
    p,m2=pic(cache,'gou',6,69,(1566,937))
    q,m3=pic(cache,'gou',6,68,(1588,892))
    # Native x tick centers at 0,10y; y at 1,0. Median brackets from adjacent plateau pixels.
    axis2=(158,1075,10,94,782)
    axis3=(172,1548,10,99,729)
    curves={}
    for h,name,fig,axis,box in [('blue','Fig2 IMRT DFS',p,axis2,(820,1000,90,783)),
                                ('red','Fig2 SRS DFS',p,axis2,(375,475,90,783)),
                                ('green','Fig3 Other TTP',q,axis3,(315,370,95,730))]:
        mask=mask_for(fig,h,'gou')
        t=median_or_none(mask,box,axis)
        assert t is not None
        curves[name]={'first_50_percent_drop_year_approx':t, 'axis_px':axis,'median_search_box_px':box}
    assert 8.27<curves['Fig2 IMRT DFS']['first_50_percent_drop_year_approx']<8.40
    assert 3.00<curves['Fig2 SRS DFS']['first_50_percent_drop_year_approx']<3.09
    assert 1.20<curves['Fig3 Other TTP']['first_50_percent_drop_year_approx']<1.30
    mb=mask_for(p,'blue','gou'); mr=mask_for(p,'red','gou')
    y10=mode_y(mb,1059,1092,540,590)
    red=np.where(mr[650:784,900:1060])
    last_x=int(red[1].max()+900)
    lowest_y=int(red[0].max()+650)
    assert 30<survival(y10,94,782)<33 and 9<(last_x-158)*10/917<9.5 and abs(lowest_y-782)<4
    def ocr(img, box):
        x0,y0,x1,y1=box
        a=img[y0:y1,x0:x1,:]
        a=np.where((a[:,:,0]>180)&(a[:,:,1]<170)&(a[:,:,2]<170),0,255).astype(np.uint8)
        b=io.BytesIO(); Image.fromarray(a).resize(((x1-x0)*2,(y1-y0)*2)).save(b,format='PNG')
        o=subprocess.run(['tesseract','stdin','stdout','--psm','7'],input=b.getvalue(),capture_output=True,check=True)
        return norm(o.stdout.decode())
    o2=ocr(p,(1185,311,1442,390)); o3=ocr(q,(1100,395,1370,479))
    assert re.search('0[.]003',o2) and re.search('0[.]035',o3),(o2,o3)
    return {'table1_header_and_table2_group_n':cox_group,'Table1_body_group_sums':totals,'Table1_body_group_counts':body_counts, 'Table1_printed_P':printed_p,
            'Table1_Pearson_P_23_19':pp,'Table1_agreeing_P_fields':agree,
            'Table1_binary_event_description':descriptive([23,19]),'Table2_binary_event_description':descriptive(cox_group),
            'minimum_group_reassignments_if_same_42':3,
            'Fig2_plot_p':.003,'Fig2_caption_p':.003,'DFS_discussion_p':.03,'Fig3_plot_and_text_p':.035,'Fig3_caption_p':.003,
            'Fig2_text_10y_dfs_percent':[46.0,27.5],
            'Fig2_10y_IMRT_plateau_y_px':y10,'Fig2_10y_IMRT_percent':survival(y10,94,782),
            'Fig2_SRS_terminal_x_y_px':[last_x,lowest_y],'Fig2_SRS_plot_end_year':round((last_x-158)*10/917,4),
            'Fig2_SRS_plot_end_percent':survival(lowest_y,94,782),'curves':curves,
            'Fig2':m2,'Fig3':m3,'source_followup_median_months':96,
            'source_only_IMRT_DFS_median_years':8.33,'source_only_other_salvage_TTP_median_years':1.25,
            'source_other_salvage_group_n':4}

def jiang(cache):
    root=xml(cache,'yibin')
    t=table(root,'T5')
    gr=next(r for r in t if r[0].startswith('Gou'))
    ours=next(r for r in t if r[0]=='Our cases')
    assert [gr[j] for j in (1,2,3,4,7,8,9,10)]==[
        '42','25/17','22 Grade II, 20 Grade III','Complete resection 22, subtotal resection 15, not depicted 5','96','100','15','22/42']
    assert [ours[j] for j in (1,2,3,4,10)]==[
        '8','5/3','8 Grade II, 3 Grade III','Complete resection 11, subtotal resection 1','2/8']
    t3=norm(' '.join(root.xpath('//sec[normalize-space(title)="3. Results"]//text()')))
    assert re.search(r'11 cases were classified as WHO Grade II, and 1 case as WHO Grade III',t3)
    assert '11 complete tumor resections' in t3
    assert 'Among the 8 patients' in t3
    ref=root.xpath('//ref[@id="R17"]')
    if not ref:ref=root.xpath('//ref[label="17"]')
    assert 'Gou' in node(ref[0])
    win={'published_PATIENTS_N':int(ours[1]), 'sex_sum':5+3,'grade_sum':8+3,'extents_sum':11+1,
         'results_full_cohort_n':12,'results_full_cohort_grade_counts':[11,1],'results_full_cohort_extent_counts':[11,1]}
    return {'explicit_reference_number':17,'quoted_Gou_row_aggregate':{'n':int(gr[1]),'median_followup_months':int(gr[7]),
             'OS_row_months':int(gr[8]),'time_to_relapse_row_months':int(gr[9]),'recurrences':gr[10]},'present_study_row':win,
            'Gou_selected_DFS_median_months':round(8.33*12,2),'Gou_selected_salvage_TTP_median_months':1.25*12}

def china(cache):
    # This original publication's interactive TOC supplies the detailed abstract in browser.
    # Cross-check the 2016 revision premise separately from that manually located abstract.
    intro=norm(html.fromstring((cache/'wang.html').read_bytes()).text_content())
    assert '基于2016年WHO分级标准' in intro
    pub=norm(html.fromstring((cache/'oaj.html').read_text(encoding='utf-8')).text_content())
    pub=re.sub(r'\s+','',pub)
    assert '年龄区间在16岁至67岁之间' in pub and '54例' in pub
    # PDF issue pp.29--30 manual transcription; the browser-readable official source is in sources.json.
    n=54; b=67; lo=42.35; hi=42.45
    out={}
    for a,label in [(16,'minimum_16_years_abstract'),(16/12,'minimum_16_months_main_text')]:
        # The lower bound is convex in m; choose its minimizer on the allowed rounded interval.
        m=max(lo,min(hi,(a+b)/2))
        v=((m-a)**2+(m-b)**2+(2*m-a-b)**2/(n-2))/(n-1)
        out[label]=round(math.sqrt(v),5)
    return {'Wang_102_control':{'cohort_n':102,'WHO_version':2016,'grade_n':[8,49,45],
              'PFS_percent_1_3_5y':[80,67,67],'OS_percent_1_3_5y':[97,91,89],
              'source_for_abstract_counts':'official TOC manual reader'},
            'Wang_54_printed_age_sensitivity':{'n':n,'max_years':b,'reported_mean_age_years':42.4,
              'reported_plus_minus_years':2.5,'sample_SD_lower_bounds_rounded_mean':out}}

def zhao(cache):
    root=xml(cache,'zhao')
    def cap(k): return node(root.xpath(f'//fig[@id="Fig{k}"]/caption')[0])
    def sec_text(t): return node(next(s for s in root.xpath('//sec') if t in (s.findtext('title') or '')))
    fc=cap(3);fd=cap(4);fb=cap(2)
    assert 'bulk transcriptomic data ( n = 88)' in fc and 'total sample n = 88' in fc and 'total sample n = 88' in fd
    assert 'three spatial samples' in fd and 'A total of six samples were included: one grade I, two grade II, and one grade III' in fd
    for n in (13,37,17): assert f'n = {n})' in fb
    t=sec_text('Transcriptomic analysis and molecular subtypes')
    assert '96 rRNA-depleted' in t and '84 CNS SFTs and 8 peripheral SFTs' in t and 'four low-quality samples' in t
    w=load_workbook(cache/'zhao6.xlsx', read_only=True, data_only=True)
    sh=w['Fig. 3I,J&Fig. 4C']
    it=sh.iter_rows(min_col=1,max_col=6,values_only=True)
    assert next(it)==('cell_type','ratio','Grade','SampleID','Cluster','cell_label')
    bycat=defaultdict(set)
    sl={}
    for ct,ratio,gr,_sample,cl,status in it:
        assert isinstance(ratio,(float,int)) and _sample not in bycat[ct] and sl.get(_sample,cl)==cl
        bycat[ct].add(_sample);sl[_sample]=cl
    assert len(bycat)==11 and set(map(frozenset,bycat.values()))=={frozenset(sl)}
    cl=Counter(sl.values())
    assert dict(cl)=={'Inflamed':13,'Classical':38,'Neural-like':14,'Migratory':17}
    sh=w['Fig. 2G']
    it=sh.iter_rows(min_col=1,max_col=4,values_only=True)
    assert next(it)==('cluster','Grade','Location','Alias')
    cnsloc=Counter()
    for a,b,c,d in it:
        cnsloc[c]+=1
    sh=w['Fig. 2G']; sub=Counter(row[3] for row in sh.iter_rows(min_row=2,values_only=True))
    assert sub==cl
    cts={}
    for k in ('Fig. 2I','Fig. 2J'):
        sh=w[k]
        cts[k]=[sum(isinstance(x,(int,float)) for x in co) for co in zip(*sh.iter_rows(min_row=3,max_col=4,values_only=True))]
    assert all(n==[13,37,13,17] for n in cts.values()),cts
    sh=w['Fig. 2K']; raw=list(sh.iter_rows(min_row=2,max_row=5,max_col=8,values_only=True))
    necrosis=[[int(r[1]),int(r[2])] for r in raw]
    k=list(map(sum,necrosis)); assert k==[13,46,13,17],k
    print_p=float(raw[1][7])
    p=float(chi2_contingency(necrosis[:2], correction=False).pvalue)
    assert abs(print_p-p)<.00007,(print_p,p)

    z=load_workbook(cache/'zhao5.xlsx',read_only=True,data_only=True)['Supplementary Data 1']
    markers=Counter(); all_bulk=set()
    # Only technical field I and internal RNA sample key Y; output aggregate counts.
    for row in z.iter_rows(min_row=3,min_col=9,max_col=25,values_only=True):
        if row[0] not in ('yes','no'):continue
        markers[row[0]]+=1
        if row[0]=='yes':
            assert row[-1] and row[-1] not in all_bulk
            all_bulk.add(row[-1])
    assert markers=={'yes':96,'no':101} and set(sl)<=all_bulk
    return {'published_PDF_pages':{'bulk_qual_control':2,'Fig2_legend':5,'Fig3_legend':7,'Fig4_legend':9},
            'Supplementary_Data_1_bulk_flagged_n':len(all_bulk),'overlap_between_source_plot_and_metadata':len(set(sl)&all_bulk),
            'bulk_qual_control':{'input':96,'excluded':4,'kept_CNS':84,'kept_peripheral':8},
            'Fig3I_Fig3J_Fig4C_caption_n':88,'linked_SourceData_sheet_A_to_F':{'row_count':sum(map(len,bycat.values())),
                'cell_types':len(bycat),'unique_internal_labels':len(sl),'sample_label_count_by_subtype':dict(cl)},
            'Fig2G_same_subtype_source_row_counts':dict(sub),'Fig2G_source_site_counts':dict(cnsloc),
            'Fig2I_to_K_claimed_N_in_order':[13,37,13,17],'Fig2I_to_K_source_N_in_order':cts|{'Fig. 2K':k},
            'Fig2K_Necrosis_counts_in_order':necrosis, 'Fig2K_classic_vs_neural_P_source':print_p,
            'Fig2K_classic_vs_neural_P_reproduced':p,'Fig4A_spatial_samples':3,'Fig4B_printed_total_samples':6,'Fig4B_sum_of_listed_grade_counts':1+2+1}

def main():
    par=argparse.ArgumentParser()
    par.add_argument('--cache',type=Path,default=Path('cache'))
    par.add_argument('--output',type=Path,default=Path('results.json'))
    par.add_argument('--download-missing',action='store_true')
    args=par.parse_args()
    sources=json.loads((HERE/'sources.json').read_text())
    for name,item in sources['inputs'].items():
        path=args.cache/name
        if not path.exists() and args.download_missing:
            path.parent.mkdir(exist_ok=True,parents=True)
            if not item.get('url'):
                raise SystemExit(f"{name}: {item['manual_download']}")
            subprocess.run(['curl','-fLsS','--max-time','45',item['url'],'-o',str(path)],check=True)
        raw=path.read_bytes()
        actual=hashlib.sha256(raw).hexdigest()
        if item['sha256_enforced']:
            assert item['bytes']==len(raw) and item['sha256']==actual,(name,actual)
    out={'west':west(args.cache),'gou':gou(args.cache),'jiang':jiang(args.cache),'china':china(args.cache),'zhao':zhao(args.cache)}
    args.output.write_text(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':main()
