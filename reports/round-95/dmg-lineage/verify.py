"""Cross-check solely published aggregate tables and native survival plot objects."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
from math import log, sqrt, ceil, erfc
from statistics import NormalDist
from urllib.request import Request,urlopen
import re
import json
import unicodedata
import fitz
import numpy as np
from lxml import etree as E

def digest(b): return sha256(b).hexdigest()
def tx(e):
    if isinstance(e,str):return ' '.join(unicodedata.normalize('NFKC',e).split())
    return tx(''.join(e.itertext()))
def body(e,xp):return ' '.join(tx(n) for n in e.xpath(xp))
def check(s,*xs):
    for x in xs:
        if x not in s:raise ValueError(f'source excerpt absent: {x!r}')
def tables(e,t):
    rows=e.xpath(f'//table-wrap[@id="{t}"]/table//tr')
    return [[tx(c) for c in r] for r in rows]
def find(r,key):return next(row for row in r if row and row[0]==key)
def ix(r,key):return next(i for i,row in enumerate(r) if row and row[0]==key)
def numrow(r,key,cols,p=0):
    a=r[ix(r,key)+p]
    return [int(re.match(r'\d+',a[j]).group()) for j in cols]
def t93(p):
    return erfc(abs(p)/sqrt(2))
def wald(hr,lo,hi):
    z=NormalDist().inv_cdf(.975)
    se=log(hi/lo)/(2*z)
    return dict(se=se,p=t93(log(hr)/se),log_center_hr=sqrt(lo*hi))
def pdf(d,n):return fitz.open(stream=d[n],filetype='pdf')
def pg(doc,p):return tx(doc[p-1].get_text())
def image(doc,p,xref,shape):
    assert xref in {i[0] for i in doc[p-1].get_images()}
    pix=fitz.Pixmap(doc,xref)
    assert (pix.width,pix.height)==shape
    if pix.n==1:pix=fitz.Pixmap(fitz.csRGB,pix)
    assert pix.n==3
    return np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,3)
def tran(e,doi): return e.xpath(f'//PubmedArticle[MedlineCitation/Article/ELocationID="{doi}"]')[0]

def first(d):
    x=E.fromstring(d['zheng.xml']); pp=pdf(d,'zheng.pdf')
    tab=tables(x,'T2')
    age=find(tab,'Age (>18 vs. ≤18 y)')
    loc=find(tab,'Anatomic location (brainstem vs. others)')
    atr=find(tab,'ATRX expression (lost vs. intact)')
    d1=find(tab,'Tumor diameter (>3 vs. ≤3 cm)')
    d2=find(tab,'Conventional histologic grade (2/3/4)')
    ki=find(tab,'Ki-67 (>5% vs. ≤5%)')
    assert d1[1:4]==d2[1:4]==['1.954','0.977','3.909'] and [d1[4],d2[4]]==['0.058','0.303']
    assert age[1:]==['0.979','0.965','0.993','0.003','0.483','0.286','0.817','0.007']
    assert loc[1:]==['0.567','0.364','0.883','0.012','0.799','0.466','1.371','0.415']
    assert atr[1:]==['2.265','1.156','4.436','0.017','2.235','1.074','4.653','0.032']
    assert ki[1:]==['2.242','1.029','4.889','0.042','2.488','1.049','5.903','0.039']
    check(pg(pp,1),'93/122 patients (70.1%)')
    check(pg(pp,6),'93/122 patients (76.2%)')
    check(pg(pp,8),'0.979','2.235','0.303')
    cap=body(x,'//fig[@id="F4"]/caption')
    check(cap,'located in the brainstem (C) were associated with poorer OS','Loss of ATRX expression was associated with longer OS (D)')
    check(body(x,'//abstract//p'),'primary tumor size')
    check(body(x,'//body//p'),'patient age, anatomic location of tumor, loss of ATRX')
    ck=image(pp,7,77,(988,956))
    def y(col,low,hi,color):
        arr=ck[low:hi,col-1:col+2,:].astype('int16')
        r,g,b=np.moveaxis(arr,-1,0)
        mask=((r-g>50)&(r-b>50)) if color=='r' else ((b-r>50)&(b-g>50))
        ys=np.where(mask.sum(axis=1)>0)[0]
        assert len(ys)>0
        return round(low+float(np.median(ys)),2)
    values={}
    for k,px,t,b in [('C_brainstem_vs_others',765,16,188),('D_ATRX_loss_vs_intact',84,261,433),('G_Ki67_low_vs_high',84,506,678)]:
        a=y(px,t,b,'r');z=y(px,t,b,'b')
        values[k]={'column_px':px,'red_blue_pixel_y':[a,z],'red_blue_percent':[round(100*(b-a)/(b-t),2),round(100*(b-z)/(b-t),2)]}
    assert values['C_brainstem_vs_others']['red_blue_pixel_y'][0]>values['C_brainstem_vs_others']['red_blue_pixel_y'][1]
    assert values['D_ATRX_loss_vs_intact']['red_blue_pixel_y'][0]<values['D_ATRX_loss_vs_intact']['red_blue_pixel_y'][1]
    # Printed n annotations, manually transcribed from native Figure 4 on the recorded windows.
    panels={'A':{"region_xyxy":[0,0,320,195],"n":[53,69]},
            'C':{"region_xyxy":[670,0,988,193],"n":[59,63]},
            'I':{"region_xyxy":[670,488,988,690],"n":[113,11]},
            'J':{"region_xyxy":[0,730,320,925],"n":[27,37,58]}}
    for k,z in panels.items():z['sum']=sum(z['n'])
    assert panels['I']['sum']==124 and all(panels[k]['sum']==122 for k in ['A','C','J'])
    z=NormalDist().inv_cdf(.975)
    se_nom=wald(.979,.965,.993)['se']
    se_max=log(.9935/.9645)/(2*z)
    return dict(n=164,followed=122,deaths=93,death_pct_abstract=70.1,death_pct_body=76.2,death_pct_calculated=100*93/122,
                figure_4={'page':7,'xref':77,'raw_rgb_sha256':digest(ck.tobytes()),'selected_label_sums':panels,'curve_cross_sections':values},
                table_2_pdf_page=8,binary_age_information={'deaths':93,'ordinary_Cox_information_max':93/4,
                 'se_min_for_binary':2/sqrt(93),'printed_ci_wald_se':se_nom,'rounding_conservative_printed_ci_se_max':se_max,
                 'minimum_events_using_rounded_bound':ceil(4/(se_max*se_max)),'minimum_events_using_printed':ceil(4/(se_nom*se_nom)),
                 'adjusted_wald_se':wald(.483,.286,.817)['se']},
                brainstem_printed=loc[1:],atrx_printed=atr[1:],brainstem_unadjusted_if_labels_reversed_hr_and_ci=[1/.567,1/.883,1/.364],
                atrx_adjusted_if_labels_reversed_hr_and_ci=[1/2.235,1/4.653,1/1.074],
                common_diameter_grade_hr_ci=[1.954,.977,3.909],different_diameter_grade_p=[.058,.303],
                common_triplet_wald=wald(1.954,.977,3.909),ki67_positive_control=ki[1:])

# Separately transcribed in displayed group order; see native RGB source objects and crop boxes.
# Peng: native axis every ten months; Zhang: retain every second tick from the five-month grid.
P={'sex':[[51,16,8,4,2,0,0],[54,13,6,5,4,3,0]],
   'site':[[55,16,7,5,3,2,0],[50,13,7,4,3,1,0]],
   'rt':[[83,13,8,2,1,0,0],[22,16,6,7,5,3,0]],
   'tmz':[[78,12,5,1,1,0,0],[27,17,9,8,5,3,0]],
   'atrx':[[21,6,2,2,1,1,0],[74,20,11,7,5,2,0]],
   'p53':[[13,2,2,2,2,0,0],[76,20,8,4,2,1,0]],
   'mgmt':[[58,16,8,4,1,1,0],[18,7,3,3,3,2,0]]}
Z={'sex':[[51,16,8,4,2,0,0],[54,13,6,5,4,3,0]],
   'site':[[50,13,7,4,3,1,0],[55,16,7,5,3,2,0]],
   'rt':[[22,16,8,7,5,3,0],[83,13,6,2,1,0,0]],
   'tmz':[[27,17,9,8,5,3,0],[78,12,5,1,1,0,0]],
   'atrx':[[74,20,11,7,5,2,0],[21,6,2,2,1,1,0]],
   'p53':[[76,20,8,4,2,1,0],[13,2,2,2,2,0,0]],
   'mgmt':[[18,7,3,3,3,2,0],[58,16,8,4,1,1,0]]}
P_regions={'sex':[671,340,1260,415],'site':[1330,340,1949,415],'rt':[0,821,605,901],
 'tmz':[650,821,1260,901],'atrx':[670,1308,1276,1391],'p53':[0,1308,611,1391],'mgmt':[1291,1308,1949,1391]}
Z_regions={'sex':[749,289,1365,362],'site':[48,685,674,759],'rt':[48,1085,673,1161],
 'tmz':[744,1085,1365,1161],'atrx':[50,417,975,500],'p53':[1128,1030,2055,1124],'mgmt':[48,1030,977,1124]}
pgroups={'sex':['male','female'],'site':['supratentorial','infratentorial'],'rt':['no','yes'],
 'tmz':['no','yes'],'atrx':['lost','intact'],'p53':['negative','positive'],'mgmt':['unmethylated','methylated']}

def later(d):
    p=E.fromstring(d['nomo.xml']); z=E.fromstring(d['li105.xml']); w=E.fromstring(d['wang43.xml'])
    pt=tables(p,'Tab1');zt=tables(z,'Tab1')
    pp=pdf(d,'nomo.pdf');zz=pdf(d,'li105.pdf');ww=pdf(d,'wang43.pdf')
    check(body(p,'//body//p'),'West China Hospital from January 2016 to August 2021','a total of 105 cases were included','43 cases from another institution')
    check(body(z,'//body//p'),'West China Hospital from January 2016 to August 2021','excluding 73 patients')
    check(body(p,'//ref[@id="CR15"]'),'10.3389/fonc.2020.602553')
    check(body(w,'//body//p'),'Tangdu Hospital Medical Record System','38 of 43 cases (88.37%)')
    check(body(z,'//ref'),'10.1097/PAS.0000000000001897')
    assert '37078-0' not in body(z,'//ref')
    assert find(tables(w,'T3'),'ATRX loss')[1]=='38' and find(tables(w,'T3'),'ATRX retention')[1]=='5'
    p_at=[numrow(pt,'ATRX expression, n (%)',[2],i)[0] for i in (2,1)]
    assert p_at==[33,10]
    # Calculate baseline count correspondence on harmonized row labels.
    map_spec=[
      ('Gender, n (%)','Sex',('Male','Female')),
      ('Tumor location, n (%)','Locations',('Supratentorial','Infratentorial')),
      ('Extent of resection, n(%)','Surgery',('GTR','STR','PR','Biopsy')),
      ('Radiotherapy, n (%)','Radiation',('Yes','No')),
      ('TMZ chemotherapy, n (%)','TMZ',('Yes','No')),
      ('ATRX expression, n (%)','ATRX expression',('Intact','Lost','Missing')),
      ('p53 positivity, n (%)','p53 overexpression',('Positive','Negative','Missing')),
      ('MGMT promoter methylation, n (%)','MGMT promoter methylation',('Methylated','Unmethylated','Missing')),
      ('Overall survival vital status, n (%)','Status',('Dead','Survive')),
    ]
    input_match={}
    for h1,h2,js in map_spec:
        a={u[0]:int(re.match(r'\d+',u[1]).group()) for u in pt[ix(pt,h1)+1:ix(pt,h1)+1+len(js)]}
        b={u[0]:int(re.match(r'\d+',u[3]).group()) for u in zt[ix(zt,h2)+1:ix(zt,h2)+1+len(js)]}
        if "Survive" in js:b["Survive"]=b.pop("Alive")
        assert a==b
        input_match[h2]=[b[s] for s in js]
    p_fig=image(pp,7,125,(1949,1433)); z2=image(zz,5,66,(2056,1179));z3=image(zz,6,76,(2056,1168))
    flow=image(pp,2,29,(969,678))
    unified={k: rows if k=='sex' else list(reversed(rows)) for k,rows in Z.items()}
    cells=[]
    totals_consistent=True
    for k in P:
        for g,(pr,zr) in enumerate(zip(P[k],unified[k])):
            for m,(a,b) in enumerate(zip(pr,zr)):
                cells.append((k,pgroups[k][g],m*10,a,b))
    diff=[dict(factor=k,group=g,month=m,peng=a,zhang=b) for k,g,m,a,b in cells if a!=b]
    assert len(cells)==98 and len(diff)==2 and all(x['factor']=='rt' and x['month']==20 for x in diff)
    assert P['rt'][1][3]-P['rt'][1][2]==1 and unified['rt'][1][3]-unified['rt'][1][2]==-1
    # Across complete factors totals match; biomarker groups omit recorded missingness, as plotted.
    full=['sex','site','rt','tmz']
    complete_totals=[105,29,14,9,6,3,0]
    assert all(list(map(sum,zip(*v[k])))==complete_totals for v in (P,unified) for k in full)
    return dict(peng_training_n=105,zhang_training_n=105,matching_baseline_group_cells=sum(map(len,input_match.values())),
                common_published_baseline_table_cells=input_match,
                matched_figure_cells=len(cells)-len(diff),total_figure_cells=len(cells),
                matched_middle_cells=sum(a==b for k,g,m,a,b in cells if 0<m<60),total_middle_cells=70,
                months=[0,10,20,30,40,50,60],differences=diff,peng_radiotherapy_risk_increase_months=[20,30],
                both_complete_group_totals=complete_totals,peng_reference_43_external={'reported_atrx_lost_intact':p_at,
                    'tangdu_atrx_lost_intact':[38,5],'minimum_label_changes_if_same_patients_and_rule':abs(p_at[0]-38),
                    'tangdu_table_3_pdf_page':next(i for i in range(1,len(ww)+1) if 'ATRX retention 5' in pg(ww,i))},
                aggregate_figure_anchors={'peng_Fig1':[2,29,digest(flow.tobytes())],
                 'peng_Fig3':[7,125,digest(p_fig.tobytes()),P_regions],
                 'zhang_Fig2':[5,66,digest(z2.tobytes()),{k:v for k,v in Z_regions.items() if k in full}],
                 'zhang_Fig3':[6,76,digest(z3.tobytes()),{k:v for k,v in Z_regions.items() if k not in full}]})

def duan(d):
    r=E.fromstring(d['refs.xml']);de=tran(r,'10.3760/cma.j.cn112151-20220507-00378')
    eng=body(de,'.//Article/Abstract/AbstractText');cn=body(de,'.//OtherAbstract/AbstractText')
    check(eng,'59/96, 60.2%', '109/159 patients (69.6%)', 'five DMGs (positive rate, 10.0%)', 'Fifty cases')
    check(cn,'59/98,60.2%', '109例死亡(68.6%)', '10.0%(5/50)', '共有224例患者')
    hp=tran(r,'10.3760/cma.j.cn112137-20260112-00142')
    check(body(hp,'.//Article/Abstract/AbstractText'),'154 patients','HR=1.61','44 (28.6%)')
    sc={'cases_in_english_and_cn_abstract':[232,224],'english_brainstem':[59,96,60.2],
     'cn_brainstem':[59,98,60.2],'actual_english_brainstem_pct':100*59/96,
     'actual_cn_brainstem_pct':100*59/98,'english_159_deaths_pct':69.6,
     'cn_159_deaths_pct':68.6,'recomputed_159_deaths_pct':100*109/159,
     'detected_fusions_and_tested':[5,50],
     'independent_Tiantan_2026_n_and_brainstem_HR':[154,1.61]}
    if 'zh232-format.pdf' in d:
        s=pdf(d,'zh232-format.pdf')
        matching=[]
        for i in range(1,len(s)+1):
            q=pg(s,i)
            if ('不同阳性程度' in q and '50' in q and '选择' in q and '检测结果' in q) or ('12.2%' in q and '41' in q and '5' in q and '9' in q):
                matching.append(i)
        assert len(matching)>=2,matching
        sc['CMA_format_sample_aggregate_context']=dict(pages=matching,tested_protein_positive_negative=[41,9],positive_fusion_counts=[5,0])
    return sc

def main():
    a=ArgumentParser()
    a.add_argument('--download',action='store_true')
    a.add_argument('--cache',type=Path,required=True)
    a.add_argument('--output',type=Path)
    arg=a.parse_args()
    m=json.loads(Path(__file__).with_name('sources.json').read_text())
    if arg.download:arg.cache.mkdir(parents=True,exist_ok=True)
    d={}
    for z in m['inputs']:
        n=z['file'];p=arg.cache/n
        if arg.download and not p.exists() and z.get('url'):
            with urlopen(Request(z['url'],headers={'User-Agent':'Mozilla/5.0'}),timeout=35) as response:
                p.write_bytes(response.read())
        if not p.exists() and z.get('optional_local_only'):continue
        s=p.read_bytes()
        assert (len(s),digest(s))==(z['bytes'],z['sha256']),n
        d[n]=s
    out={'zheng_164':first(d),'west_china_105_lineage':later(d),'domestic_journal_and_control':duan(d)}
    s=json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True)+'\n'
    if arg.output:arg.output.write_text(s,encoding='utf-8')
    else: print(s,end='')
if __name__=='__main__':main()
