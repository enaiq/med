#!/usr/bin/env python3
"""Public aggregate BRCA cohorts. Reconstruct table identities and verify original journal anchors."""
from argparse import ArgumentParser
import hashlib,json,math,re,subprocess,unicodedata
import xml.etree.ElementTree as ET
from html import unescape
from html.parser import HTMLParser
from pathlib import Path

ROOT=Path(__file__).resolve().parent
def load(n): return json.loads((ROOT/n).read_text())
def add(*rows): return [sum(xx) for xx in zip(*rows)]
def delta(a,b): return [x-y for x,y in zip(a,b)]
def norm(s):
    s=unicodedata.normalize('NFKC',unescape(s)).casefold()
    s=s.replace('–','-').replace('−','-').replace('−','-').replace('~','-')
    return re.sub(r'\s+','',s)
def possible_n(p,n):
    return [x for x in range(n+1) if p-.05 <= 100*x/n < p+.05]
def numeric(d):
    k=d['kot24']; z=k['table4']; n1,n0=k['marginals']
    a,b,c=z['all'],z['brca1'],z['brca2']
    g=k['brca_by_surgery']
    group_margins={j:{'printed_no':rows['no'],'printed_yes':rows['yes'],
                      'no_n_from_table4':sum(rows['no']),'yes_n_from_table4':sum(rows['yes']),
                      'sum_time_part':add(*rows['time_part']),'sum_age_part':add(*rows['age_part'])}
                   for j,rows in z.items()}
    cross_age=[delta(t,add(s,u)) for t,s,u in zip(a['age_part'],b['age_part'],c['age_part'])]
    cross_timing=[delta(t,add(s,u)) for t,s,u in zip(a['time_part'],b['time_part'],c['time_part'])]
    assert add(*cross_age)==[32,0] and [x[0] for x in cross_age]==[5,20,7]
    assert add(*cross_timing)==[0,0] and all(x==[0,0] for x in cross_timing)
    assert add(*b['time_part'])==[2014,92]==add(*b['age_part'])
    assert sum(add(*b['age_part']))==g['brca1'][0]
    assert sum(b['yes'])-sum(add(*b['age_part']))==90 and sum(b['no'])==g['brca1'][1]-1
    assert add(add(*b['age_part']),c['yes'])==a['yes']
    assert delta(add(b['no'],c['no']),a['no'])==[-1,0]
    assert sum(a['yes'])==n1 and sum(a['no'])==n0
    assert k['table3_deaths_all']==[a['yes'][1],a['no'][1]]
    tab1={}
    for label,r in k['table1'].items():
        who=n0 if label.startswith('no_surgery_') else n1
        n=who-r['missing']
        tab1[label]={'known_count':n,'displayed_row_total':r['yes'][0]+r['no'][0]+r['missing'],
         'recalculated_percentages_no_then_yes_using_known_count':[round(100*r[s][0]/n,5) for s in ('no','yes')],
         'integer_no_candidates_from_its_percentage':possible_n(r['no'][1],n),
         'integer_yes_candidates_from_its_percentage':possible_n(r['yes'][1],n),
         'implied_no_if_yes_and_missing_kept':who-r['yes'][0]-r['missing']}
    assert tab1['surgery_mastectomy']['implied_no_if_yes_and_missing_kept']==1882
    assert 1882 in tab1['surgery_mastectomy']['integer_no_candidates_from_its_percentage']
    assert tab1['surgery_mastectomy']['displayed_row_total']==2232
    assert [k['table1'][s]['no'][1] for s in ('no_surgery_parity','no_surgery_oral_contraceptive')]==[31.3,31.3]
    assert [k['table1'][s]['yes'][1] for s in ('no_surgery_parity','no_surgery_oral_contraceptive')]==[68.7,68.7]
    assert [round(x,1) for x in tab1['no_surgery_oral_contraceptive']['recalculated_percentages_no_then_yes_using_known_count']]==[31.9,68.1]
    specified=add(*k['table3_gyn_death_subtypes'][:3]); broader=add(*k['table3_gyn_death_subtypes'])
    assert specified==[25,48] and broader==[25,52]
    assert k['text_overall_multi']!=a['overall_multi'] and k['text_overall_multi'][1:]==b['overall_multi'][1:]
    h=k['table4']['brca2']['age_40_to_50_basic']; mc=[math.sqrt((h[1]+p)*(h[2]+q)) for p in [-.005,.005] for q in [-.005,.005]]
    return {'table1':tab1,'rrso_and_bilateral_mastectomy_confirmed':k['table1']['surgery_mastectomy']['yes'][0],
            'rrso_and_mastectomy_min_pct':round(100*945/n1,5),
            'table2_unknown_total_minus_strata':k['table2_unknown'][0]-sum(k['table2_unknown'][1:]),
            'table3_specified_death_composite_counts':specified,'table3_selected_broader_gynecologic_deaths':broader,
            'table4_group_marginal_checks':group_margins,'table4_age_total_minus_genotype_addition':cross_age,
            'table4_timing_total_minus_genotype_addition':cross_timing,'table4_genotype1_yes_n_excess':90,
            'table4_age_strata_alive_sum_in_excess':32,'table4_all_cause_text_multivariable':k['text_overall_multi'],
            'table4_all_cause_printed_multivariable':a['overall_multi'],
            'domchek_2010_ovarian_mortality_version_fields': {key:value for key,value in d['dom10'].items() if 'ovarian' in key},
            'table4_brca2_age_40_to_50_conditional_regular_log_wald_geometric_hr_range':[round(min(mc),7),round(max(mc),7)]}
class Tables(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True);self.tables=[];self.rs=None;self.row=None;self.cell=None
    def handle_starttag(self,t,a):
        if t=='table': self.rs=[]
        elif t=='tr' and self.rs is not None: self.row=[]
        elif t in ('td','th') and self.row is not None: self.cell=[]
    def handle_data(self,s):
        if self.cell is not None: self.cell.append(s)
    def handle_endtag(self,t):
        if t in ('td','th') and self.cell is not None:
            self.row.append(' '.join(' '.join(self.cell).split())); self.cell=None
        elif t=='tr' and self.row is not None:
            self.rs.append(self.row);self.row=None
        elif t=='table' and self.rs is not None:
            self.tables.append(self.rs);self.rs=None
def check_tables(raw,d):
    k=d['kot24']; p=Tables();p.feed((raw/'kot24-jama.html').read_text())
    x,y,z,a=p.tables[:4]
    assert len(a)==37 and a[0][1]=='Alive/dead, No.'
    get_pair=lambda r:list(map(int,r[1].split('/')))
    idx={'all':(3,4,6,10),'brca1':(15,16,18,22),'brca2':(27,28,30,34)}
    for tag,(no,yes,t,g) in idx.items():
        h=k['table4'][tag]
        assert get_pair(a[no])==h['no'] and get_pair(a[yes])==h['yes'],(tag,a[no:yes+1])
        assert [get_pair(t0) for t0 in a[t:t+3]]==h['time_part'],tag
        assert [get_pair(t0) for t0 in a[g:g+3]]==h['age_part'],tag
    assert [list(map(int,q[1:])) for q in y if q[0]=='Unknown']==[k['table2_unknown']]
    tt=['Ovarian cancer','Fallopian tube cancer','Peritoneal cancer','Endometrial cancer','Cervical cancer','Vulvar cancer']
    for i,n in enumerate(tt):
        rr=next(u for u in z if u[0]==n)
        assert [int(v.split()[0]) for v in rr[2:4]]==k['table3_gyn_death_subtypes'][i]
    selectors={'surgery_mastectomy':('Bilateral mastectomy',2),'no_surgery_mastectomy':('Bilateral mastectomy',1),
               'surgery_hysterectomy':('Hysterectomy',2),'no_surgery_parity':('Parity',1),
               'no_surgery_oral_contraceptive':('Oral contraceptive use',1),
               'surgery_oral_contraceptive':('Oral contraceptive use',2)}
    for k0,(head,col) in selectors.items():
        j=next(i for i,row in enumerate(x) if row[0]==head)
        tail=x[j+1:j+5]
        observed=next(u[col] for u in tail if u[0]=='Missing')
        a0=k['table1'][k0]
        assert int(observed)==a0['missing']
        for s,opts in [('no',('No','Never','Nulliparous')),('yes',('Yes','Ever','Parous'))]:
            rr=next(u[col] for u in tail if u[0] in opts)
            b,pct=re.match(r'(\d+) \((\d+(?:\.\d+)?)\)',rr).groups()
            assert [int(b),float(pct)]==a0[s],(k0,s,rr)
    return {'table1_groups_direct':len(selectors),'table2_row_direct':1,'table3_rows_direct':len(tt),'table4_alive_dead_rows_direct':24}
def raw_verification(raw,d):
    res={}
    for m in load('sources.json')['machine_sources']:
        p=raw/m['file']; b=p.read_bytes()
        assert hashlib.sha256(b).hexdigest()==m['sha256'] and len(b)==m['size'],p
        if m['format']=='pdf':
            s=subprocess.run(['pdftotext','-layout',str(p),'-'],capture_output=True,text=True,check=True).stdout
        elif m['format']=='xml':
            s=' '.join(ET.fromstring(b).itertext())
        else:
            s=b.decode('utf-8')
        ss=norm(s)
        missing=[a for a in m['anchors'] if norm(a) not in ss]
        assert not missing,(p.name,missing)
        res[p.name]=len(m['anchors'])
    res.update(check_tables(raw,d))
    return res
if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('--raw-dir',type=Path);a=p.parse_args()
    d=load('source-values.json');r=numeric(d)
    if a.raw_dir:r['raw_checks']=raw_verification(a.raw_dir,d)
    print(json.dumps(r,indent=2,ensure_ascii=False))
