#!/usr/bin/env python3
"""PSCI paper's printed aggregates audit. Standard-library Python 3."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
Z = NormalDist().inv_cdf(.975)
CLEAN = lambda x: ' '.join(x.replace('\u00a0', ' ').split())
GROUPS = {'Age, y':'age','Sex':'sex','Geographic regions':'region',
          'Education level':'education','Occupation':'occupation',
          'Medical history':'history','Social-demographic factors and medical history':''}
T1GROUPS = {'Age (y), N (%)':'age','Sex, N (%)':'sex',
            'Geographic regions, N (%)':'region','Education level, N (%)':'education',
            'Occupation, N (%)':'occupation','Medical history, N (%)':'history',
            '5-min NINDS-CSN':'screen-score'}
VALID_P = re.compile(r'^<?\s*(?:\d+(?:\.\d+)?|\.\d+)$')
OR_LINE = re.compile(r'^(\d+\.\d+)\s*\(\s*(\d+\.\d+)\s*,\s*(\d+\.\d+)\s*\)$')
COUNT = re.compile(r'^([\d,]+)(?:\s*\(([\d.]+)\))?$')

def load_sources(jats, docx):
    def xmlrows(root):
        loc = root.find('table')
        return [[CLEAN(''.join(td.itertext())) for td in tr] for tr in loc.findall('tbody/tr')]
    root = ET.parse(jats).getroot()
    t1 = root.find(".//table-wrap[@id='tbl1']")
    t2 = root.find(".//table-wrap[@id='tbl2']")
    rows = []
    group = ''
    for row in xmlrows(t1):
        name, *cells = row
        if name in T1GROUPS:
            group = T1GROUPS[name]
        elif name == 'Number (%)':
            group = 'denominator'
        if all(COUNT.fullmatch(c) for c in cells[:3]):
            rows.append({'factor':group,'level':name,'cells':cells[:3]})
    grouped = []
    group = ''
    for row in xmlrows(t2):
        name, *fields = row
        if name in GROUPS:
            group = GROUPS[name]
        for i, model in [(0,'crude'),(2,'adjusted')]:
            match = OR_LINE.fullmatch(fields[i])
            if match and VALID_P.fullmatch(fields[i+1]):
                grouped.append({'table':'2','stratum':model,'factor':group,
                                'level':name,'or_ci':list(match.groups()),'p':fields[i+1]})
    ns = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    w = lambda s: '{'+ns['w']+'}'+s
    with ZipFile(docx) as z:
        doc = ET.fromstring(z.read('word/document.xml'))
    for ix, tbl in enumerate(doc.findall('.//w:body/w:tbl', ns), start=1):
        if ix == 1: # Appendix Table 1 uses a continuous outcome, not an OR.
            continue
        word_rows = []
        for tr in tbl.findall('w:tr', ns):
            column = int(tr.findtext('w:trPr/w:gridBefore', '0', ns))
            rr = {}
            for td in tr.findall('w:tc', ns):
                sp = td.find('w:tcPr/w:gridSpan', ns)
                span = int(sp.get(w('val'),'1')) if sp is not None else 1
                value = CLEAN(' '.join(''.join(q.text or '' for q in p.findall('.//w:t',ns)) for p in td.findall('w:p',ns)))
                for i in range(column,column+span):
                    rr[i] = value
                column += span
            word_rows.append(rr)
        header, subheader, *data_rows = word_rows
        orcols = [c for c,t in subheader.items() if t == 'OR (95% CI)']
        assert orcols and all(subheader[c+1]=='P value' for c in orcols)
        factor = ''
        for rr in data_rows:
            label = rr.get(0,'')
            if label in GROUPS:
                factor = GROUPS[label]
            for i in orcols:
                match = OR_LINE.fullmatch(rr.get(i,''))
                pv = rr.get(i+1,'')
                if match and VALID_P.fullmatch(pv):
                    grouped.append({'table':f'S{ix}','stratum':header[i],'factor':factor,
                                    'level':label,'or_ci':list(match.groups()),'p':pv})
    return {'table1':rows,'regression':grouped}

def halfwidth(s):
    return Decimal(5).scaleb(Decimal(s).as_tuple().exponent - 1)

def interval(s):
    d = Decimal(s)
    return float(d-halfwidth(s)),float(d+halfwidth(s))

def prob_interval(s):
    if s.startswith('<'):
        return 0.0,float(s[1:])
    a,b = interval(s)
    return max(a,0),min(b,1)

def overlaps(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1]) + 1e-14

def sig(a):
    lo,hi = a
    if lo >= .05: return False
    if hi <= .05: return True
    return None

def phi_p(z):
    return math.erfc(abs(z)/math.sqrt(2))

def wald_bounds(o,l,u):
    # Polygon in (beta,w), where w=z*SE and displayed OR limits beta +/- w.
    xs,ls,us=(tuple(map(math.log,interval(t))) for t in (o,l,u))
    lines=[(1,0,xs[0]),(1,0,xs[1]),(1,-1,ls[0]),(1,-1,ls[1]),
           (1,1,us[0]),(1,1,us[1]),(0,1,0)]
    vertices=[]
    eps=2e-13
    for (a,b,c),(d,e,f) in combinations(lines,2):
        det=a*e-b*d
        if det:
            beta,w=(c*e-b*f)/det,(a*f-c*d)/det
            if (w>0 and xs[0]-eps<=beta<=xs[1]+eps and
                ls[0]-eps<=beta-w<=ls[1]+eps and us[0]-eps<=beta+w<=us[1]+eps):
                vertices.append((beta,w))
    if not vertices: return None
    ps=[phi_p(Z*b/w) for b,w in vertices]
    if min(b for b,w in vertices)<=0<=max(b for b,w in vertices):
        ps.append(1.0)
    return [min(ps),max(ps)]

def chi_sf(x,df):
    if df==1:return math.erfc(math.sqrt(x/2))
    if df==2:return math.exp(-x/2)
    if df==3:return math.erfc(math.sqrt(x/2))+math.sqrt(2*x/math.pi)*math.exp(-x/2)
    raise ValueError(df)

def factor_pearson(groups):
    n=sum(a+b for a,b in groups)
    share=sum(a for a,b in groups)/n
    x=sum((a-(a+b)*share)**2/((a+b)*share*(1-share)) for a,b in groups)
    return chi_sf(x,len(groups)-1)

def fisher2(a,b,c,d):
    # Conditional hypergeometric, sum tables at least as unlikely as observed.
    lg=math.lgamma
    def lc(n,k):return lg(n+1)-lg(k+1)-lg(n-k+1)
    row1,col1,col2=a+b,a+c,b+d
    cst=lc(a+b+c+d,row1)
    def lp(k):return lc(col1,k)+lc(col2,row1-k)-cst
    p0=lp(a)
    return min(1.,math.fsum(math.exp(v) for k in range(max(0,row1-col2),min(row1,col1)+1)
                            if (v:=lp(k))<=p0+1.e-9))

def tt(a,b,c,d):
    or_=a*d/(b*c)
    beta=math.log(or_)
    se=math.sqrt(sum(1/k for k in [a,b,c,d]))
    n=a+b+c+d
    exp=[(a+b)*(a+c)/n,(a+b)*(b+d)/n,(c+d)*(a+c)/n,(c+d)*(b+d)/n]
    lr=2*sum(x*math.log(x/e) for x,e in zip([a,b,c,d],exp))
    return {'OR':or_,'CI':[math.exp(beta-Z*se),math.exp(beta+Z*se)],
            'Wald':phi_p(beta/se),'Pearson':factor_pearson([(a,b),(c,d)]),
            'Fisher':fisher2(a,b,c,d),'LR':chi_sf(lr,1)}

def s1(label):
    m=COUNT.fullmatch(label)
    return int(m.group(1).replace(',','')),m.group(2)

def score9_boundary(n,mean_text,sd_text,variance_df):
    """Feasible count at score 9 for integer support 9..12. Closed outer rounding bounds."""
    m0,m1=interval(mean_text); s0,s1=interval(sd_text)
    extremes=[None,None]
    for total in range(math.ceil(n*(m0-9)-1e-9),math.floor(n*(m1-9)+1e-9)+1):
        for q in range(math.ceil(total*total/n+variance_df*s0*s0-1e-9),
                       math.floor(total*total/n+variance_df*s1*s1+1e-9)+1):
            if (q-total)%2: continue
            d=(q-total)//2
            min12=max(0,-((total-2*d)//3))
            max12=min(d//3,n-total+d)
            if min12>max12:continue
            for n12 in set((min12,max12)):
                n11=d-3*n12
                n10=total-2*d+3*n12
                counts=[n-n10-n11-n12,n10,n11,n12]
                assert min(counts)>=0
                if extremes[0] is None or counts[0]<extremes[0][0]: extremes[0]=counts
                if extremes[1] is None or counts[0]>extremes[1][0]: extremes[1]=counts
    assert all(x is not None for x in extremes)
    return {'count_grid_9_10_11_12_at_extrema':extremes,
            'count_9_range':[c[0] for c in extremes]}

def audit(cells):
    reg=cells['regression']
    t1=cells['table1']
    composite=[]
    summary=defaultdict(Counter)
    grp_counts=defaultdict(dict)
    frac=[]
    for x in t1:
        g=x['factor']; level=x['level']
        alln,pos,neg=map(s1,x['cells'])
        assert alln[0]==pos[0]+neg[0],x
        if g=='denominator': den=(alln[0],pos[0],neg[0])
        else: grp_counts[g][level]=(pos[0],neg[0])
        for k,((n,s),d) in enumerate(zip([alln,pos,neg], (den[0],)*3 if g=='denominator' else den)):
            if s and not overlaps(interval(s),[100*n/d,100*n/d]):
                frac.append({'level':level,'column':['total','screen+','screen−'][k],
                             'printed':s,'computed':100*n/d,'n':n,'denominator':d})
    for g,t in grp_counts.items():
        if g!='history':
            assert tuple(map(sum,zip(*t.values()))) == den[1:], g
    for x in reg:
        z=dict(x)
        group=x['factor']; level=x['level']; model=x['stratum']; t=x['table']
        oc=x['or_ci']; o,l,u=map(float,oc); p=x['p']
        wk=wald_bounds(*oc)
        clo,chi=interval(oc[1]),interval(oc[2])
        cs=True if clo[0]>1 or chi[1]<1 else False if clo[1]<1<chi[0] else None
        ps=sig(prob_interval(p))
        flip=cs is not None and ps is not None and cs!=ps
        z['opposite_at_0.05']=flip
        z['ci_excludes_1']=cs
        z['wald_p_rounding_range']=wk
        z['wald_p_mid']=phi_p(2*Z*math.log(o)/math.log(u/l))
        z['p_agrees_with_rounded_wald']=None if wk is None else overlaps(wk,prob_interval(p))
        for tag in [t,t+'/'+model] if t=='2' else [t]:
            counter=summary[tag]
            counter['n']+=1
            counter['opposite_at_0.05']+=flip
            counter['p_below_0.05_but_ci_contains_1']+=flip and ps
            counter['p_above_0.05_but_ci_excludes_1']+=flip and not ps
            counter['rounded_OR_and_CI_Wald_geometry']+=wk is not None
            counter['published_p_matches_Wald_geometry']+=z['p_agrees_with_rounded_wald'] is True
        if t=='2' and model=='crude':
            all_rows=grp_counts[group]
            a,b=all_rows[level]
            if group=='history':
                c,d=den[1]-a,den[2]-b
                om=None
                other=[]
            else:
                first=next(iter(all_rows))
                c,d=all_rows[first]
                om=factor_pearson(list(all_rows.values()))
                other=[(otherlab,tt(a,b,*othercounts)) for otherlab,othercounts in all_rows.items()
                       if otherlab not in [first,level]]
            z['crude_count_table']=[[a,b],[c,d]]
            z['crude_recomputed']=tt(a,b,c,d)
            z['crude_omnibus_pearson']=om
            z['crude_p_matches']=[k for k in ['Wald','Pearson','Fisher','LR']
                                  if overlaps(prob_interval(p),[z['crude_recomputed'][k]]*2)]
            z['crude_other_reference_Wald_matches']=[otherlab for otherlab,ans in other if
                overlaps(prob_interval(p),[ans['Wald']]*2)]
            z['crude_omnibus_matches']=om is not None and overlaps(prob_interval(p),[om]*2)
            z['crude_or_and_both_ci_match']=all(overlaps(interval(a0),[b0]*2) for a0,b0 in
                      zip(oc,[z['crude_recomputed']['OR'],*z['crude_recomputed']['CI']]))
        composite.append(z)
    strata=defaultdict(list)
    for x in composite:
        strata[x['table'],x['stratum']].append(x)
    shifts={}
    for delta in range(-4,5):
        pairs=[(x,a[i+delta]) for a in strata.values() for i,x in enumerate(a)
               if 0<=i+delta<len(a) and x['wald_p_rounding_range'] is not None]
        shifts[delta]={'matched':sum(overlaps(x['wald_p_rounding_range'],prob_interval(y['p']))
                                      for x,y in pairs),'eligible':len(pairs)}
    a=[x for x in composite if x['table']=='2' and x['stratum']=='crude']
    crude={key:sum((bool(row[key]) for row in a)) for key in
           ['crude_p_matches','crude_or_and_both_ci_match','crude_omnibus_matches',
            'crude_other_reference_Wald_matches']}
    crude['rows']=len(a)
    crude['print_matches_exact_Wald']=sum('Wald'in row['crude_p_matches'] for row in a)
    swaps=[]
    for x in a:
        peer=next((q for q in composite if all(q[k]==x[k] for k in ['table','factor','level'])
                   and q['stratum']=='adjusted'),None)
        if peer and peer['wald_p_rounding_range'] is not None and x['wald_p_rounding_range'] is not None:
            swaps.append([x['level'],overlaps(prob_interval(peer['p']),x['wald_p_rounding_range']),
                          overlaps(prob_interval(x['p']),peer['wald_p_rounding_range'])])
    steps=[27994,27511,24854,24055]
    removals=[[93,249,141],[791,313,211,493,849],[157,314,328]]
    assert [sum(r) for r in removals]==[a-b for a,b in zip(steps,steps[1:])]
    boundary={k:score9_boundary(den[2],'9.60','0.81',df)
              for k,df in [('sample_sd',den[2]-1),('population_sd',den[2])]}
    for item in boundary.values():
        item['if_9_score_added_percent']=[100*(den[1]+v)/den[0] for v in item['count_9_range']]
    return {'source_main_n_total_pos_neg':den,'score9_threshold_counterfactual':boundary,
            'screen_positive_percent':100*den[1]/den[0],
            'source_figure2_nodes':steps,'source_figure2_exclusion_components':removals,
            'figure2_missing_qc_only_sensitivity_percent':[100*den[1]/steps[-2],100*(den[1]+799)/steps[-2]],
            'table1_percentage_discrepancies':frac,
            'grouped_totals_n_total_pos_neg':{g:{k:[a+b,a,b] for k,(a,b) in t.items()}
                                             for g,t in grp_counts.items()},
            'summary':dict(summary),'total_all_reported_OR_CI_P_rows':len(reg),
            'opposite_total':sum(x['opposite_at_0.05'] for x in composite),
            'global_shift_by_number_of_reported_coefficients':shifts,
            'main_crude_vs_adjusted_reverse_P_columns':{'comparisons':len(swaps)*2,
               'would_match_after_full_swap':sum(a+b for _,a,b in swaps)},
            'crude_table1_count_controls':crude,'rows':composite}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--capture',nargs=2,metavar=('JATS_XML','SUPPLEMENT_DOCX'))
    ap.add_argument('--verify-from',nargs=2,metavar=('JATS_XML','SUPPLEMENT_DOCX'))
    args=ap.parse_args()
    if args.capture:
        out=load_sources(*args.capture)
    else:
        cells=json.loads((HERE/'he-cells.json').read_text())
        if args.verify_from:
            assert cells==load_sources(*args.verify_from),'source cells vary'
        out=audit(cells)
    print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))

if __name__=='__main__':main()
