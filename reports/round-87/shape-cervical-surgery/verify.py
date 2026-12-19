#!/usr/bin/env python3
"""Reproduce public aggregate checks in the SHAPE/ConCerv audit."""
import argparse, hashlib, html, itertools, json, math, re, subprocess, unicodedata
import xml.etree.ElementTree as ET
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist
from html.parser import HTMLParser

base=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
args=p.parse_args()
d=json.loads((base/'source-values.json').read_text())
pub=d['publication']
g=d['group_order']
v=d['fig1_native']
rc=dict(zip(g,pub['fig1_3year_recurrence_percent']))
def quant(x,t):
    return float(Decimal(str(x)).quantize(Decimal(t),rounding=ROUND_HALF_UP))
def fisher(a,b,m,n):
    total=a+b
    weights=[math.comb(m,i)*math.comb(n,total-i) for i in range(max(0,total-n),min(m,total)+1)]
    obs=math.comb(m,a)*math.comb(n,b)
    return sum(w for w in weights if w<=obs)/math.comb(m+n,total)

res={}
res['guidelines']={y:{'printed':a['printed_percentage'],'expected_as_stated_order':[quant(rc[k],'0.1') for k in a['printed_order']],
    'corrected_simple_minus_radical_pp':rc['simple']-rc['radical'],'textual_simple_minus_radical_pp':a['printed_percentage'][1]-a['printed_percentage'][0]}
    for y,a in d['guidelines'].items()}
r=d['registration']; pr=r['primary_percent_by_original_id']; ss=r['secondary_prfs_percent_by_original_id']
comp={k:quant(100-x,'0.1') for k,x in pr.items()}
assert list(comp.values())==list(ss.values())[::-1]
assert comp!=ss
res['registration']={'arm_labels':r['og_labels'],'primary_pct':pr,'expected_prfs_pct':comp,'printed_prfs_pct':ss,
    'prfs_difference_simple_minus_radical_expected_vs_registry_pp':[round(comp['OG001']-comp['OG000'],6),round(ss['OG001']-ss['OG000'],6)]}
j=d['jgo']
assert j['prose_pelvic_hr']==pub['table3_pelvic_hr']['per_protocol']
assert j['table1_pelvic_hr']==pub['table3_pelvic_hr']['itt']
res['jgo']=j
c=d['concerv']
res['concerv']={'clinical_groups':c['treated_groups'],'recurrence_subsets':c['denom_recurrence'],'excluded_after_group_assignment':[x-y for x,y in zip(c['treated_groups'],c['denom_recurrence'])],'recomputed_percent':[100*x/y for x,y in zip(c['events_recurrence'],c['denom_recurrence'])],'1_over_treated_fertility_group_percent':100/44,'1_over_other_group_percent':100/40}
res['figure']={}; named_axes={}
for i,k in enumerate(g):
    risk=pub['fig1_at_risk'][i]
    rr=rc[k]
    included=[z for z in v[k] if z[0]<v['year3_x']]
    span=v['baseline_y']-v['one_percent_y']
    direct=(v['baseline_y']-included[-1][2])/span
    assert quant(direct,'0.01')==rr
    n_cont=[(100*span-(v['baseline_y']-a))/(a-b) for _,a,b in included]
    interval_feasible=[e for e in range(risk[0]-risk[3]+1)
        if 100*e/risk[0]<rr+0.005 and 100*e/(risk[3]+e)>=rr-0.005]
    assert interval_feasible==[len(included)]
    cand=[]
    for seq in itertools.product(*(range(round(x)-1,round(x)+2) for x in n_cont)):
        if any(a<=b for a,b in zip(seq,seq[1:])) or seq[0]>risk[0] or seq[-1]<=risk[3]:continue
        surv=math.prod(1-1/m for m in seq)
        pt=100*(1-surv)
        if quant(pt,'0.01')!=rr: continue
        var=100**2*surv**2*sum(1/(m*(m-1)) for m in seq)
        score=sum((x-y)**2 for x,y in zip(seq,n_cont))
        cand.append((score,seq,pt,var))
    cand.sort()
    _,seq,pt,var=cand[0]
    named_axes[k]=(pt,var)
    res['figure'][k]={'steps_3years':len(included),'steps_total':len(v[k]),'time_range_first_last_years':[
        (x-v['origin_x'])*10/(v['year10_x']-v['origin_x']) for x in (v[k][0][0],v[k][-1][0])],
        'independent_event_count_bounds':interval_feasible,'coordinate_read_percent':direct,
        'selected_nearest_monotone_risk_sequence':seq,'candidate_sequences_in_pm1_search':len(cand),
        'greenwood_candidate_rec_pct':pt,'greenwood_candidate_se_pp':math.sqrt(var)}
diff=named_axes['simple'][0]-named_axes['radical'][0]
se=math.sqrt(sum(x[1] for x in named_axes.values()))
z=NormalDist().inv_cdf(0.95)
res['figure']['greenwood_diff_and_90_ci_pp']=[diff,diff-z*se,diff+z*se]
assert [quant(x,'0.01') for x in res['figure']['greenwood_diff_and_90_ci_pp']]==pub['printed_difference_ci90_pp']
res['figure']['distance_to_noninferiority_margin_pp']=pub['noninferiority_margin_pp']-pub['printed_difference_ci90_pp'][2]
t={};m,n=pub['as_treated']
for name,a,b,v1,v2,par in d['table4_rows']:
    fp=fisher(a,b,m,n)
    precision='0.001' if len(par)>4 else '0.01'
    matches=fp<float(par[1:]) if par.startswith('<') else quant(fp,precision)==float(par)
    t[name]=[quant(100*a/m,'0.1'),quant(100*b/n,'0.1'),fp,matches]
    assert t[name][:2]==[v1,v2]
res['table4']={'rows':t,'printed_percent_match_cells':len(t)*2,'printed_fisher_match_rows':sum(x[3] for x in t.values())}

class HTML(HTMLParser):
    def __init__(self,s):
        super().__init__();self.o=[];self.feed(s)
    def handle_data(self,s):
        self.o.append(s)
def norm(x):
    return re.sub(r'[\s\u0007\u200b\u00ad]+','',''.join(unicodedata.normalize('NFKC',html.unescape(x)).casefold())).replace('−','-').replace('–','-')
if args.raw_dir:
    check={}
    for s in json.loads((base/'sources.json').read_text())['pinned']:
        fn=args.raw_dir/s['file'];b=fn.read_bytes()
        assert hashlib.sha256(b).hexdigest()==s['sha256'],fn.name
        t=s['type']
        if t=='pdf':
            cmd=['pdftotext','-layout']
            if 'range' in s:
                cmd+=['-f',str(s['range'][0]),'-l',str(s['range'][1])]
            body=subprocess.check_output(cmd+[str(fn),'-'],text=True)
        elif t=='xml':
            body=' '.join(ET.fromstring(b).itertext())
        elif t=='json':
            j=json.loads(b)
            if fn.name=='shape-asco.json':
                body=' '.join(HTML(j['message']['abstract']).o)
            else:
                status=j['protocolSection']['statusModule']['lastUpdatePostDateStruct']
                assert status['date']==r['last_posted']
                o=j['resultsSection']['outcomeMeasuresModule']['outcomeMeasures']
                for registry,outcome in ((pr,o[0]),(ss,o[1])):
                    assert outcome['timeFrame']=='3 years'
                    assert all(r['og_labels'][x['id']]==x['title'].split()[0].lower() for x in outcome['groups'])
                    assert {x['groupId']:float(x['value']) for x in outcome['classes'][0]['categories'][0]['measurements']}==registry
                assert o[1]['analyses'][0]['paramValue']=='1.12'
                body=json.dumps(j,ensure_ascii=False)
        else:
            body=' '.join(HTML(b.decode('utf-8')).o)
        bad=[x for x in s['anchors'] if norm(x) not in norm(body)]
        assert not bad,(fn.name,bad)
        check[fn.name]=len(s['anchors'])
    try:
        import fitz
    except ImportError:
        check['optional_fitz_coordinate_read']='PyMuPDF unavailable'
    else:
        f=fitz.open(args.raw_dir/'shape-main.pdf')
        dr=f[v['pdf_page']-1].get_drawings()
        paths=[a for a in dr if a['color'] and len(a['items'])>250 and 280<a['rect'].y0<370]
        assert len(paths)==2
        paths.sort(key=lambda a:a['color'][0])
        for k,a in zip(g,paths):
            coords=[]
            for w in a['items']:
                if w[0]=='l':
                    _,p1,p2=w
                    if abs(p1.x-p2.x)<.002 and p1.y-p2.y>.05:
                        coords.append([p1.x,p1.y,p2.y])
            assert len(coords)==len(v[k])
            assert max(abs(x-y) for a,b in zip(coords,v[k]) for x,y in zip(a,b))<0.001
        check['optional_fitz_coordinate_read']=sum(len(v[k]) for k in g)
    res['raw_checks']=check
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
