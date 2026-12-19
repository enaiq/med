#!/usr/bin/env python3
"""Audit published aggregate table/dose labels and recompute the stated forest models."""
from pathlib import Path
from html.parser import HTMLParser
from decimal import Decimal,ROUND_HALF_UP
import argparse,hashlib,html,itertools,json,math,re,subprocess,unicodedata
import xml.etree.ElementTree as ET
here=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
a=p.parse_args()
d=json.loads((here/'source-values.json').read_text())
f=d['li_figure3'];g=d['li_figure4']; j=d['ef14']

def rnd(x,digits=2):
    return float(Decimal(str(x)).quantize(Decimal('1').scaleb(-digits),rounding=ROUND_HALF_UP))
def pool(vals,vars_,random=False,log=False):
    k=len(vals)
    ws=[1/v for v in vars_]
    mu=sum(w*x for w,x in zip(ws,vals))/sum(ws)
    q=sum(w*(v-mu)**2 for w,v in zip(ws,vals))
    c=sum(ws)-sum(w*w for w in ws)/sum(ws)
    t=max(0,(q-(k-1))/c) if random else 0
    w=[1/(v+t) for v in vars_]
    p=sum(a*b for a,b in zip(w,vals))/sum(w)
    s=math.sqrt(1/sum(w))
    ci=[p,p-1.96*s,p+1.96*s]
    return {'estimate_and_CI':[math.exp(x) for x in ci] if log else ci,
            'weights_percent':[100*x/sum(w) for x in w],'tau2':t,'Q':q,'z':p/s,
            'I2_percent':100*max(0,(q-k+1)/q),
            'two_sided_wald_p':math.erfc(abs(p/s)/math.sqrt(2))}
md=[]; vv=[]
for row in f['rows']:
    m1,s1,n1=row['left'];m2,s2,n2=row['right']
    md.append(m1-m2); vv.append(s1*s1/n1+s2*s2/n2)
r=pool(md,vv,random=True)
assert [rnd(x) for x in r['estimate_and_CI']]==f['printed_graph']
def logci(z,sd):return [math.exp(x) for x in [z,z-1.96*sd,z+1.96*sd]]
lc=[x['loghr'] for x in g['rows']]; se=[x['se'] for x in g['rows']]
pool4=pool(lc,[x*x for x in se],log=True)
assert [rnd(x) for x in pool4['estimate_and_CI']]==g['printed_pool']
mh,ml,mu=g['mrugala_source_hr'];s0=(math.log(mu)-math.log(ml))/3.92
assert [rnd(math.log(mh)),rnd(s0)]==[lc[0],se[0]]
sh,sl,su=g['stupp_source_hr'];s1=(math.log(su)-math.log(sl))/3.92
# Conditional sensitivity: interpret the first two printed rows as a label exchange,
# then replace the EF-14 point and the independent registry row with their published HR/CI.
sw=pool([lc[1],math.log(mh),math.log(sh)],[se[1]**2,s0**2,s1**2],log=True)
ret=[v for v in range(max(x[2] for x in j['safety_rows']),j['arm_randomized'][1]+1) if all(rnd(100*x[2]/v,0)==x[3] for x in j['safety_rows'])]
assert all(rnd(100*x[0]/j['jama_safety_header'][0],0)==x[1] for x in j['safety_rows'])
assert j['jama_safety_header'][1] not in ret
true=j['jama_figure1_safety_populations'][1]
assert true in ret and all(rnd(100*x[2]/true,0)==x[3] for x in j['safety_rows'])
wrong=[i+1 for i,x in enumerate(j['safety_rows']) if rnd(100*x[2]/j['jama_safety_header'][1],0)!=x[3]]
def pe(u,v,m,n):
    w=(u+v)/(m+n)
    return math.erfc(abs(u/m-v/n)/math.sqrt(2*w*(1-w)*(1/m+1/n)))
def wald_centers(ci):
    return [math.sqrt(x*y) for x,y in zip((ci[0]-.005,ci[0]+.005),(ci[1]-.005,ci[1]+.005))]
res={'li_fig3':{'rows_MD':md,'study_var':vv,'figure_reproduced_random':r,'fixed_from_same_rows':pool(md,vv),
                'steroid_arm_row_entries':sum(r['left'][2]+r['right'][2] for r in f['rows']),
                'distinct_EF11_trial_arm':f['wong14_source']['ef11_arm_n'],
                'wrong_2014_cell_group_counts':f['wong14_source']['group_n'],
                'wong15_high_n_table_and_original':[f['li_table1_wong15_counts'][1],f['wong15_source']['group_n'][1]]},
     'li_fig4':{'printed_inputs_reconstructed':pool4,'registry_logHR_SE':[math.log(mh),s0],
                'fixed_model_from_possible_relabel_and_source_inputs':sw,'possible_relabelled_fig4_lines': [g['rows'][1]['printed_hr'],g['mrugala_source_hr'],g['stupp_source_hr']],
                'registry_usage_coverage_pct':100*g['mrugala_registry_and_usage'][1]/g['mrugala_registry_and_usage'][0]},
     'ef14':{'safety_control_denominator_options':ret,'safety_fail_rows_under_229':wrong,'any_ae_control_under_229_pct':100*94/229,
             'safety_figure1_control_and_recomputed_percent':[true,100*94/true],'unadjusted_pearson_figure1':pe(218,94,456,true),'unadjusted_pearson_229':pe(218,94,456,229),'unadjusted_pearson_for_candidate_denoms':[pe(218,94,456,v) for v in ret],
             'age65_log_Wald_center_fig4_caption_range_if_rounded':wald_centers(j['age65_fig4_citation_ci']),
             'age65_log_Wald_center_body_range_if_rounded':wald_centers(j['age65_main_ci']),
             'random_all':sum(j['arm_randomized']),'nested_interim_itt_pp':[sum(j['phase_interim']),sum(j['phase_interim_pp'])]}}
class Parser(HTMLParser):
    def __init__(self,s):
        self.obs=[];super().__init__();self.feed(s)
    def handle_data(self,d):self.obs.append(d)
def norm(s):
    s=unicodedata.normalize('NFKC',html.unescape(s)).casefold().replace('\ue010','.').replace('\ue011','-')
    return re.sub(r'[\s\u200b\u0007\u00ad]+','',s).replace('−','-').replace('–','-').replace('‐','-')
if a.raw_dir:
    raw=a.raw_dir
    val=json.loads((here/'sources.json').read_text())
    log={}
    for z in val['pinned']:
        f=raw/z['file']; b=f.read_bytes();assert hashlib.sha256(b).hexdigest()==z['sha256'],f.name
        if z['type']=='pdf':
            ran=z.get('range')
            args=['pdftotext','-layout']
            if ran:
                args+=['-f',str(ran[0]),'-l',str(ran[1])]
            s=subprocess.check_output(args+[str(f),'-'],text=True)
        elif z['type']=='xml':
            s=' '.join(ET.fromstring(b).itertext())
        elif z['type']=='json':
            u=json.loads(b)
            s=json.dumps(u,ensure_ascii=False)
        elif z['type'] in ('jpeg','png'):
            assert (b[:3]==b'\xff\xd8\xff' if z['type']=='jpeg' else b[:8]==b'\x89PNG\r\n\x1a\n')
            log[f.name]='original figure byte-identical'
            continue
        else:
            s=' '.join(Parser(b.decode('utf8',errors='replace')).obs)
        missing=[v for v in z['anchors'] if norm(v) not in norm(s)]
        assert not missing,(f.name,missing)
        log[f.name]=len(z['anchors'])
    f=raw/'li.pdf'
    listing=subprocess.check_output(['pdfimages','-list','-f','5','-l','6',str(f)],text=True)
    cells=[line.split() for line in listing.splitlines()[2:]]
    pts=[[int(c[0]),int(c[3]),int(c[4])] for c in cells if len(c)>5 and c[2]=='image' and c[3]=='1946']
    assert pts==[[5,1946,386],[6,1946,331]],pts
    twin=raw/'li-dnb.pdf'
    if twin.exists():assert twin.read_bytes()==f.read_bytes()
    log['Li Fig3/4 PDF original embedded images']=pts
    res['raw_checks']=log
print(json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2))
