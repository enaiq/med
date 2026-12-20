#!/usr/bin/env python3
"""Test recorded study fields and reproduce aggregate tabular calculations without patient records."""
import argparse,hashlib,html,json,math,re,subprocess,unicodedata
from pathlib import Path
from xml.etree import ElementTree as ET
HERE=Path(__file__).resolve().parent
V=json.loads((HERE/'source-values.json').read_text())
def norm(s):
    t=unicodedata.normalize('NFKC',s).casefold()
    for c in '−‐–—':t=t.replace(c,'-')
    return re.sub(r'\s+',' ',t).strip()
def pc(x,n):return 100*x/n
def bx(x,n,p):
    return math.comb(n,x)*p**x*(1-p)**(n-x)
def two_pearson(x,n,p):
    return math.erfc(abs(x-n*p)/math.sqrt(2*n*p*(1-p)))
def yates(a,n,b,m):
    t=n+m;v=a+b
    diff=abs(a*(m-b)-b*(n-a))
    q=t*max(0,diff-t/2)**2/(n*m*v*(t-v))
    return math.erfc(math.sqrt(q/2))
def cpexact(x,n,level=.90):
    alpha=(1-level)/2
    def root(fun, increasing):
        lo,hi=0.,1.
        for _ in range(56):
            m=(lo+hi)/2
            if (fun(m)<alpha)==increasing:lo=m
            else:hi=m
        return (lo+hi)/2
    lower=root(lambda p:sum(bx(i,n,p) for i in range(x,n+1)),True) if x else 0.
    upper=root(lambda p:sum(bx(i,n,p) for i in range(x+1)),False) if x<n else 1.
    return [100*lower,100*upper]
def interval_diff(a,n,b,m,z=1.96):
    p,q=a/n,b/m
    eps=z*math.sqrt(p*(1-p)/n+q*(1-q)/m)
    return [100*t for t in [p-q,p-q-eps,p-q+eps]]
def results():
    A=V['GeparOLA'];B=V['OlympiA']; r=A['rows']
    rows={}
    for f in r:
      zz=r[f]; a,b=zz['responders']; n,m=zz['n']
      pv=yates(a,n,b,m)
      assert round(pv,3)==zz['yates_p_to_3dp'],(f,pv)
      rows[f]={'pCR_pct':[pc(a,n),pc(b,m)],'CI_90_exact_pct':[cpexact(a,n),cpexact(b,m)],'Yates_P':pv}
    a,b=r['overall']['responders']; n,m=r['overall']['n']; h=A['one_arm_null_pCR']
    pri=two_pearson(a,n,h)
    assert round(pri,3)==A['reported_primary_p_to_3dp']
    assert [[round(d,1) for d in c] for c in rows['overall']['CI_90_exact_pct']]==A['published_overall_pCR_CIs_pct_90']
    assert round(A['one_arm_design_pCR']-h,2)==.15
    candidates=[]
    for k in range(r['cN_positive']['responders'][1],m+1):
       aa,bb=r['cN_positive']['responders']; nn=r['cN_positive']['n'][0]
       i=cpexact(bb,k)
       if round(pc(bb,k),1)==50.0 and [round(v,1) for v in i]==A['published_cN_pos_control_pCR_CI_pct_90'] and round(yates(aa,nn,bb,k),3)==r['cN_positive']['yates_p_to_3dp'] and nn+k==A['cN_positive_total']:
         candidates.append({'control_n':k,'arms_total':nn+k,'P':yates(aa,nn,bb,k),'exact_90_pct':i})
    assert [x['control_n'] for x in candidates]==[16]
    return {'GeparOLA':{'counts_by_unit':{k:A[k] for k in ['randomized','mITT_at_least_one_dose','per_protocol','surgery']},
      'primary_one_group_chisq_two_sided_P':pri,'primary_one_group_exact_right_tail':sum(bx(i,n,h) for i in range(a,n+1)),
      'pCR_rows':rows,'conditional_post_hoc_two_arm_Wald_95_for_difference_pp':interval_diff(a,n,b,m),
      'design_assumption_minus_one_arm_null_pp':100*(A['one_arm_design_pCR']-h),
      'unique_cN_positive_integer_candidate':candidates,
      'cN_positive_control_13_counterfactual':{'pCR_pct':pc(8,13),'P':yates(5,17,8,13),'exact90_pct':cpexact(8,13),'total_n':17+13}},
      'OlympiA_registry':{'study':B['registration'],'overall_enrollment_field':B['portal_total_enrollment'],'randomized_flow':B['randomized'],
         'confidence_levels_iDFS_DDFS_OS':B['registered_CI_level_by_early_endpoint'],'hazard_ratios_iDFS_DDFS_OS':B['registered_parameter_by_early_endpoint']},
      'comparator_provenance':{'OlympiA_4y_iDFS_OS':[B['second_interim_4y_iDFS_pct'],B['second_interim_4y_OS_pct']],
         'GeparOLA_4y_iDFS_OS':[A['four_year_iDFS_pct'],A['four_year_OS_pct']],
         'OlympiA_6y_iDFS_DDFS_OS':[B['third_interim_6y_iDFS_pct'],B['third_interim_6y_DDFS_pct'],B['third_interim_6y_OS_pct']]}}
def registries(dp):
    G=json.loads((dp/'gepar.json').read_text())['protocolSection']
    A=json.loads((dp/'olympia.json').read_text()); Q=A['protocolSection']; R=A['resultsSection']
    tr=V['OlympiA']; gp=V['GeparOLA']
    assert G['identificationModule']['nctId']==gp['registration']
    assert G['designModule']['enrollmentInfo']['count']==sum(gp['randomized'])
    assert G['outcomesModule']['primaryOutcomes'][0]['measure']=='response by pCR =ypT0/is ypN0'
    assert Q['identificationModule']['nctId']==tr['registration']
    assert Q['designModule']['enrollmentInfo']['count']==tr['portal_total_enrollment']
    f=R['participantFlowModule']['periods'][0]['milestones'][0]
    assert f['type']=='STARTED' and [int(z['numSubjects']) for z in f['achievements']]==tr['randomized']
    a=[w['analyses'][0] for w in R['outcomeMeasuresModule']['outcomeMeasures'][:3]]
    assert [float(w['paramValue']) for w in a]==tr['registered_parameter_by_early_endpoint']
    assert [float(w['ciPctValue']) for w in a]==tr['registered_CI_level_by_early_endpoint']
    p=A['documentSection']['largeDocumentModule']['largeDocs'][0]
    assert p['filename']=='Prot_SAP_000.pdf' and p['hasProtocol'] and p['hasSap']
    return [G['identificationModule']['nctId'],Q['identificationModule']['nctId']]
def sourcecheck(dp):
    meta=json.loads((HERE/'sources.json').read_text()); rs={}; problems=[]
    for a in meta['frozen']:
       f=dp/a['file']; raw=f.read_bytes();sha=hashlib.sha256(raw).hexdigest()
       assert sha==a['sha256'],f
       fr=a['format'];page=a.get('page')
       if fr=='pdf':
          assert raw.startswith(b'%PDF')
          ca=['pdftotext','-raw']
          if page: ca+=['-f',str(page),'-l',str(page)]
          s=subprocess.run(ca+[str(f),'-'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout.decode()
       elif fr=='html':
          h=raw.decode()
          physical_metadata=' '.join(re.findall(r'<meta\b[^>]*\bcontent="([^"]*)"',h))
          s=html.unescape(re.sub(r'<[^>]*>',' ',h)+' '+physical_metadata)
       elif fr=='jats':
          s=' '.join(''.join(x.itertext()) for x in ET.fromstring(raw).iter() if x.tag in ('p','article-id','caption','article-title'))
       else:s=raw.decode()
       s=norm(s)
       missing=[b for b in a['anchors'] if norm(b) not in s]
       regex=[b for b in a.get('patterns',[]) if not re.search(b,s)]
       if missing or regex:problems.append([f.name,page,missing,regex])
       rs[f.name+(f':p{page}' if page else '')]={'sha256':sha,'anchors':len(a['anchors'])+len(a.get('patterns',[]))}
    assert not problems,problems
    return {'artifacts':rs,'verified_registries':registries(dp)}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    u=results()
    if a.raw_dir: u['raw_checks']=sourcecheck(a.raw_dir)
    print(json.dumps(u,ensure_ascii=False,indent=2))
