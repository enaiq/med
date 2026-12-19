#!/usr/bin/env python3
"""Fetch the public GEO records and reproduce the R8 breast-cancer cohort audit.

Python 3.10+, numpy, scipy. Standard output is JSON except --crosswalk (CSV).
python verify.py [--raw] [--verify-publications]
python verify.py --crosswalk > sample-crosswalk.csv
python verify.py --meta-only
Raw verification fetches six complete CEL.gz files (about 22 MB compressed).
Cox estimates are per unit of source expression, without clinical adjustment.
"""
import argparse
from collections import Counter
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import chi2, norm, t as student_t

import concurrent.futures as cf
import csv, gzip, hashlib, io, json, time
import urllib.request as u
def get(url):
 for i in range(5):
  try:
   with u.urlopen(u.Request(url,headers={'User-Agent':'auditing public GEO accession/1.0'}),timeout=18) as r:return r.read()
  except Exception:
   if i==4:raise
   time.sleep(0.4+i*.3)
def sha(b):return hashlib.sha256(b).hexdigest()
def mu(a):
 geo=a.split('-')[0]
 return f'https://ftp.ncbi.nlm.nih.gov/geo/series/{geo[:-3]}nnn/{geo}/matrix/{a}_series_matrix.txt.gz'
def matrix(a):
 b=get(mu(a)); rows={}; ex={}; after=False
 for r in csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)),encoding='utf-8'), delimiter='\t'):
  if not r:continue
  k=r[0]
  if k=='!series_matrix_table_end':break
  if after and k!='ID_REF':ex[k]=r[1:]
  if k=='!series_matrix_table_begin':after=True
  if k.startswith('!Sample_') or k.startswith('!Series_'): rows.setdefault(k,[]).append(r[1:])
 return rows,ex,sha(b)
def su(a):
 return f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}&targ=self&form=text&view=full'

A='GSE3494-GPL96'; B='GSE4922-GPL96'
C='GSE1378'; D='GSE1379'
FILE_A=su('GSE3494')
FILE_B='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4922/suppl/GSE4922_Clinical_file_for_both_Uppsala_Singapore_Samples.txt'
def a_clin(b):
 s=b.decode('utf-8').split('!series_table_begin = Clinicopathological variables of the Uppsala cohort',1)[1].split('!series_table_end',1)[0].strip()
 return {r[0]:r for r in list(csv.reader(io.StringIO(s),delimiter='\t'))[1:]}
def clin_b(b):
 d0=list(csv.reader(io.StringIO(b.decode('utf-8')),delimiter='\t'))
 return {r[2]:r for r in d0[1:] if len(r)>=17 and r[1]=='Uppsala'}
def ma(m):
 out={}
 for j,d in enumerate(next(x for x in m['!Sample_description'] if x[0].startswith('Clinical information:'))):
  payload=dict(z.split('=',1) for z in d.split(':',1)[1].strip().split(';') if '=' in z)
  out[payload['Sample.ID']]=(j,payload)
 return out
def cox(tt,event,v,ties="efron"):
 t,e,x=(np.asarray(y) for y in (tt,event,v)); x=x-x.mean()
 times=np.unique(t[e==1]); groups=[(t>=q,(t==q)&(e==1)) for q in times]
 def score(bet,info=False):
  wx=np.exp(bet*x);u=0.;i=0.
  for ix,jx in groups:
   d=jx.sum(); f=np.arange(d)/d if ties=="efron" else np.zeros(d)
   risk=wx[ix]; re=wx[jx]; sx0=risk.sum()-f*re.sum()
   gr=(risk@x[ix]-f*(re@x[jx]))/sx0
   u+=x[jx].sum()-gr.sum()
   if info:i+=sum((risk@(x[ix]**2)-f*(re@(x[jx]**2)))/sx0-gr**2)
  return i if info else u
 z=brentq(score,-50,50); s=score(z,True)**-.5
 return [len(t),int(sum(e)),z,float(s),float(np.exp(z)),float(np.exp(z-1.96*s)),float(np.exp(z+1.96*s)),float(2*ndtr(-abs(z/s)))]
def numbers(z):return list(map(lambda r: list(map(float,r)),zip(*z)))

ACCS = [A, B, C, D]
MA_QPRT_PROBE = '6917'   # Original GPL1223 entry (NM_014298)
QPRT_AFFY = '204044_at'  # Publisher Fig. 2A–C
CDK7_AFFY = '211297_s_at'  # TCR Table 1
FOREST = {
    # Two distinct displayed GSE2990 lines; suffixes disambiguate the rows only.
    "2E": [["E-TABM-158",0,0.200444],
    ["GSE12276",0.26,0.080191],
    ["GSE1378",0.49,0.15041],
    ["GSE1379",0.54,0.151503],
    ["GSE1456",0.35,0.157729],
    ["GSE2990 A",0.14,0.193993],
    ["GSE2990 B",-0.19,0.181184],
    ["GSE42568",-0.15989391,0.12763871],
    ["GSE6532",0.11,0.149262],
    ["GSE7390",0.11,0.068128],
    ["GSE9195",0.18,0.226353]],
    "2F": [["E-TABM-158",-0.1,0.236419],
    ["GSE12093",0.3083723,0.2436599],
    ["GSE1456",0.38,0.186636],
    ["GSE21653",-0.17204947,0.09892259],
    ["GSE31519",0.18344068,0.19027386],
    ["GSE3494",0.25,0.118016],
    ["GSE41994",0.41675697,0.11924005],
    ["GSE45255",0.95771262,0.44574635],
    ["GSE4922",0.19,0.094787],
    ["GSE7378",0.13,0.343553],
    ["GSE7849",0.35,0.368894],
    ["TCGA 2015",0.19038773,0.09344431]],
}
RAW_PAIRS = [
    ('GSM79114', 'GSM110625', '1c358d48bd177e9d3f1eb2b4083b082bf32dc7650b61879b29c82b0445be3092'),
    ('GSM79238', 'GSM110748', '7125f9ee273dd2738142bf98b87ee971dd82223780246749b8f271468ba1f70a'),
    ('GSM79364', 'GSM110873', 'e2d90afb4e79eb3f6d0c4df54a7690bad8476a7ad6ad5b96b2a8c97d0502d458'),
]
FIGURES = {
    "qprt_figure2": (
        'https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41598-023-42566-4/MediaObjects/41598_2023_42566_Fig2_HTML.png',
        'fcf874ce40997cc15b76046e172cb9e209d66a3a568d6cb8724c3e4ecd51b938'),
    "qprt_xml": (
        'https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC10507026.1/PMC10507026.1.xml',
        '4c105b05096b5dd029349e50b182d731bd0c1c3e7e36a10db698c51ef90f01ff'),
    "cdk7_xml": (
        'https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC8799258.1/PMC8799258.1.xml',
        '31271b95d27bca033218b87f4ae420006f0c9d219a5142c67cd5522da0cc9ce2'),
    "cdk7_figure4": (
        'https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC8799258.1/tcr-10-02-669-f4.jpg',
        'ee8ca94c1520a709427cdc2550a4bbb511366280ef70ecf23cf9efd7bbda5194'),
    "immune_xml": (
       'https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC5602680.1/PMC5602680.1.xml',
       'efc5002cab5c5fbab56981b1c83b64346156c521a793c112e45ee4ea2090b28f'),
}


def meta(rows):
    n = len(rows)
    b = np.asarray([r[1] for r in rows], dtype=float)
    var = np.asarray([r[2] ** 2 for r in rows], dtype=float)
    w = 1 / var
    mm = np.average(b, weights=w)
    q = float(np.sum(w * (b - mm) ** 2))
    df = n - 1
    i2 = max(0., (q-df)/q)
    tau2 = max(0., (q-df)/(sum(w)-sum(w*w)/sum(w)))
    re = 1/(var+tau2)
    est = np.average(b, weights=re)
    se = sum(re)**-.5
    hk_se = se*np.sqrt(np.sum(re*(b-est)**2)/df)
    crit = student_t.ppf(.975,df)
    return {
        "n_rows": n, "Q": q, "Q_p": float(chi2.sf(q, df)), "I2_fraction": i2,
        "tau2_DL": float(tau2), "HR": float(np.exp(est)),
        "normal_CI95": np.exp([est-1.96*se, est+1.96*se]).tolist(),
        "normal_P": float(2*norm.sf(abs(est/se))),
        "Hartung_Knapp_t_CI95": np.exp([est-crit*hk_se, est+crit*hk_se]).tolist(),
        "Hartung_Knapp_P": float(2*student_t.sf(abs(est/hk_se),df)),
        "weights_fraction": {row[0]: float(v/sum(re)) for row, v in zip(rows, re)},
    }


def forest():
    r = {}
    for panel, first, second in [('2E','GSE1378','GSE1379'),('2F','GSE3494','GSE4922')]:
        r[panel] = {"displayed_rows": FOREST[panel], "scenarios": {}}
        for name, exclusions in [('as_printed',[]),('omit_'+first,[first]),('omit_'+second,[second]),('leave_out_whole_cluster',[first,second])]:
            rows = [z for z in FOREST[panel] if z[0] not in exclusions]
            r[panel]["scenarios"][name] = meta(rows)
    return r


def numeric(r, ti, ej):
    try:
        return float(r[ti]) >= 0 and float(r[ej]) in (0,1)
    except (ValueError, IndexError):
        return False


def cox_summary(records):
    ts,es,xs = numbers(records)
    nn,events,beta,se,hr,low,hi,p = cox(ts,es,xs)
    return dict(n=nn,events=events,logHR=beta,SE=se,HR=hr,CI95=[low,hi],Wald_P=p)


def cel_url(g):
    return f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/{g}.CEL.gz'


def raw_one(p):
    a,b,want = p
    ar,br = get(cel_url(a)),get(cel_url(b))
    ua,ub = gzip.decompress(ar),gzip.decompress(br)
    assert ua == ub and sha(ua) == want
    return dict(gsm_left=a,gsm_right=b,compressed_bytes=[len(ar),len(br)],
                compressed_sha256=[sha(ar),sha(br)],decoded_bytes=len(ua),
                decoded_sha256=sha(ua),decoded_identical=True)


def publications():
    def check(z):
        k,(url,expected)=z
        b=get(url)
        assert sha(b)==expected,(k,sha(b),expected)
        return k,dict(url=url,bytes=len(b),sha256=sha(b))
    with cf.ThreadPoolExecutor(7) as p:
        return dict(p.map(check,FIGURES.items()))


def keys_m(mat, transform):
    arr = mat['!Sample_title'][0]
    ids = [transform(t) for t in arr]
    assert len(set(ids))==len(ids)
    return dict(zip(ids, range(len(ids))))


def verify():
    with cf.ThreadPoolExecutor(7) as p:
        mm = {a:p.submit(matrix,a) for a in ACCS}
        ca,cb,gpl = [p.submit(get,q) for q in (FILE_A, FILE_B, su('GPL1223'))]
        ma_l,ma_r,arr_a,arr_b = (mm[a].result() for a in (C,D,A,B))
        clin_a,clin_r = ca.result(),cb.result()
        platform = gpl.result()
    assert any(line.startswith('6917\t') and 'NM_014298' in line and 'QPRT' in line for line in platform.decode().splitlines())
    xa,ya = arr_a[:2]
    xb,yb = arr_b[:2]
    ka = keys_m(xa,lambda x:x.split()[0])
    kb = keys_m(xb,lambda x:x.split()[-1])
    aa, bb = a_clin(clin_a),clin_b(clin_r)
    keep_a = {k for k in ka if k in aa and numeric(aa[k],10,11)}
    keep_b = {k for k in kb if k in bb and numeric(bb[k],7,8)}
    cross_u = sorted(set(ka)&set(kb))
    gsma,gsmb = xa['!Sample_geo_accession'][0],xb['!Sample_geo_accession'][0]
    gc,gd = (ma_[0]['!Sample_geo_accession'][0] for ma_ in (ma_l,ma_r))
    assert not(set(gsma)&set(gsmb)) and not(set(gc)&set(gd))
    probes = sorted(set(ya)&set(yb))
    assert len(cross_u)==247 and len(probes)==22283 and set(cross_u)<=set(bb)
    l_rows,l_r = [],[]
    for k in cross_u:
        i,j=ka[k],kb[k]
        assert all(ya[p][i]==yb[p][j] for p in probes),k
        x,y=aa[k],bb[k]
        for li,ri in ((7,15),(5,12),(1,14),(9,13),(8,16),(4,3)):
            assert x[li].strip().removeprefix('G') == y[ri].strip().removeprefix('G'),(k,li,ri)
        l_rows.append(["Uppsala",k,A,B,gsma[i],gsmb[j],len(probes),"all_probe_strings_match",int(k in keep_a),int(k in keep_b)])
    p,q = ma(ma_l[0]),ma(ma_r[0])
    assert set(p)==set(q) and len(p)==60 and all(p[k][1]==q[k][1] for k in p)
    caa = Counter(v["Status"] for _,v in p.values())
    assert caa=={"recur":28,"non-recur":32}
    for k in sorted(p,key=int):
        i,j=p[k][0],q[k][0]
        l_r.append(["Ma_2004",k,C,D,gc[i],gd[j],"","all_clinical_metadata_match",1,1])
    hsha={k:mm[k].result()[2] for k in ACCS}
    src_cox = {}
    for k,rs,d in [(C,p,ma_l[1]),(D,q,ma_r[1])]:
        src_cox[k+"_QPRT"] = cox_summary([(c["DFS"],int(c["Status"]=="recur"),d[MA_QPRT_PROBE][j]) for j,c in rs.values()])
    for k,ke,clin,ti,ei,d,keys in [
        (A,keep_a,aa,10,11,ya,ka),
        (B,keep_b,bb,7,8,yb,kb),
    ]:
        for marker,probe in [('QPRT',QPRT_AFFY),('CDK7',CDK7_AFFY)]:
            src_cox[k+"_"+marker] = cox_summary([(clin[t][ti],clin[t][ei],d[probe][keys[t]]) for t in sorted(ke)])
    return {
        "inputs_sha256": {**hsha,"GSE3494_clinical_SOFT":sha(clin_a),"GSE4922_clinical_TAB":sha(clin_r),"GPL1223_full_SOFT":sha(platform)},
        "uppsala": {
           "n_left_matrix":len(ka),"n_right_matrix_all_centers":len(kb),"n_right_Uppsala_clinical":len(bb),
           "identical_GSM":0,"identical_columns":len(cross_u),"identical_strings_per_column":len(probes),
           "identical_values_total":len(cross_u)*len(probes),
           "all_six_harmonized_clinical_fields_equal_for_all_pairs":True,
           "source_clinical_valid":{A:len(keep_a),B:len(keep_b)},
           "source_clinical_overlap":len(keep_a & keep_b),
           "source_clinical_union":len(keep_a | keep_b),
           "source_clinical_cases_first_only":len(keep_a-keep_b),
           "source_clinical_cases_second_only":len(keep_b-keep_a),
           "source_endpoint_rule":"Finite nonnegative time, status in {0,1}; GSE3494 DSS / GSE4922 DFS; include time zero",
        },
        "ma":{"clinical_fieldwise_identity":True,"n_pairs":len(p),"events_each":caa["recur"],"censored_each":caa["non-recur"],"identical_GSM":0},
        "source_continuous_univariate_Cox_Efron":src_cox,
        "immune_benchmark_Zhao_Table2":{"reported_rows":2449,"verified_minimum_repeated_rows":247,"maximum_unique_from_this_check":2449-247}
    }, l_rows+l_r



def gse2990_control():
    """Different accession rows can be separate samples or distinct subcohorts."""
    with cf.ThreadPoolExecutor(2) as p:
        m=p.submit(matrix,'GSE2990')
        a=p.submit(get,'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2990/suppl/GSE2990_suppl_info.txt')
        mat, vals, mat_sha = m.result()
        raw = a.result()
    rows=list(csv.DictReader(io.StringIO(raw.decode(),newline=''),delimiter='\t'))
    z={t:i for i,t in enumerate(mat['!Sample_geo_accession'][0])}
    groups={}
    used={}
    for key in ('KJ125','KJX64'):
        group=[q for q in rows if q['dataset']==key and q['geo_accn'] in z]
        group=[q for q in group if q['time.rfs'] not in ('','NA') and q['event.rfs'] not in ('','NA')]
        used[key]={q['geo_accn'] for q in group}
        groups[key]=cox_summary([(q['time.rfs'],q['event.rfs'],vals[QPRT_AFFY][z[q['geo_accn']]]) for q in group])
    assert len(used['KJ125'])==125 and len(used['KJX64'])==62 and not (used['KJ125'] & used['KJX64'])
    return dict(case_overlap=0,groups=groups,clinical_sha256=sha(raw),matrix_sha256=mat_sha)


if __name__ == "__main__":
    import sys
    p=argparse.ArgumentParser()
    p.add_argument("--raw", action="store_true")
    p.add_argument("--verify-publications",action="store_true")
    p.add_argument("--crosswalk",action="store_true")
    p.add_argument("--meta-only",action="store_true")
    p.add_argument("--gse2990-control",action="store_true")
    args=p.parse_args()
    meta_results=forest()
    if args.gse2990_control:
        print(json.dumps(gse2990_control(),indent=2,allow_nan=False))
        sys.exit()
    if args.meta_only:
        print(json.dumps(meta_results,indent=2,allow_nan=False))
        sys.exit()
    result,crosswalk=verify()
    if args.crosswalk:
        out=csv.writer(sys.stdout,lineterminator="\n")
        out.writerow(["case_cluster","source_public_case_key","series_left","series_right","gsm_left","gsm_right","identical_probe_strings","record_identity_evidence","has_valid_outcome_left","has_valid_outcome_right"])
        out.writerows(crosswalk)
    else:
        result["forest_reanalysis"]=meta_results
        if args.raw:
            with cf.ThreadPoolExecutor(3) as q:
                result["raw_CEL_pairs"]=list(q.map(raw_one,RAW_PAIRS))
        if args.verify_publications:
            result["publications"]=publications()
        print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
