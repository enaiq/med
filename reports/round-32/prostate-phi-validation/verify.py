#!/usr/bin/env python3
"""Reproduce prostate-PHI audit with native archived inputs; no clinical microdata."""
import argparse, hashlib, json, math, re, subprocess, zipfile
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
from xml.etree import ElementTree as ET

base = Path(__file__).resolve().parent
load = lambda n: json.loads((base/n).read_text())
def norm(s): return " ".join(s.split())
def table(x,id):
    return [[norm("".join(c.itertext())) for c in r if c.tag in ("th","td")]
            for r in x.find(".//table-wrap[@id='"+id+"']").findall(".//tr")]
def row(rows,prefix): return next(r for r in rows if r and r[0].startswith(prefix))
def nums(s): return re.findall(r'\d+(?:\.\d+)?',s)
def integer(s): return int(nums(s)[0])
def frac(s): return tuple(int(x) for x in re.match(r"(\d+)/(\d+)",s).groups())
def pct(k,n,d=2):
    return float((Decimal(k)*100/Decimal(n)).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP))
def pct_ok(k,n,v):
    # Inclusive nearest intervals support either common tie convention.
    return 100*k/n >= float(v)-.005-1e-10 and 100*k/n <= float(v)+.005+1e-10
def wmean(n,z): return sum(a*b for a,b in zip(n,z))/sum(n)
def fisher(a,b,m,n):
    # a/m vs b/n; probability-ordering two-sided exact test.
    t=a+b
    support=range(max(0,t-n),min(t,m)+1)
    f=lambda x: math.comb(m,x)*math.comb(n,t-x)
    lower=f(a)
    return sum(f(x) for x in support if f(x)<=lower)/math.comb(m+n,t)
def law(s,lo,hi):
    return float(s.split()[0]), tuple(float(a) for a in nums(s)[1:3]), float(lo), float(hi)
def roc(t):
    a,b,c,d=t
    return [100*a/(a+d),100*c/(b+c),100*a/(a+b),100*c/(c+d)]
def solve_roc(total,targets):
    out=[]
    for pos in range(1,total):
        neg=total-pos
        aa=[a for a in range(1,pos+1) if pct_ok(a,pos,targets[0])]
        cc=[c for c in range(1,neg+1) if pct_ok(c,neg,targets[1])]
        for a in aa:
            for c in cc:
                if pct_ok(a,a+neg-c,targets[2]) and pct_ok(c,c+pos-a,targets[3]):
                    out.append([a,neg-c,c,pos-a])
    return out

def verify_raw(d,src):
    meta=load('sources.json')
    for f,m in meta["snapshots"].items():
        p=d/f
        assert hashlib.sha256(p.read_bytes()).hexdigest()==m['sha256'], f
    x=ET.parse(d/'phi2026.xml')
    t1,t2,t3=[table(x,f'Tab{i}') for i in (1,2,3)]
    w=src['wuhan']
    assert src['wuhan']['full_n']==integer(t1[1][1])
    assert [row(t1,'Median PHI')[i] for i in (1,3)] == w['phi_published']
    assert [row(t1,'Median p2PSA')[i] for i in (1,3)] == w['p2_full_mri']
    for z,i in [('pca',2),('cs',4)]:
        y=list(zip(*[frac(c) for c in t2[i][1:5]]))
        assert list(y[0])==w['bands'][z] and list(y[1])==w['bands']['n']
        for j,k in enumerate(['se','sp']):
            assert [integer(t3[i+j][l]) for l in (2,4,8)]==w['published_selected'][z][k]
    pdf=subprocess.check_output(['pdftotext','-layout',str(d/'phi-supp.pdf'),'-']).decode()
    s1=pdf.split('Tabel S1.',1)[1].split('Table S2.',1)[0]
    s2=pdf.split('Table S2.',1)[1].split('Table S3.',1)[0]
    s3=pdf.split('Table S3.',1)[1].split('Table S4.',1)[0]
    s4=pdf.split('Table S4.',1)[1].split('Table S5.',1)[0]
    for z,txt in zip(w['supp_groups'],(s1,s2,s3,s4)):
        assert list(map(int,nums(next(line for line in txt.splitlines() if 'Patients (n)' in line))[:2]))==z['n']
        assert all(s in norm(txt) for s in z['phi_source']+z['p2_positive_source'])
    assert re.search(r'PCa\s+/\s+55\s+69\s+40\s+161\s+23',pdf)
    for meth, region, counts in zip(('PCa','csPCa')*2,('/','/','PIRADS=3','PIRADS=3'),src['hk']['wuhan_meta_hk_s8']):
        assert re.search(r'\b'+meth+r'\s+'+region+r'\s+35\s+'+r'\s+'.join(map(str,counts)),pdf)

    for s in ('71/565','186/667','468/859'):
        assert s in norm(pdf), s
    x=ET.parse(d/'zhou2023.xml')
    z=src['zhou']; t=[table(x,'jcm-12-00339-t00'+str(i)) for i in range(1,7)]
    assert t[1][2:]==t[2][2:]==z['body_each_t2_t3']
    assert t[4][3]==z['model5_age'] and t[4][5]==z['model5_pv']
    assert t[5][1:]==z['reported_t6']
    assert t[0][3]==z['t1_age']
    x=ET.parse(d/'wu2019.xml')
    w=src['wu']; t=[table(x,'T'+str(i)) for i in range(1,6)]
    assert t[1][0][1:]==w['roc_all'] and t[2][0][1:]==w['roc_gray']
    assert t[0][3]==w['train_n'] and t[3][3]==w['validation_n']
    assert t[4][6][1:]==w['predicted'] and t[4][7][1:]==w['observed']
    assert t[4][8][1:]==w['slopes'] and t[4][9][1:]==w['HL']
    x=ET.parse(d/'hk2024.xml'); h=src['hk']
    t2,t3=[table(x,f'bju16457-tbl-000{i}') for i in (2,3)]
    assert t2==h['table2'] and t3==h['table3']
    tag='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    def docrows(name):
        with zipfile.ZipFile(d/name) as zz:
            root=ET.fromstring(zz.read('word/document.xml'))
        return [[norm(''.join(c.text or '' for c in col.findall('.//'+tag+'t'))) for col in tr.findall(tag+'tc')]
                for tr in root.findall('.//'+tag+'tbl/'+tag+'tr')]
    rows=docrows('hk-supp5.docx')
    assert list(map(int,rows[2][1:]))==h['s3_mri2biopsy_partition']
    assert list(map(integer,rows[5][-2:]))==h['s3_pca_by_phi']
    assert list(map(integer,rows[7][-2:]))==h['s3_cs_by_phi']
    rows=docrows('hk-supp4.docx')
    assert list(map(integer,rows[2][-2:]))==h['s4_pirads3_population_low_high']
    gg1=list(map(integer,rows[5][-2:])); gg2=list(map(integer,rows[6][-2:]))
    assert gg2==h['s4_pirads3_cs_by_phi'] and [a+b for a,b in zip(gg1,gg2)]==h['s4_pirads3_pca_by_phi']

    # Figure input is hashed above; the two numerals were read directly from the diagram.
    assert any('339/799' in ''.join(p.itertext()) for p in x.findall('.//p'))
    assert any('87/339' in ''.join(p.itertext()) for p in x.findall('.//p'))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--raw-dir',type=Path)
    a=p.parse_args()
    s=load('source-values.json')
    if a.raw_dir: verify_raw(a.raw_dir,s)
    w=s['wuhan']; z=s['zhou']; h=s['hk']; u=s['wu']
    n=w['bands']['n']; zg={}
    for tag in ['pca','cs']:
        m=w['bands'][tag]; controls=[a-b for a,b in zip(n,m)]
        zg[tag]={}
        for i,cutoff in enumerate((25,35,55),1):
            zg[tag][cutoff]={'sensitivity':100*sum(m[i:])/sum(m),'specificity':100*sum(controls[:i])/sum(controls)}
        for i,r in enumerate(zg[tag].values()):
            assert round(r['sensitivity'])==w['published_selected'][tag]['se'][i]
            assert round(r['specificity'])==w['published_selected'][tag]['sp'][i]
    means={}
    for g in w['supp_groups']:
        m=g['name']; means[m]={'phi':wmean(g['n'],[float(nums(x)[0]) for x in g['phi_source']]),
            'p2PSA_printed_center_exceeds_upper':float(nums(g['p2_positive_source'][0])[0])>float(nums(g['p2_positive_source'][0])[2])}
    rank=(sum(n)+1)//2
    assert sum(n[:2])<rank<=sum(n[:3])
    zh={}; vv=chr(8722)
    for label,r in [('age',z['model5_age']),('volume',z['model5_pv'])]:
        b=float(r[1].replace(vv,'-')); se=float(r[2])
        zh[label]={'OR_exp_beta':math.exp(b), 'Wald_95_CI':[math.exp(b-1.95996398454*se),math.exp(b+1.95996398454*se)],
                   'two_sided_normal_p':math.erfc(abs(b/se)/math.sqrt(2)), 'published':r[3:]}
    assert zh['age']['published'][0]==zh['volume']['published'][0]
    zh['identical_T2_T3_cells_including_label']=sum(1 for rr in z['body_each_t2_t3'] for c in rr if c)
    zh['identical_T2_T3_items_excluding_label']=sum(1 for rr in z['body_each_t2_t3'] for c in rr[1:] if c)
    zh['identical_T2_T3_body_rows']=len(z['body_each_t2_t3'])
    zh['comparisons']={}
    table6=z['reported_t6']
    for i,r in enumerate(table6):
        sols=solve_roc(220,r[1:5]); assert len(sols)==1
        a,b,c,d=sols[0]
        # "Biopsy avoided" counts true non-cancer rather than all negative predictions.
        missed_pca=d if i<6 else next(k for k in range(220) if pct_ok(k,220,r[6]))
        avoided=(c+d)-missed_pca
        assert pct_ok(avoided,220,r[5])
        zh['comparisons'][r[0]]={'TP_FP_TN_FN':sols[0], 'predicted_negative':c+d,
          'true_no_cancer_in_predicted_negative':avoided, 'any_PCa_missed':missed_pca,'Pca_missed_pct_rebuilt':pct(missed_pca,220),
          'Pca_missed_pct_printed':float(r[6])}
    zh['full_meta_s8_row']=w['meta_zhou_s8']
    zh['difference_meta_full_minus_training']=[a-b for a,b in zip(w['meta_zhou_s8'],zh['comparisons']['PHI ≥ 55']['TP_FP_TN_FN'])]
    initial=[frac(x) for x in row(h['table2'],'Prostate cancer')[1:]]
    grade_initial=[sum(integer(x) for x in row(h['table2'],f'GG {i}')[1:5]) for i in range(1,6)]
    follow=[frac(x) for x in row(h['table3'],'Gleason GG ≥2')[1:]]
    grade_follow=[sum(integer(x) for x in row(h['table3'],f'GG {i}')[1:5]) for i in range(1,6)]
    follow_low=sum(t[0] for t in follow[:2]); follow_high=sum(t[0] for t in follow[2:-1])
    follow_n=[frac(x)[1] for x in row(h['table3'],'Decision')[1:5]]
    follow_b=[frac(x)[0] for x in row(h['table3'],'Decision')[1:5]]
    cross=[sum(h['s3_mri2biopsy_partition'][i:i+2]) for i in (0,2,4)]
    assert cross==[h['results_mri2biopsy']]*3
    def derive(low_high, positive_low_high):
        l,h=low_high; a,b=positive_low_high
        return [b,h-b,l-a,a]
    meta=[derive(h['s3_mri2biopsy_partition'][-2:],h[k]) for k in ('s3_pca_by_phi','s3_cs_by_phi')]
    meta += [derive(h['s4_pirads3_population_low_high'],h[k]) for k in ('s4_pirads3_pca_by_phi','s4_pirads3_cs_by_phi')]
    assert meta==h['wuhan_meta_hk_s8']
    hkout={'wuhan_meta_four_rows_from_HK_supplements':meta, 'initial_count_sum':sum(t[0] for t in initial[:4]),'initial_printed_total':initial[4],
      'initial_grade_totals_rebuilt':grade_initial,'initial_printed_choice_but_no_biopsy':470-sum(x[1] for x in initial[:4]),
      'initial_PCa_proportions_percent':[100*sum(t[0] for t in initial[:4])/465,100*initial[4][0]/465],
      'follow_biopsy_grade_counts':grade_follow,'follow_GG2_sum_biopsy':sum(i[0] for i in follow[:4]),
      'follow_GG2_printed':follow[4][0],
      'follow_biopsy_low_high':[follow_low,follow_high],
      'follow_plus_TURP_low_high':[follow_low+h['turp_high_grade'][1],follow_high+h['turp_high_grade'][3]],
      'fisher_biopsy_only':fisher(follow_low,follow_high,190,92), 'fisher_printed':fisher(24,31,190,92),
      'follow_chosen_percent_low_high':[100*sum(follow_b[:2])/sum(follow_n[:2]),100*sum(follow_b[2:])/sum(follow_n[2:])],
      'supplement_three_MRI_totals':cross,'flow_MRI_total':h['flow_figure_mri2biopsy'],
      'PIRADS3_rates_as_percent':[100*87/cross[0],100*87/h['flow_figure_mri2biopsy']]}
    def intervals(s):
        q=[float(x) for x in nums(s)]
        return q[1]<=1<=q[2]
    def matches_p(n,r):
        # Numeral has two decimal places, while whole-percent rounding is a distinct lenient alternative.
        return [k for k in range(n+1) if pct_ok(k,n,r)]
    pred=[float(r) for r in u['predicted']]; obs=[float(r) for r in u['observed']]
    model=['PSA+free PSA','PHI','PSA+free PSA+PV','PHI+PV']*2
    wuout={'slope_intervals_include_1':[intervals(x) for x in u['slopes']],
      'model_position':model,'E_over_O':[a/b for a,b in zip(pred,obs)],
      'high_grade_cases_matching_observed_34_16':matches_p(1045,'34.16'),
      'PCa_all_449_over_1045_percent':100*449/1045, 'ROC_printed_case_counts':[integer(x) for x in u['roc_all']],
      'HL_df8_sensitivity_p':[math.exp(-float(nums(x)[1])/2)*sum((float(nums(x)[1])/2)**k/math.factorial(k) for k in range(4)) for x in u['HL']]}
    out={
       'wuhan':{'case_partitions_mean_signature':means,'median_rank':rank,'cumulative_through_second_third':[sum(n[:2]),sum(n[:3])],
           'PHI_supported_median_band':[35,55],'table3_selected_reconstructed':zg,
           'S5_psa_case_counts_totals':{k:sum(v) for k,v in w['s5_psa_counts'].items()},
           'validation_cs_nomogram':{'TP_FP_TN_FN':w['validation_cs'],'predicted_negative':sum(w['validation_cs'][2:]),'metrics_percent':roc(w['validation_cs'])}},
       'zhou':zh,'hong_kong':hkout,'wu':wuout}
    print(json.dumps(out,ensure_ascii=False,indent=2))
if __name__=='__main__': main()
