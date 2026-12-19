#!/usr/bin/env python3
"""Track 7-miRNA clinical denominators/labels through public source files.
Run: python verify.py raw > results.json
Original English JCO points are transcribed from published Table 1, Figs 2A–C,
3A and text pp.4784–4785; original source locator and version hashes are explicit.
China PDF checks require Poppler; PDF versions and HTML separately identified.
"""
import hashlib, html, json, re, subprocess, sys, unicodedata
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
raw=Path(sys.argv[1])
sources={
 'nhc22.pdf':('https://www.nhc.gov.cn/yzygj/c100068/202201/1f420b4185444904afe7315594b2e362/files/1732871378900_48829.pdf','49018dbbe7a06a4d938e7e4ada8cf0341fbe18422fad3ad1fd1b0580e4ec3259'),
 'nhc24.pdf':('https://www.nhc.gov.cn/yzygj/c100068/202404/b12cab9adae7424493cd2d387f018367/files/1732871166035_91949.pdf','01f2f97a8b58d461ea5b2eb9433d40f4ea858a8317336d0ff0a408e035583395'),
 'shanxi26.pdf':('https://wjw.shanxi.gov.cn/tzgg/sjzcwj/202604/P020260410321679756652.pdf','7e2d0e76ac7b5a9f773b25316f5e0e34c8fc4a338303cb95a6774732c084688f'),
 'wuhan26.pdf':('https://www.qiaokou.gov.cn/xxgk/jbxxgk/gysyjs/wsjkly/jkkp/202604/P020260428623302389445.pdf','7e2d0e76ac7b5a9f773b25316f5e0e34c8fc4a338303cb95a6774732c084688f'),
 'cnlc19-pub.html':('https://cmab.yiigle.com/uploads/guide_html/%E5%8E%9F%E5%8F%91%E6%80%A7%E8%82%9D%E7%99%8C%E8%AF%8A%E7%96%97%E8%A7%84%E8%8C%83%EF%BC%882019%E5%B9%B4%E7%89%88%EF%BC%89.html',None),
 'lab23.pdf':('https://www.shjyyx.com/CN/Y2023/V38/I11/1075','366fad7efcab0e17067d10e33aef8f2345c8feada1d66f6c4dd613840eeef8f2'),
 'naval23.html':('https://html.rhhz.net/dejydxxb/html/2023/5/20220648.htm',None),
 'vendor-product.html':('https://www.dunwill.com/mirna7',None),
 'vendor23.html':('https://www.dunwill.com/company-news/409.html',None),
 'vendor26.html':('https://www.dunwill.com/company-news/510.html',None),
 'lilly24.pdf':('https://www.lillymedical.cn/file/raw/4ce0d980-9cfc-49af-b3f1-831bd0f0dbbf/LM.cn-HCC%E8%AF%8A%E6%96%AD2024.08.pdf','42020657cc355546c49b81a6995dc3201555c162ffcd72b1d9bb5f95b4befc93'),
}
def clean(x):
 return re.sub(r'\s+','',unicodedata.normalize('NFKC',x))
def plain(name,start=None):
 if name.endswith('.pdf'):
  a=[] if start is None else ['-f',str(start),'-l',str(start)]
  return subprocess.run(['pdftotext',*a,'-layout',str(raw/name),'-'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,check=True).stdout.decode()
 b=(raw/name).read_text()
 return html.unescape(re.sub(r'<[^>]*>',' ',b))
def must(s, needles):
 for z in needles: assert clean(z) in clean(s),z
hashes={}
for n,(u,h) in sources.items():
 b=(raw/n).read_bytes(); got=hashlib.sha256(b).hexdigest()
 if h: assert got==h,(n,got)
 hashes[n]={'url':u,'sha256':got,'bytes':len(b)}
for n,pg,r in [('nhc22.pdf',10,50),('nhc24.pdf',16,77),('shanxi26.pdf',19,92),('wuhan26.pdf',19,92)]:
 page=plain(n,pg)
 must(page,[f'[{r}]'])
 must(re.sub(r'\[\d+\]','',page),['试剂盒诊断肝癌','86.1%和76.8%','AFP阴性肝癌','77.7%和84.5%','证据等级1','推荐A'])
 must(plain(n),[f'[{r}] Zhou J, Yu L, Gao X', 'Plasma microRNA panel to diagnose hepatitis B'])
 if r!=50: must(plain(n),['10.1200/JCO.2011.38.2697'])
must(plain('cnlc19-pub.html'),['早期肝癌（灵敏度可达86.1%、特异度可达76.8%）','77.7%、特异度可达84.5%','多中心临床试验验证（n = 1 812）'])
must(plain('vendor-product.html'),['20173403299','灵敏度为76.48%，特异度为90.03%','1282例AFP阴性样本中，灵敏度达到77.16%，特异度达到91.22%','综合评估值≥-0.5'])
must(plain('vendor26.html'),['microRNA7诊断肝癌','86.1%和76.8%','77.7%和84.5%'])
must(plain('vendor23.html'),['AFP阴性人群也可准确诊断','77.7%','84.5%'])
must(plain('lilly24.pdf'),['86.1%和76.8%','77.7%','84.5%'])
must(plain('naval23.html'),['AFP≥20 ng/mL为阳性','163例为','86例为','123例7miRNAs阳性','93例AFP阳性','70例AFP阴性','22例7miRNAs阳性','5例AFP阳性','81例AFP阴性','142例联合诊断为阳性','26例联合诊断为阳性','AFP检测阴性的70例HCC患者中49例','86.1%和76.8%','77.7%和84.5%'])
must(plain('lab23.pdf'),['同一批样本','（20/20）','10例HCC患者和10名健康者'])
study={'figure_2A_training':{'hcc':204,'control':203,'sen':68.6,'spe':90.1,'auc':.864},
       'figure_2B_validation':{'hcc':196,'control':194,'sen':81.8,'spe':83.5,'auc':.888},
       'figure_2C_validation_BCLC_0':{'hcc':36,'control':194,'sen':86.1,'spe':76.8,'auc':.888},
       'validation_stages':{'0':36,'A':111,'B':38,'C':11},
       'figure_3A_HCC_vs_Healthy':{'hcc':196,'control':66,'sen':83.2,'spe':93.9,'auc':.941},
       'supp_fig_2A_low_AFP':{'text_population_cutoff':'<400 ng/mL','sen':77.7,'spe':84.5,'auc':.879},
       'supp_fig_2B_elevated_AFP':{'text_population_cutoff':'>=400 ng/mL','sen':87.7,'spe':83.5,'auc':.910},
       'table1_validation_HCC_AFP_le400':139,'table1_validation_control_AFP_le400':187}
def n_candidates(pct,n,decimals=1):
 u=10**decimals
 target=int(Decimal(str(pct))*u)
 return [k for k in range(n+1) if (2*target-1)*n<=200*u*k<(2*target+1)*n]
assert n_candidates(86.1,36)==[31]
assert n_candidates(76.8,194)==[149]
assert n_candidates(83.2,196)==[163]
assert n_candidates(93.9,66)==[62]
assert n_candidates(77.7,139)==[108]
# Authors' AFP text and Table 1 use differing equality at 400. Rounded specificity
# alone does not distinguish 194 all controls from 187 recorded AFP <=400 controls.
assert n_candidates(84.5,194)==[164] and n_candidates(84.5,187)==[158]
def matrices(n,sens,spec):
 z=[]
 for P in range(1,n):
  N=n-P
  for tp in n_candidates(sens,P,2):
   for tn in n_candidates(spec,N,2):z.append((tp,P-tp,tn,N-tn))
 return z
whole=matrices(1812,76.48,90.03); subset=matrices(1282,77.16,91.22)
nest=[(i,j) for i,a in enumerate(whole) for j,b in enumerate(subset) if all(x>=y for x,y in zip(a,b))]
assert (len(whole),len(subset),len(nest))==(10,7,30)
def parts(positive,marker,afp,union):
 joint=marker+afp-union
 return [joint,marker-joint,afp-joint,positive-union]
naval1=parts(163,123,93,142); naval0=parts(86,22,5,26)
assert naval1==[74,49,19,21] and naval0==[1,21,4,60]
out={'downloaded_sources':hashes,
 'publisher_figures':{'publication':'10.1200/JCO.2011.38.2697','locator':'https://ascopubs.org/doi/pdfdirect/10.1200/JCO.2011.38.2697?role=tab#page=5','access':'publisher PDF index pp.4784–4786, selected points manually transcribed','observations':study,
   'candidate_counts_BCLC0_sensitivity_specificity':[31,149],'candidate_counts_low_AFP_sensitivity_if_Table1_HCC_denominator_139':[108],
   'candidate_counts_low_AFP_specificity_in_order_controls_194_187':[164,158],
   'conditional_figure_3A_accuracy_percent_assuming_table1_denom_and_same_point':float(100*F(163+62,196+66)),
   'any_prevalence_accuracy_percent_upper_bound_at_figure_3A_point_allowing_1dp_rounding':93.95},
 'registered_kit_vendor_and_corroboration':{'vendor_register_item':'20173403299','nominal_threshold':-.5,
   '1812_total_sensitivity_specificity_pct':[76.48,90.03],'1282_AFP_label_subgroup_sensitivity_specificity_pct':[77.16,91.22],
   'award_2021_fudan':'https://news.fudan.edu.cn/2021/1103/c234a110469/page.htm','n1812_rounding_1dp_institution_pct':[76.5,90.0],
   'under_explicit_unweighted_rounding_model':{'column_order':['TP','FN','TN','FP'],'overall_candidates':whole,'AFP_label_subgroup_candidates':subset,'0_based_nested_indexes':nest}},
 'chinese_naval_2023':{'doi':'10.16781/j.CN31-2187/R.20220648','positive_AFP_rule':'>=20 ng/mL',
   'order':['both_positive','miRNA_positive_AFP_negative','miRNA_negative_AFP_positive','both_negative'],
   'hcc_joint_margins':naval1,'not_hcc_joint_margins':naval0,
   'AFP_under20_sensitivity_pct':float(100*F(naval1[1],naval1[1]+naval1[3])),
   'AFP_under20_specificity_pct':float(100*F(naval0[3],naval0[1]+naval0[3]))},
 'full_scope_effect_points':{'guideline_minus_original_validation_sensitivity_specificity':[4.3,-6.7],
                              'guideline_minus_vendor_kit_sensitivity_specificity':[9.62,-13.23]},
 'screening_guideline_2020':{'doi':'10.3760/cma.j.cn112152-20201109-00970','location':'https://pmc.ncbi.nlm.nih.gov/articles/PMC12814636/',
    'section':'VI(V)1 and reference list [97], [98]','reported_correct_classification_pct':94.1,
    'ref98':'10.1200/JCO.2011.38.2697','ref97':'10.1016/j.Dld.2018.12.011'}}
print(json.dumps(out,ensure_ascii=False,indent=2))
