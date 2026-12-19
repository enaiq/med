#!/usr/bin/env python3
"""Arithmetic audit: Bi et al. Radiologic Practice 36(12):1582–1586, printed p.1584.
The numeric input is manually transcribed from the identified publisher PDF.
"""
import hashlib,json,math,urllib.request
URL='https://fsxsj.tjh.com.cn/ch/reader/create_pdf.aspx?file_no=20211223&flag=1&journal_id=fsxsjzz&year_id=2021'
EXPECTED='a128e8549ba159fc9b04d244f00a2397e8a733adba3f8f6ba38211b9d6c778c1'
n=45
m,M,mu,printed=25.35,98.48,93.37,5.11
h=.005
mean_min=mu-h
min_max=m+h
sd_floor=(mean_min-min_max)/math.sqrt(n-1)
sd_floor_sample=(mean_min-min_max)*math.sqrt(n)/(n-1)
# A bounded variable satisfies pop_var <= (max-mean)*(mean-min).
# Over the rounded mean interval the product decreases, because max+min < 2*mean.
assert M+h+m-h<2*mean_min
sem_ceiling=math.sqrt((M+h-mean_min)*(mean_min-(m-h))/(n-1))
r=urllib.request.Request(URL,headers={'User-Agent':'Mozilla/5.0'})
with urllib.request.urlopen(r,timeout=22) as a:b=a.read()
actual=hashlib.sha256(b).hexdigest()
assert len(b)==2527390 and actual==EXPECTED
print(json.dumps({
 'pdf_sha256':actual,'pdf_bytes':len(b),'print_page':1584,'n':n,
 'printed_ssim':{'min_percent':m,'max_percent':M,'mean_percent':mu,'plus_minus_pp':printed},
 'best_case_rounded_population_sd_floor_pp':sd_floor,
 'best_case_rounded_sample_sd_floor_pp':sd_floor_sample,
 'best_case_rounded_sem_ceiling_pp':sem_ceiling,
 'necessary_ssim_min_if_plus_minus_population_sd_percent':mean_min-(printed+h)*math.sqrt(n-1),
 'printed_psnr_min_db':25.35,
 'main_result_parenthetical_percentages':{
  'psnr':{'below_threshold_n':5,'below_threshold_percent':500/n,'at_or_above_percent':100*(n-5)/n,'printed_higher_percent':88.89},
  'ssim':{'below_threshold_n':6,'below_threshold_percent':600/n,'at_or_above_percent':100*(n-6)/n,'printed_higher_percent':86.67}},
 'source_pairs_before_filter':{'total':300,'published_algorithmic':241,'hospital_dual_energy':59},
 'source_pairs_after_total_removal_5':{'total':295,'published_algorithmic_possible':[236,241],'hospital_dual_energy_possible':[54,59]}
},indent=2,sort_keys=True))
