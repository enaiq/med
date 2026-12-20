#!/usr/bin/env python3
"""R119：正式刊本汇总复算。默认仅标准库；可选以 Pillow 检查本地正式图4。"""
import argparse
import hashlib
import json
from pathlib import Path
from fractions import Fraction as F
from math import ceil, comb, erfc, log, sqrt
from statistics import NormalDist

N = [76,32,54]
# 各面板 time=0 的两行；同文章 Figure 4 A/D/G 和 Table 4。
FIG = [[45,31],[18,14],[36,18]]
SEX = [[[19,4],[23,30]],[[6,2],[7,17]],[[7,5],[27,15]]]
COUNTS = {
 'location': [[[20,21],[16,5],[5,4],[1,4]], [[7,10],[10,1],[1,0],[0,3]], [[22,5],[9,6],[1,1],[2,8]]],
 'CT_LN': [[[29,10],[13,24]],[[10,5],[8,9]],[[20,6],[14,14]]],
 'M_stage': [[[40,19],[2,15]],[[18,7],[0,7]],[[30,13],[4,7]]],
 'five_histology_types': [[[13,2],[6,0],[1,2],[13,25],[9,5]],[[7,0],[3,0],[0,0],[6,9],[2,5]],[[0,0],[5,0],[1,1],[16,14],[12,5]]]
}
# Table 1 各组 mean, SD 与 Table 4 的低、高两组 mean, SD。
CONT = {
 'age_years':([.274], [[61.70,11.31],[63.06,11.39],[64.50,9.15]], [[59.43,12.11,64.50,9.69],[59.17,12.46,68.07,7.64],[62.44,9.91,68.00,6.51]]),
 'long_diameter_mm':([.163], [[44.80,27.49],[44.57,29.71],[53.97,27.55]], [[32.08,23.74,60.52,23.58],[24.34,17.48,70.58,20.26],[43.31,13.40,72.10,35.43]]),
 'Ki67_percent':([.365], [[53.08,34.21],[49.25,33.19],[66.83,24.25]], [[41.48,37.13,67.41,23.74],[33.67,35.70,69.29,13.85],[64.61,28.21,70.50,15.72]])
}
# Table 3 combined row, orientation as explicitly described in Abstract.
HR=[[3.12,2.34,3.93],[2.51,1.57,3.99],[1.77,1.21,2.59]]
FOLLOW=[[42.5,16.3],[36.7,9.9],[20.6,15.5]]
EARLY_CN=[[0,0,2,13,49],[19,12,3,13,17],[0,1,3,7,24],[4,7,0,3,5]]
EARLY_FONC=[[0,0,2,13,49],[19,12,3,13,17],[0,1,3,7,24],[4,7,0,3,5]]
QIMS_GRADE=[[15,6,3,38,14],[7,3,0,15,7],[0,5,2,30,17]]
M1=[17,7,11]
FIG_SHA='e9ecea337705fb8260ed4479c0e6fcc98babed8dc3e830d488783272141c1c02'

def r(x,k=10):return round(float(x),k)
def sumcols(mat):return [sum(v) for v in zip(*mat)]
def mix(group,n,m):
  a,s,b,t=group; x=(n*a+m*b)/(n+m)
  v=((n-1)*s*s+(m-1)*t*t+n*(a-x)**2+m*(b-x)**2)/(n+m-1)
  return x,sqrt(v)

def aov(printed):
  means=[x[0] for x in printed];s=[x[1] for x in printed]; nt=sum(N);df=nt-3
  # Pairwise expression for n-weighted between-group SS. Interval bounds
  # deliberately conservative: round each mean and SD by plus/minus .005.
  diffs=[(abs(means[i]-means[j]),N[i]*N[j]/nt)
         for i in range(3) for j in range(i+1,3)]
  f=lambda num,den: (num/2)/(den/df)
  b=lambda h:sum(w*max(0,d+h)**2 for d,w in diffs)
  w=lambda h:sum((n-1)*(x+h)**2 for n,x in zip(N,s))
  p=lambda v:(1+2*v/df)**(-df/2)
  actual=f(b(0),w(0));fmin=f(b(-.01),w(.005));fmax=f(b(.01),w(-.005))
  return {'df':[2,df],'f':r(actual),'p':r(p(actual)),'p_rounding_range':[r(p(fmax)),r(p(fmin))]}

def sex_p(mat):
  (a,c),(b,d)=mat;nt=a+b+c+d;l=a+b;f=a+c;z=abs(a*d-b*c)
  den=l*(c+d)*f*(b+d)
  exact=lambda k:F(comb(f,k)*comb(nt-f,l-k),comb(nt,l))
  e=exact(a); fp=sum(exact(k) for k in range(max(0,l-(nt-f)),min(l,f)+1) if exact(k)<=e)
  return {'pearson':r(erfc(sqrt(nt*z*z/(2*den)))),
          'yates':r(erfc(sqrt(nt*max(0,z-nt/2)**2/(2*den)))),
          'fisher_prob_order':r(fp)}

def cox(n,hr,lb,ub):
  z=NormalDist().inv_cdf(.975); lo=lb-.005; hi=ub+.005
  maxlw=log(hi/lo); minimum_events=(4*z/maxlw)**2
  center=(sqrt((lb-.005)*(ub-.005)),sqrt((lb+.005)*(ub+.005)))
  bmin,bmax=hr-.005,hr+.005
  wald=log(bmax)*sqrt(n)/2
  return {'printed':[hr,lb,ub],'n_upper_bound_on_deaths':n,'observed_max_CI_log_width':r(maxlw),
   'CI_log_width_minimum_if_all_died':r(4*z/sqrt(n)),
   'minimum_integer_events_for_ordinary_binary_Cox_95pct_Wald':ceil(minimum_events),
   'CI_geometric_center_range_with_printing':[r(a) for a in center],
   'HR_range_with_printing':[r(bmin),r(bmax)],
   'common_HR_geometric_center_grid_possible':max(bmin,center[0])<=min(bmax,center[1]),
   'minimum_two_sided_binary_Wald_p_if_all_died':r(erfc(abs(wald)/sqrt(2)))}
def matched(a,b):return sum(min(x,y) for x,y in zip(a,b))

def fig_flags(frozen):
    # All coordinates are zero-based pixels at natural 778×537.
    # x and y windows target the terminal long plateau, away from the legend.
    rgb=frozen.convert('RGB'); assert rgb.size==(778,537)
    data=rgb.load()
    output=[]
    for nm,x,y,top,bottom in WINDOWS:
      counts=[]
      for j in range(*y):
       count=sum(b>=r+7 and b>=g+6 and min(r,g,b)<193 for r,g,b in [data[i,j] for i in range(*x)])
       counts.append([j,count])
      row,count=max(counts,key=lambda x:x[1])
      output.append([nm,row,count])
    return output

def image_numbers(rows):
    out=[]
    for (nm,xx,yy,top,bot), (_,y,c) in zip(WINDOWS,rows):
     bounds=[(bo-v)/(bo-to) for v in (y-2,y+2) for to in (top-2,top+2) for bo in (bot-2,bot+2)]
     out.append({'panel':nm,'native_size':[778,537],'terminal_x_window_half_open':xx,'terminal_y_window_half_open':yy,
      'top_bottom_y': [top,bot], 'blue_peak_y_count':[y,c], 'survival_axis_estimate':r((bot-y)/(bot-top)),
      'survival_axis_with_2px_margins':[r(min(bounds)),r(max(bounds))]})
    return out

def run(figure):
    if figure:
      from PIL import Image
      import io
      raw=Path(figure).read_bytes()
      assert hashlib.sha256(raw).hexdigest()==FIG_SHA, 'Figure 4 bytes differ'
      assert fig_flags(Image.open(io.BytesIO(raw)))==PIXELS
    out={'QIMS_printed_n':N,'Figure4_combined_time_zero':FIG,'Table4_sex_rows':SEX,
     'Table4_other_row_group_counts':{k:[sumcols(z) for z in rows] for k,rows in COUNTS.items()},
     'Table4_sex_group_counts':[sumcols(z) for z in SEX],
     'Table4_Follow_up_months':FOLLOW,'Results_prose_median_survival_same_numeric_cells':6,
     'Figure_4_terminal_blue_aggregate':image_numbers(PIXELS),
     'Figure4_P_combined':['<.0001','.0007','.012'],
     'Table4_sex_comparison':[[p,sex_p(m)] for p,m in zip([.004,.264,.970],SEX)],
     'cox_combined_CI':[cox(n,*hr) for n,hr in zip(N,HR)],
     'reported_Harrell_C_index_combined_training_internal_external':[.86,.77,.71],
     'Table1_M1':M1,'Table1_M1_total':sum(M1),
     'Figure_1_centers_before_final_exclusions':[516,147],
     'Figure_1_centers_retained':[108,54],
     'CN_and_Frontiers_old_group_histology_grid':{'CN':EARLY_CN,'Frontiers':EARLY_FONC,'exact_cells':sum(x==y for a,b in zip(EARLY_CN,EARLY_FONC) for x,y in zip(a,b))}}
    pol=[sumcols(z) for z in COUNTS['M_stage']]
    out['minimum_reclassifications_if_same_people_between_Fig4_and_Table4_no_sex']=[abs(a[0]-b[0]) for a,b in zip(FIG,pol)]
    out['minimum_internal_reclassifications_between_sex_and_other_rows']=abs(sumcols(SEX[1])[0]-pol[1][0])
    out['Table1_to_Table4_moments']={}
    for k,(pp,ts,groups) in CONT.items():
      a=aov(ts);a['printed_p']=pp[0]
      z=[mix(x,*n) for x,n in zip(groups,pol)]
      out['Table1_to_Table4_moments'][k]={
       'printed_table1':ts,'Table1_one_way_ANOVA':a,
       'pooled_from_all_groups_by_n_from_non_sex_rows':[[r(y) for y in x] for x in z],
       'pooled_internal_if_use_13_19':list(map(r,mix(groups[1],13,19))),
       'internal_rounds_identically_non_sex_n_18_14':tuple(map(lambda x:r(x,2),z[1]))==tuple(ts[1])}
    early=sumcols(EARLY_FONC);new=sumcols(QIMS_GRADE);swapped=early[:3]+early[3:][::-1]
    oldval=sumcols(EARLY_FONC[2:]);newval=QIMS_GRADE[2]
    out['histology_condition']={'type_order':['NETG1','NETG2','NETG3','MiNEN','NEC'],
     'old_182_totals':early,'new_162_totals':new,'same_label_max_182_162':matched(early,new),
     'same_label_min_without_old_match_162':sum(new)-matched(early,new),
     'swap_MiNEN_NEC_old_then_max':matched(swapped,new),
     'old_random_54':oldval,'new_external_54':newval,'same_label_max_54_54':matched(oldval,newval)}
    assert out['histology_condition']['same_label_min_without_old_match_162']==47
    assert out['CN_and_Frontiers_old_group_histology_grid']['exact_cells']==20
    return out

# Peak rows are extracted from the fixed aggregate original retained by PMC.
WINDOWS = [("A",(181,218),(58,72),26,115),("D",(164,224),(236,249),205,295),("G",(166,200),(414,431),385,474)]
PIXELS = [["A",66,37],["D",243,24],["G",422,34]]

if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--figure4',help='optional local official Figure 4 JPEG')
 args=parser.parse_args()
 print(json.dumps(run(args.figure4),ensure_ascii=False,sort_keys=True,indent=2))
