#!/usr/bin/env python3
"""宣武 PD-MCI 两篇正式排版的聚合复算；Python 3 标准库，无联网。"""
from fractions import Fraction as F
from math import comb, erfc, exp, lgamma, pi, sqrt
import json, re

# 薛等 .0078 印404页表2、405页表3；吴等 .0079 印410页表2。
A2 = json.loads("[[\"BVMT 即刻回忆\",\"22.760\",\"6.778\",\"20.640\",\"8.376\",\"0.280\"],[\"BVMT 短时回忆\",\"9.940\",\"2.817\",\"9.070\",\"3.042\",\"0.252\"],[\"BVMT 长时回忆\",\"10.090\",\"2.697\",\"9.320\",\"2.790\",\"0.279\"],[\"BVMT 再认\",\"11.700\",\"0.684\",\"11.500\",\"1.000\",\"0.367\"],[\"画钟\",\"2.820\",\"0.465\",\"2.890\",\"0.315\",\"0.474\"],[\"数字广度 倒背\",\"5.450\",\"1.622\",\"4.860\",\"1.580\",\"0.152\"],[\"连线 A 分数\",\"23.970\",\"0.174\",\"23.960\",\"0.189\",\"0.908\"],[\"连线 A 时间\",\"45.060\",\"21.792\",\"50.530\",\"19.472\",\"0.310\"],[\"词语流畅性（动物）\",\"19.670\",\"4.696\",\"22.250\",\"4.309\",\"0.028\"],[\"词语流畅性（蔬菜）\",\"18.360\",\"4.526\",\"17.110\",\"3.705\",\"0.246\"],[\"词语流畅性（水果）\",\"15.060\",\"3.220\",\"15.000\",\"3.344\",\"0.943\"],[\"连线 B 分数\",\"23.820\",\"0.727\",\"23.930\",\"0.262\",\"0.449\"],[\"连线 B 时间\",\"63.840\",\"25.199\",\"67.240\",\"21.158\",\"0.575\"],[\"相似性实验\",\"16.760\",\"3.649\",\"15.640\",\"2.422\",\"0.160\"],[\"波士顿命名\",\"25.610\",\"2.331\",\"24.820\",\"2.763\",\"0.234\"],[\"AVLT 即刻回忆总分\",\"31.090\",\"4.333\",\"26.820\",\"5.157\",\"0.001\"],[\"AVLT 短时回忆\",\"12.120\",\"1.673\",\"10.390\",\"2.250\",\"0.001\"],[\"AVLT 长时回忆\",\"12.180\",\"1.758\",\"10.710\",\"2.209\",\"0.005\"],[\"AVLT 再认\",\"13.360\",\"1.342\",\"12.210\",\"2.485\",\"0.034\"],[\"LMT 即刻回忆总分\",\"24.450\",\"6.960\",\"20.160\",\"5.908\",\"0.013\"],[\"LMT 短时回忆\",\"9.390\",\"2.880\",\"8.250\",\"2.734\",\"0.120\"],[\"LMT 长时回忆\",\"9.250\",\"2.842\",\"7.960\",\"2.666\",\"0.074\"]]")
A3 = json.loads("[[\"BVMT 即刻回忆总分\",\"13.50\",\"82.10\",\"62.30\",\"0.753（0.644~0.863）\",\"<0.001\"],[\"BVMT 短时回忆\",\"6.50\",\"75.00\",\"65.60\",\"0.779（0.677~0.882）\",\"<0.001\"],[\"BVMT 长时回忆\",\"6.50\",\"85.70\",\"62.30\",\"0.786（0.689~0.884）\",\"<0.001\"],[\"BVMT 再认\",\"11.50\",\"78.60\",\"62.30\",\"0.728（0.624~0.833）\",\"0.001\"],[\"画钟\",\"2.50\",\"89.30\",\"41.00\",\"0.657（0.544~0.771）\",\"0.017\"],[\"BVMT 即刻回忆+画钟\",\"-\",\"67.90\",\"77.00\",\"0.781（0.682~0.881）\",\"<0.001\"],[\"BVMT 长时回忆+画钟\",\"-\",\"78.60\",\"70.50\",\"0.820（0.731~0.908）\",\"<0.001\"],[\"数字广度 倒背\",\"3.50\",\"82.10\",\"36.10\",\"0.636（0.512~0.759）\",\"0.018\"],[\"连线 A 分数\",\"22.00\",\"100.00\",\"0.00\",\"0.499（0.369~0.629）\",\"0.686\"],[\"连线 A 时间\",\"64.50\",\"89.30\",\"57.40\",\"0.756（0.653~0.859）\",\"0.001\"],[\"数字广度倒背+连线 A 时间\",\"-\",\"82.10\",\"62.30\",\"0.750（0.645~0.855）\",\"<0.001\"],[\"词语流畅性 动物\",\"20.50\",\"64.30\",\"85.20\",\"0.689（0.575~0.802）\",\"0.004\"],[\"词语流畅性 蔬菜\",\"13.50\",\"89.30\",\"44.30\",\"0.749（0.638~0.859）\",\"<0.001\"],[\"词语流畅性 水果\",\"15.50\",\"50.00\",\"93.40\",\"0.834（0.751~0.918）\",\"<0.001\"],[\"连线 B 分数\",\"23.86\",\"92.90\",\"16.40\",\"0.556（0.431~0.680）\",\"0.064\"],[\"连线 B 时间\",\"89.49\",\"89.30\",\"67.20\",\"0.816（0.729~0.904）\",\"<0.001\"],[\"词语流畅性水果+连线 B 时间\",\"-\",\"82.10\",\"82.00\",\"0.869（0.790~0.949）\",\"<0.001\"],[\"相似性\",\"15.50\",\"53.60\",\"83.60\",\"0.722（0.611~0.834）\",\"0.001\"],[\"波士顿命名\",\"24.50\",\"57.10\",\"77.00\",\"0.715（0.600~0.829）\",\"0.001\"],[\"波士顿命名+相似性\",\"-\",\"92.90\",\"49.20\",\"0.760（0.659~0.861）\",\"<0.001\"],[\"AVLT 即刻回忆总分\",\"23.89\",\"71.40\",\"70.50\",\"0.776（0.672~0.879）\",\"<0.001\"],[\"AVLT 短时回忆\",\"8.77\",\"82.10\",\"67.20\",\"0.800（0.700~0.899）\",\"<0.001\"],[\"AVLT 长时回忆\",\"9.50\",\"82.10\",\"80.70\",\"0.846（0.755~0.937）\",\"<0.001\"],[\"AVLT 再认\",\"11.50\",\"67.90\",\"80.30\",\"0.772（0.659~0.884）\",\"<0.001\"],[\"LMT 即刻回忆总分\",\"13.75\",\"89.30\",\"52.80\",\"0.741（0.638~0.843）\",\"<0.001\"],[\"LMT 短时回忆\",\"7.01\",\"64.30\",\"77.00\",\"0.746（0.640~0.852）\",\"<0.001\"],[\"LMT 长时回忆\",\"6.25\",\"71.40\",\"73.80\",\"0.681（0.681~0.878）\",\"<0.001\"],[\"AVLT 即刻+LMT 即刻\",\"-\",\"89.30\",\"65.60\",\"0.825（0.735~0.915）\",\"<0.001\"],[\"AVLT 长时+LMT 短时回忆\",\"-\",\"78.60\",\"86.90\",\"0.878（0.798~0.957）\",\"<0.001\"]]")
BNORM = [[16,14,12,9],[7,6,5,4],[7,7,6,5],[11,11,11,10],[2,2,2,2],[4,3,3,2],[24,24,24,24],[67,73,81,88],[15,14,12,10],[14,13,11,9],[12,11,10,9],[23,23,23,22],[89,96,105,113],[13,12,11,10],[23,23,22,21],[27,26,24,23],[10,10,9,9],[10,10,9,9],[12,12,11,11],[18,15,12,12],[7,6,5,4],[6,6,5,4]]
# 吴 .0079 印411页表3：k, 量表阳性总数, Se, Sp, PPV, NPV, AUC, P。
B3 = [
 ('1.00',82,'96.6','16.7','69.5','71.4','0.566','0.308'),
 ('1.28',80,'94.9','20.0','70.0','66.7','0.575','0.252'),
 ('1.64',74,'94.9','40.0','75.7','80.0','0.675','0.007'),
 ('1.96',61,'86.4','66.7','83.6','71.4','0.766','<0.001')
]
K = [F(a) for a in ('1.00','1.28','1.64','1.96')]
TIME = {7,12}  # 零基表行：两项连线时间。
A4I = [0,4,5,7,10,12,13,14,15,19]
A5I = [2,4,5,7,10,12,13,14,17,20]
A4OBS = [9,2,2,88,9,113,10,21,23,12]
A5OBS = [5,2,2,88,9,113,10,21,9,4]

def r(x,n=10):return round(float(x),n)
def near(v,d):return F(v)+F(1,2*10**d)
def int_round(v):
    v=near(v,0);return v.numerator//v.denominator
def hits(v,s,dp):
    v=F(v); x=F(s); h=F(1,2*10**dp)
    return x-h<=v<x+h
def num(n,q,d):
    return [k for k in range(n+1) if hits(F(100*k,n),q,d)]
def coverage(col,n,dp):
    return sum(bool(num(n,row[col],dp)) for row in A3)
def summary(n,dp):
    return {('sensitivity' if j==2 else 'specificity'):coverage(j,n,dp) for j in (2,3)}
def st(t,df):
    # Two-sided t tail, Simpson quadrature (0 to 24 above |t|). 
    # For all reported df this truncation and precision are immaterial at 3 decimals.
    N=4000; h=24/N
    z=exp(lgamma((df+1)/2)-lgamma(df/2))/sqrt(df*pi)
    return (2*z*h/3)*sum((1 if i in (0,N) else (4 if i%2 else 2))*
                   (1+(abs(t)+i*h)**2/df)**(-(df+1)/2) for i in range(N+1))
def tt(row,n,m):
    d1,s1,d2,s2=map(float,row[1:5]); u=s1*s1/n;v=s2*s2/m
    t=(d1-d2)/sqrt(u+v);df=(u+v)**2/(u*u/(n-1)+v*v/(m-1))
    eq=(d1-d2)/sqrt(((n-1)*s1*s1+(m-1)*s2*s2)/(n+m-2)*(1/n+1/m))
    return {'student_p':r(st(eq,n+m-2)),'welch_p':r(st(t,df))}
def sex():
    return {
     'printed_in_prose_2_1':{'PD_NC_n31':'33.33','HC_n33':'42.86'},
     'printed_in_table_1':{'PD_NC_n31':[12,'42.86'],'HC_n33':[11,'33.33']},
     'HC_11_33_percent':r(F(1100,33)),'PDNC_12_31_percent':r(F(1200,31)),
     'PDNC_12_28_percent':r(F(1200,28)),
     'fixed_12_male_denominator_matching_42_86_within_92':[n for n in range(12,93) if hits(F(1200,n),'42.86',2)]}
def a_roc():
    dda=[(n,coverage(2,n,1),coverage(3,n,1)) for n in range(1,93)]
    all_s=[n for n,x,_ in dda if x==29]
    max_c=max(y for _,_,y in dda)
    max_sp=[n for n,_,y in dda if y==max_c]
    pairs=[[n,m] for n in all_s for m in max_sp if n+m<=92]
    rows=[]
    for k,q in enumerate(A3):
       name,cut,se,sp,auc,p=q
       v=tuple(map(F,re.findall(r'\d+\.\d+',auc)))
       rows.append({'row':k+1,'study_table3':q,'Se_success_28':num(28,se,1),'Sp_success_61':num(61,sp,1),
                    'AUC_Wald_center_closed_grid':abs(v[0]-(v[1]+v[2])/2)<=F(1,1000)})
    return {'source_Se_SP_trailing_zero':sum(x[j].endswith('0') for x in A3 for j in (2,3)),
            'maximum_n_searched_per_class':92,'all_29_sensitivity_denominators_at_0_1pp':all_s,
            'max_specificity_cells_at_0_1pp':max_c,'maximum_specificity_denominators':max_sp,
            'maximum_joint_pair_under_total_92':pairs,
            'one_decimal_percent_point_controls':{'stated_in_methods_61_positive_31_negative':[coverage(2,61,1),coverage(3,31,1)],
                'stated_labels_reversed_31_positive_61_negative':[coverage(2,31,1),coverage(3,61,1)],
                'best_candidate_28_positive_61_negative':[coverage(2,28,1),coverage(3,61,1)]},
            'literal_two_decimal_28_61':[coverage(2,28,2),coverage(3,61,2)],'rows':rows}
def b_norm():
    result=[]
    for i,(a,b) in enumerate(zip(A2,BNORM)):
     m,s=F(a[1]),F(a[2]);d=1 if i in TIME else -1
     xs=[m+d*k*s for k in K]
     nearest=[int_round(v) for v in xs]
     # Use a wider half .005 on means (some 3dp fields end in zero),
     # half .0005 on SD. Test whether each reported integer is attainable individually.
     margin=[F(5,1000)+k*F(5,10000) for k in K]
     tolerant=[(v-e<=c+F(1,2) and v+e>=c-F(1,2)) for v,e,c in zip(xs,margin,b)]
     # Closed-bin feasibility with arbitrary common location and nonnegative SD.
     lo=F(0);hi=None;low_pairs=[];high_pairs=[]
     for j in range(4):
       for l in range(j+1,4):
          x=(d*(b[l]-b[j])-1)/(K[l]-K[j])
          y=(d*(b[l]-b[j])+1)/(K[l]-K[j])
          if x>lo:lo=x;low_pairs=[[j,l]]
          elif x==lo:low_pairs.append([j,l])
          if hi is None or y<hi:hi=y;high_pairs=[[j,l]]
          elif y==hi:high_pairs.append([j,l])
     result.append({'row':i+1,'scale':a[0],'HC_mean_sd':a[1:3],'direction':d,'calculated_pre_round':[r(v,7) for v in xs],
      'predicted':nearest,'printed':b,'matches':sum(v==w for v,w in zip(nearest,b)),
      'rounding_tolerant_matches':sum(tolerant),'any_common_affine_SD_closed_grid':lo<=hi,
      'SD_bounds':[r(lo),r(hi)],'binding_pairs_0_based':[low_pairs,high_pairs]})
    return {'rows':result,'matched_cells':sum(x['matches'] for x in result),
      'cells_with_display_rounding_margins':sum(x['rounding_tolerant_matches'] for x in result),
      'complete_rows':sum(x['matches']==4 for x in result),
      'common_affine_SD_rows':sum(x['any_common_affine_SD_closed_grid'] for x in result),
      'A_table4_fixed_HC_vs_B_k_1_96':[A4OBS,[BNORM[i][-1] for i in A4I]],
      'A_table5_fixed_HC_vs_B_k_1_96':[A5OBS,[BNORM[i][-1] for i in A5I]],
      'unique_threshold_items_compared':len(set(A4I+A5I))}
def b_binary():
    P,N=59,30;T=P+N
    out=[]
    for k,pred,se,sp,ppv,npv,pa,pp in B3:
      sol=[]
      for tp in num(P,se,1):
       for tn in num(N,sp,1):
        fp=N-tn;fn=P-tp
        if tp+fp==pred and hits(F(100*tp,tp+fp),ppv,1) and hits(F(100*tn,tn+fn),npv,1):
         sol.append((tp,fp,fn,tn))
      assert len(sol)==1
      tp,fp,fn,tn=sol[0]
      a=(F(tp,P)+F(tn,N))/2
      untie=F(T+1,12*P*N); c=T-pred
      tie=(F(T+1)-F(pred**3-pred+c**3-c,T*(T-1)))/(12*P*N)
      p0=erfc(float(abs(a-F(1,2)))/sqrt(2*float(untie)))
      p1=erfc(float(abs(a-F(1,2)))/sqrt(2*float(tie)))
      prob={i:F(comb(P,i)*comb(N,pred-i),comb(T,pred)) for i in range(max(0,pred-N),min(P,pred)+1)}
      exact=sum(v for v in prob.values() if v<=prob[tp])
      double_tail=min(1,2*min(sum(v for i,v in prob.items() if i<=tp),sum(v for i,v in prob.items() if i>=tp)))
      out.append({'SD':k,'raw_printed':{'predicted_positive':pred,'Se_Sp_PPV_NPV':[se,sp,ppv,npv],'AUC':pa,'p':pp},
       'TP_FP_FN_TN':list(sol[0]),'two_score_tie_group_sizes':[pred,c],
       'AUC_two_score':r(a),'AUC_match':hits(a,pa,3),'U_normal_no_tie_null_p':r(p0),
       'U_no_tie_p_match':p0<.001 if pp.startswith('<') else hits(p0,pp,3),
       'U_normal_tie_adjusted_null_p_no_continuity_correction':r(p1),
       'exact_Fisher_two_sided_probability_order_p':r(exact),
       'exact_twice_smaller_tail_p':r(double_tail)})
    return out
def b_ordinal(b_rows):
    P,N=59,30
    # Figure 1 draw order: stricter criteria move from origin to upper right.
    coords=[(F(0),F(0))]
    cum=[(0,0)]
    for row in reversed(b_rows):
     tp,fp,_,_=row['TP_FP_FN_TN']
     coords.append((F(fp,N),F(tp,P)));cum.append((tp,fp))
    coords.append((F(1),F(1)));cum.append((P,N))
    auc=sum((x1-x0)*(y0+y1)/2 for (x0,y0),(x1,y1) in zip(coords,coords[1:]))
    return {'FPR_TPR':[[r(x),r(y)] for x,y in coords],
      'ordered_bin_positive_negative_counts':[[a1-a0,b1-b0] for (a0,b0),(a1,b1) in zip(cum,cum[1:])],
      'AUC_trapezoid_from_four_ways':r(auc),'AUC_fraction':str(auc)}
T=[{'scale':x[0],'n_33_31':tt(x,33,31),'n_33_28':tt(x,33,28),'article_table2_p':x[-1]} for x in A2]
out={
 'A_prose_raw_series':{'AVLT_long_text':[10.09,2.697,9.32,2.790,.005],
    'table2_BVMT_long_row':A2[2],'table2_AVLT_long_row':A2[17],
    'Table2_fluency_animals_vs_prose_domain_statement':A2[8],'all_Table2_t_checks':T},
 'A_sex':sex(),'A_table3':a_roc(),
 'A_and_B_HC_Table1_shared_aggregate':[33,11,'59.240','6.755','13.670','2.521','27.450','1.348'],
 'B_norm':b_norm(),'B_Table3_binary_ROC':b_binary(),
 'published_development_context':{'A_declared_PD_MCI_NC':[61,31],'A_reported_AUCs':[.961,.971],
    'B_moca_positive_negative':[59,30],'A_B_HC_n':[33,33]}
}
out['B_Figure_1_polyline']=b_ordinal(out['B_Table3_binary_ROC'])
assert out['A_table3']['maximum_joint_pair_under_total_92']==[[28,61]]
assert out['B_norm']['matched_cells']==84
assert out['B_norm']['common_affine_SD_rows']==21
assert all(x['AUC_match'] and x['U_no_tie_p_match'] for x in out['B_Table3_binary_ROC'])
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
