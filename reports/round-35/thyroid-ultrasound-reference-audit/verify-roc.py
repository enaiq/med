#!/usr/bin/env python3
"""Figure 2: single-threshold AUC reconstruction and conditional paired DeLong checks."""
import argparse
import hashlib
from pathlib import Path
from itertools import product
from math import comb,erfc,sqrt
import json

# bo et al., printed Table 3 plus Figure 2 / external result section.
POS,NEG=100,109
COUNTS={'AI':(89,96),'junior':(82,90),'senior':(90,105)}
PAPER={'AI':(.885,.842,.929),'junior':(.823,.771,.875),'senior':(.932,.897,.966)}
PRINTED_P={'junior':.022,'senior':.096}
Z95=1.959963984540054
def compatible(x,y):return abs(x-y)<.0005
def area(numer):
    sen,spe=[k/n for k,n in zip(numer,(POS,NEG))]
    auc=(sen+spe)/2
    se=sqrt(.25*(sen*(1-sen)/(POS-1)+spe*(1-spe)/(NEG-1)))
    return auc,se,[auc-Z95*se,auc+Z95*se],[1-spe,sen]
def diff_values(a,b,n):
    for joint_correct in range(max(0,a+b-n),min(a,b)+1):
        d=a+b-2*joint_correct
        dbar=(a-b)/n
        yield joint_correct,d,(d/n-dbar**2)/(n-1)
def paired_results(ref,other,printed_p):
    vals=[]
    delta=area(ref)[0]-area(other)[0]
    for t,n in product(diff_values(ref[0],other[0],POS),diff_values(ref[1],other[1],NEG)):
        variance=(t[2]+n[2])/4
        p=erfc(abs(delta)/sqrt(2*variance))
        d=t[1]+n[1]; signed_diff=sum(ref)-sum(other)
        mcn=min(1.,2*sum(comb(d,i) for i in range((d-abs(signed_diff))//2+1))/2**d)
        vals.append({'exact_threshold_accuracy_McNemar_p_at_this_pairing':mcn,'joint_correct_malignant_and_benign':[t[0],n[0]],
                     'discordant_correctness_malignant_and_benign':[t[1],n[1]],'paired_DeLong_two_sided_p':p})
    return {'feasible_joint_marginal_combinations':len(vals),
            'paired_p_range':[min(v['paired_DeLong_two_sided_p'] for v in vals),
                              max(v['paired_DeLong_two_sided_p'] for v in vals)],
            'printed_p':printed_p,
            'combinations_matching_printed_p_to_3dp':[v for v in vals if compatible(v['paired_DeLong_two_sided_p'],printed_p)]}
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("--pdf",type=Path,help="optional original publisher PDF for checking the Figure 2 image payload")
    args=parser.parse_args()
    origin=(57.,344.)
    right_top=(393.,8.)
    manually_digitized={'AI':(97.,45.),'junior':(116.,69.),'senior':(69.,42.)}
    figure={'figure_image_dimensions':[408,393],'manual_origin_and_top_right_pixels':[origin,right_top],
            'publisher_expected_pdf_sha256':'0ae8bdbb0f5edccbea68a0b0fa3c4f4dad516a9e5e3129b2f717cc9e77a3754f',
            'publisher_expected_figure_2_image_sha256':'5dd92d6f2bf3f1c7cfd6b3347256fcfd0afb9c210a5606dba52d24e55de08b2c'}
    if args.pdf:
        import fitz
        src=args.pdf.read_bytes()
        assert hashlib.sha256(src).hexdigest()==figure['publisher_expected_pdf_sha256'], 'publisher PDF digest differs'
        doc=fitz.open(stream=src,filetype="pdf")
        candidates=[x[0] for x in doc[4].get_images() if list(x[2:4])==figure['figure_image_dimensions']]
        assert len(candidates)==1
        figure.update(publisher_actual_pdf_sha256=hashlib.sha256(src).hexdigest(),
                      publisher_actual_figure_2_image_sha256=hashlib.sha256(doc.extract_image(candidates[0])['image']).hexdigest())
        assert figure['publisher_actual_figure_2_image_sha256']==figure['publisher_expected_figure_2_image_sha256'], 'Figure 2 image digest differs'
    results={}
    for key,m in COUNTS.items():
        a,s,ci,point=area(m)
        point_px=[origin[j]+(right_top[j]-origin[j])*point[j] for j in range(2)]
        results[key]={'manual_interior_vertex_pixels':manually_digitized[key],
                      'predicted_interior_vertex_pixels':point_px,
                      'manual_minus_predicted_pixels':[x-y for x,y in zip(manually_digitized[key],point_px)],
                      'TP_and_TN':m,'hard_binary_auc':a,'DeLong_se':s,'DeLong_95CI':ci,
                      'interior_ROC_coordinate_fpr_tpr':point,'printed_auc_and_ci':PAPER[key],
                      'all_three_match_to_3dp':all(compatible(x,y) for x,y in zip([a,*ci],PAPER[key]))}
    print(json.dumps({'figure2_image':figure,'figure2_ROC_binary_score':results,'paired_sensitivity':{
       k:paired_results(COUNTS['AI'],COUNTS[k],v) for k,v in PRINTED_P.items()}},indent=2,sort_keys=True))
