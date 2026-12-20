#!/usr/bin/env python3
"""Published GlaS/CRAG panels and summary arithmetic, no patient-level outputs."""
import argparse, hashlib, json, math, subprocess, tempfile
from pathlib import Path
from decimal import Decimal
from collections import Counter
import numpy as np
from lxml import html
from PIL import Image

HERE=Path(__file__).resolve().parent
X=(77,214,347,479,610,740,869)
Y=(67,200,334,467)
HALF=49

def sh(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def array(path):
    a=np.array(Image.open(path).convert('RGB'))
    assert a.shape==(572,937,3)
    return a

def panel(cx,cy,arr):
    return arr[cy-HALF:cy+HALF,cx-HALF:cx+HALF]

def compare_figures(left,right):
    a=array(left); b=array(right)
    ga=a.mean(2); gb=b.mean(2)
    rows=[];controls=[];control_by_column=[]
    for yi,y in enumerate(Y):
        rr=[]
        for xi,x in enumerate(X):
            z=panel(x,y,ga)
            z=z-z.mean()
            nz=np.sqrt(np.sum(z*z))
            def align(cy):
                best=(-float('inf'),0,0)
                for dx in range(-8,9):
                    for dy in range(-5,6):
                        p=panel(x+dx,cy+dy,gb)
                        q=p-p.mean()
                        rs=float(np.sum(z*q)/np.sqrt(np.sum(q*q))/nz)
                        if rs>best[0]:
                            best=(rs,dx,dy)
                return best
            r,dx,dy=align(y)
            c=panel(x,y,a).astype(float)
            d=panel(x+dx,y+dy,b).astype(float)
            rr.append({'r':round(r,6),'dx':dx,'dy':dy,
                       'rgb_MAE':round(float(np.mean(np.abs(c-d))),6)})
            controls.extend(align(other)[0] for other in Y if other!=y)
        rows.append(rr)
    vals=lambda b:[round(min(b),6),round(max(b),6)]
    return {'substrate':'publisher PDF physical page 8, Fig.5 and Fig.6',
        'embedded_bitmap_size': [937,572],
        'pdf_image_object_numbers': [61,63],
        'rows_columns': [4,7],
        'centres_xy_from_zero_top_left': {'x':X,'y':Y},
        'window_width_height': [2*HALF,2*HALF],
        'max_translation_x_y':[8,5],
        'correlation_range_all_same_grid':vals([t['r'] for q in rows for t in q]),
        'correlation_range_four_histology_inputs': vals([q[0]['r'] for q in rows]),
        'correlation_range_remaining_24_masks': vals([t['r'] for q in rows for t in q[1:]]),
        'same_col_wrong_row_controls_count':len(controls),
        'same_col_wrong_row_controls_range':vals(controls),
        'native_pdfimage_rgb_png_sha256':[sh(left),sh(right)],
        'cell_results_top_to_bottom_left_to_right':rows}

def comparison(p,use_cache=False):
    if use_cache:
        return compare_figures(p/'native-000.png',p/'native-001.png')
    with tempfile.TemporaryDirectory() as t:
        a=Path(t)/'native'
        subprocess.run(['pdfimages','-f','8','-l','8','-png',str(p/'bfmse.pdf'),str(a)],check=True)
        return compare_figures(Path(t)/'native-000.png',Path(t)/'native-001.png')

def bfmse(v):
    aa=v['table4']['ours'][0]; cc=v['table5_CRAG_F1_Dice_H']['ours']
    best=[min(q[0][-1] for m,q in v['table4'].items() if m!='ours'),
          min(q[-1] for m,q in v['table5_CRAG_F1_Dice_H'].items() if m!='ours')]
    current=[aa[-1],cc[-1]]
    dist=[]
    for base,new,headline in zip(best,current,v['abstract_claimed_H_improvement_percent']):
        dist.append({'nearest_printed_other':base,'ours':new,
            'absolute_distance_drop':round(base-new,6),
            'relative_reduction_pct':round(100*(base-new)/base,6),
            'abstract_pct':headline})
    ranks={k:{'sum_of_six_printed_ranks':sum(q[1]),'printed_sum':q[2]} for k,q in v['table4'].items()}
    dice_gaps={k:round(100*(c[1]-cc[1]),6) for k,c in v['table5_CRAG_F1_Dice_H'].items() if k!='ours'}
    return {'GlaS_ours_testA_F1_Dice_H':[aa[0],aa[2],aa[4]],
            'GlaS_ours_testB_F1_Dice_H':[aa[1],aa[3],aa[5]],
            'CRAG_ours_F1_Dice_H':cc,
            'abstract_GlaS_F1_Dice_H':v['abstract_glas_F1_Dice_H'],
            'abstract_CRAG_F1_Dice_H':v['abstract_crag_F1_Dice_H'],
            'H_reduction_recalculated':dist,'CRAG_baseline_Dice_advantage_percentage_points':dice_gaps,
            'rank_sums_from_printed_component_ranks':ranks,
            'GlaS_official_reference_grade_layout_reproduced_by_table2':v['table2_train_testA_testB_grade'],
            'CRAG_train_test_as_in_official_release_and_table3':v['table3_train_test'],
            'as_printed_equation_10_nonempty_range':[1,2],
            'toy_masks_size_A_size_B_overlap_union':[4,4,2,6],
            'toy_printed_union_vs_standard_intersection':[1.5,0.5]}

def mean_metric(record):
    def b(v,fac):
        d=Decimal(v);w=Decimal(10)**d.as_tuple().exponent/2
        return float((d-w)/fac),float((d+w)/fac)
    name,d,j,metric_scale=record
    dL,dH=b(d,metric_scale);jL,jH=b(j,metric_scale)
    f=lambda x:2*x/(1+x)
    z='below_iou' if dH<jL else 'above_harmonic_upper' if dL>f(jH) else 'in_bounds'
    return {'method':name,'Dice_printed':d,'IoU_printed':j,'scale':metric_scale,
      'test':z, 'least_gap_pp':round(100*max(0,jL-dH,dL-f(jH)),6),
      'permitted_Dice_to_display_scale':[round(metric_scale*jL,8),round(metric_scale*f(jH),8)]}

def collect(r,method_codes):
    t=[mean_metric(x) for x in method_codes]
    return {'rows':len(t),
            'in_bounds_rows':sum(k['test']=='in_bounds' for k in t),
            'excluded_by_equal_unit_equal_weight_and_empty_rule':[
            {'comparison':y,**x} for y,x in zip(r,t) if x['test']!='in_bounds']}

def gai(p,v):
    s=html.parse(str(p))
    tabs=[]
    for tb in s.xpath('//table'):
        v0=[[' '.join(q.text_content().split()) for q in r.xpath('./td|./th')] for r in tb.xpath('.//tr')]
        if v0 and v0[0][0] in ('Dataset','Variants'):
            tabs.append(v0)
    assert list(map(len,tabs))==[10,10,10,10,8,5,8]
    d=v['table_dataset_order'];lab=[];rec=[]
    for i,t in enumerate(tabs,1):
        if i<=4:
            for r in t[1:]:
                name=r[-6].split(' (')[0]
                lab.append(f'Table {i}, {d[i-1]}')
                rec.append((name,r[-5],r[-4],1))
        else:
            for r in t[3:]:
                for k in range(4):
                    l=r[-8+2*k:-8+2*k+2] if k<3 else r[-2:]
                    lab.append(f'Table {i}, {d[k]}')
                    rec.append((r[0],l[0],l[1],1))
    out=collect(lab,rec)
    out.update({'official_named_source_ROIs':v['declared_original_GlaS_images'],
      'printed_train_test':v['declared_train_test'],
      'split_total_minus_named_source':sum(v['declared_train_test'])-v['declared_original_GlaS_images'],
      'GlaS_ours_IoU_table1':tabs[0][-1][-4],
      'GlaS_ours_IoU_text':v['GLAS_main_prose_MeanIoU'],
      'ISIC_UNet_Dice_IoU_table2':tabs[1][1][-5:-3],
      'ISIC_backbone_Dice_IoU_table5':tabs[4][3][-6:-4]})
    return out

def wang(v):
    ret={}
    for key,d in v.items():
        if isinstance(d,dict):
            ret[key]=collect([key]*len(d),[(m,j[1],j[0],100) for m,j in d.items()])
    l=v['table3_J_D_pairs_SJTU_then_GlaS']
    for i,k in ((0,'table3_SJTU'),(2,'table3_GlaS')):
        ret[k]=collect([k]*len(l),[(f'row {j+1}',r[i+1],r[i],100) for j,r in enumerate(l)])
    ret['ours_SJTU_Table1_Dice'] = v['table1_SJTU_J_D']['VMDC-Unet'][1]
    ret['ours_SJTU_main_text_Dice'] = v['SJTU_Dice_main_prose']
    ret['ours_SJTU_Table3_Dice'] = l[-1][1]
    _,N,tr,te=v['SJTU_raw_images_and_halves_train_test']
    ret['conditional_uniform_half_image_test_pair_overlap'] = {
        'expected_share':round(tr/(N-1),9),'expected_test_halves':round(te*tr/(N-1),6)}
    return ret

def main():
    q=argparse.ArgumentParser()
    q.add_argument('--cache',type=Path,required=True)
    q.add_argument('--native-cache',action='store_true')
    q=q.parse_args();p=q.cache
    inp=json.loads((HERE/'source-values.json').read_text())
    out={'publisher_figures_same_grid':comparison(p,q.native_cache),
         'bfmse_publisher_table_audit':bfmse(inp['bfmse']),
         'gai_stated_split_and_compatible_mean_checks':gai(p/'glseg.html',inp['gai']),
         'wang_published_table_checks':wang(inp['wang']),
         'input_pdf_checksums':{k:sh(p/k) for k in ('bfmse.pdf','glseg.pdf','wang.pdf')}}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
if __name__=='__main__':main()
