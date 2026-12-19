#!/usr/bin/env python3
"""Aggregate audit of Figures 3 and S5/S7; Python 3.11+, NumPy, SciPy, PyMuPDF, Pillow."""
import argparse
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET

import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import label

HERE = Path(__file__).resolve().parent
# Printed in the model boxes in Supplemental Figure S5, page 5. Values are negative MSE scores.
# Array fields: compound, model on the richest visible base branch, ensemble score, best depicted base
# score, number of visible arrows into the ensemble node.
S5 = [
    ("RSL", "LightGBMXT_BAG_L1", -6.2489, -6.6279, 7),
    ("dasatinib", "NeuralNetTorch_BAG_L1", -4.5637, -4.5839, 4),
    ("lovastatin", "NeuralNetTorch_BAG_L1", -2.0365, -2.0600, 3),
    ("TMZ", "LightGBMXT_BAG_L1", -.4755, -.4769, 4),
    ("momelotinib", "NeuralNetTorch_BAG_L1", -1.1449, -1.1449, 1),
    ("BRD-K27986637", "LightGBMLarge_BAG_L1", -.6634, -.6634, 1),
]
# Marker centres read in native pixels of the JPEG layer on article PDF page 7; coordinate origin is
# the image's top left. Order uses the printed Figure 3c legend. S7d is read programmatically below.
NAMES = ("1S3R-RSL-3", "daporinad", "dasatinib", "docetaxel", "erlotinib",
         "JW-55", "lovastatin", "temozolomide", "TGX-221")
LABELS_3B = ("1S3R-RSL-3", "daporinad", "dasatinib", "docetaxel", "erlotinib",
             "lovastatin", "selumetinib", "temozolomide", "trametinib")
Y_3C = np.array([799, 870, 792, 915, 770, 749, 765, 745, 779])
XS_3C = {
    "Original": [212,216,273,144,299,297,283,302,287],
    "RF20": [593,614,662,517,690,696,675,695,676],
    "RF10": [1004,1008,1034,902,1080,1081,1060,1082,1069],
    "RF3": [1396,1393,1451,1294,1468,1472,1456,1474,1461],
}
PUB = [0.87, 0.83, 0.86, 0.88]
ORIG_TICKS = ([734,809.5,884.5],[10,0,-10])
S7_RENDER_DPI = 130
S7_RENDER_TICKS = ([552.,606.5,660.],[10,0,-10])
# Original square marker y (panel 3b) and corresponding source 5 box.
PIX_3B_FOUR = {"RSL":203, "dasatinib":275, "lovastatin":383, "TMZ":451}


def get_inputs(cache, offline):
    cache.mkdir(parents=True, exist_ok=True)
    frozen = json.loads((HERE/'sources.json').read_text())
    p = {}
    for key, row in frozen['replay'].items():
        dest = cache/row['file']
        if not dest.exists():
            if offline:
                raise FileNotFoundError(dest)
            tmp = dest.with_suffix(dest.suffix+'.part')
            request=urllib.request.Request(row['url'],headers={'User-Agent':'MedAggregateAudit/1.0'})
            with urllib.request.urlopen(request,timeout=80) as src, tmp.open('wb') as out:
                while buf:=src.read(2**20):
                    out.write(buf)
            tmp.replace(dest)
        with dest.open('rb') as f:
            digest=hashlib.file_digest(f,'sha256').hexdigest()
        if digest!=row['sha256']:
            raise ValueError(f'Source changed: {dest.name} ({digest})')
        p[key]=dest
    return p


def pinned_source(inp):
    xml=ET.parse(inp['xml'])
    paragraphs=[' '.join(''.join(p.itertext()).split()) for p in xml.iter('p')]
    assert any("outperformed all single algorithms across all compounds" in s for s in paragraphs)
    assert any("3 repeats of 5-fold cross-validation" in s and "mean squared error" in s for s in paragraphs)
    assert any("feature_importance()" in s and "num_shuffle_sets" in s for s in paragraphs)
    assert any("CW468" in s and "exposed to nine compounds" in s for s in paragraphs)
    assert any("upon evaluation with the CW468 dataset" in s and "original GlioML workflow" in s for s in paragraphs)
    trainer=inp['trainer'].read_text().splitlines()
    bag=inp['bag'].read_text().splitlines()
    st=inp['stacker'].read_text().splitlines()
    member=inp['greedy'].read_text().splitlines()
    ens=inp['selection'].read_text().splitlines()
    pred=inp['predictor'].read_text().splitlines()
    assert "X=X, y=y" in trainer[408] and "fit=False" in trainer[411]
    assert "fit=fit, use_orig_features=False" in trainer[519]
    assert "k_fold=1, n_repeats=1" in trainer[525]
    assert "score_with_oof(y=y" in trainer[1142]
    assert "load_oof" in '\n'.join(st)
    assert "get_oof_pred_proba()" in bag[312]
    assert "remove_zero_weight_models" in member[63]
    assert "scores[j] = self._calculate_regret" in ens[112]
    assert "float(ensemble_member[1]) / self.ensemble_size" in ens[198]
    assert "feature_stage='original'" in pred[1858]
    return {'trainer_train_row_path':[408,409,520,525,526],
            'trainer_explicit_valid_row_alternative':412,'trainer_oof_eval':1143,
            'base_oof_eval_lines':[309,316],'remove_zero_weight':64,
            'greedy_uses_labels_for_weight_selection':113,'aggregates_nonnegative_selection_weights':[195,205],
            'feature_importance_default_original':1859}


def s5_oracle(p):
    d=fitz.open(p)
    # Verify page and exact arrangement. The numbers in S5 are printed inside six raster assets.
    page=d[4]
    words=' '.join(page.get_text().split()).lower()
    assert 'only have one contributing stack-one model' in words
    assert 'momelotinib' in words and 'brd-k27986637' in words
    dims=sorted([[i[2],i[3]] for i in page.get_images(full=True)])
    assert dims==[[188,155],[189,155],[602,155],[744,155],[821,155],[1376,155]]
    rows=[]
    for compound,base,e,b,n in S5:
        rows.append({'compound':compound,'visible_best_contributing_model':base,
                     'ensemble_validation_score':e,'best_visible_contributor_score':b,
                     'arrows_into_ensemble':n,'ensemble_minus_contributor':round(e-b,4)})
    assert sum(r['ensemble_minus_contributor']==0 and r['arrows_into_ensemble']==1 for r in rows)==2
    assert sum(r['ensemble_minus_contributor']>0 for r in rows)==4
    ref={r['compound']:r['ensemble_validation_score'] for r in rows}
    matching={n:round(abs(abs(ref[n])-(471-y)*10/431),5) for n,y in PIX_3B_FOUR.items()}
    assert max(matching.values())<.055
    return {'N_paper_compounds':481,'min_displayed_equal_to_a_base':2,
            'maximum_strict_wins_under_documented_all_481_scope':479,
            'image_dimensions_native_px':dims,'boxes':rows,'3b_Original_vs_S5_four_abs_differences':matching}


def r2(x,y):
    return float(np.corrcoef(x,y)[0,1]**2)


def interval_r2(x,y,err_x,err_y):
    # Centering is an orthogonal projection. Each centered measurement perturbation has norm
    # <= sqrt(n)*per-axis error. A ball of radius R around a centered vector rotates its direction
    # by at most asin(R/||v||). Bound the angle folded into [0, pi/2] for absolute correlation.
    x=np.asarray(x,dtype=float);y=np.asarray(y,dtype=float)
    theta=math.acos(min(1.,abs(float(np.corrcoef(x,y)[0,1]))))
    d=math.asin(min(1.,math.sqrt(len(x))*err_x/np.linalg.norm(x-x.mean())))
    d+=math.asin(min(1.,math.sqrt(len(y))*err_y/np.linalg.norm(y-y.mean())))
    return [math.cos(min(math.pi/2,theta+d))**2,math.cos(max(0.,theta-d))**2]


def image_data(p,page,wh):
    d=fitz.open(p); pp=d[page]
    im,= [r for r in pp.get_images(full=True) if tuple(r[2:4])==wh]
    im_bytes=d.extract_image(im[0])['image']
    rgb=np.asarray(Image.open(io.BytesIO(im_bytes)).convert('RGB')).astype(int)
    rect=pp.get_image_rects(im[0])[0]
    return rgb, tuple(rect)


def regression(inp):
    main,_=image_data(inp['article_pdf'],6,(1975,1848))
    assert main.shape==(1848,1975,3)
    yC=np.polyval(np.polyfit(*ORIG_TICKS,1),Y_3C)
    low=int(np.argmax(Y_3C));assert NAMES[low]=='docetaxel'
    orig={}
    for (key,x),printed in zip(XS_3C.items(),PUB):
        x=np.array(x,dtype=float); y=Y_3C
        loo=[r2(np.delete(x,i),np.delete(y,i)) for i in range(len(y))]
        a=r2(x,y)
        assert round(a,2)==printed
        orig[key]={'visible_points':len(y),'published_R2':printed,'plot_read_R2':a,
                   'leave_out_lowest_outcome_R2':loo[low],
                   'leave_one_extremes':[min(loo),max(loo)],
                   'reader_error_2px_full_R2_interval':interval_r2(x,y,2,2),
                   'reader_error_2px_delete_low_R2_interval':interval_r2(np.delete(x,low),np.delete(y,low),2,2)}
    u,rect=image_data(inp['supp_pdf'],6,(501,412))
    u_min=u.min(axis=2);u_max=u.max(axis=2)
    # The main axis/labels are black. Keep light-gray marker interiors in the traced plot ROI.
    mask=(u_max-u_min<8)&(u[:,:,0]>=190)&(u[:,:,0]<=235)
    mask[:90]=False;mask[:,:110]=False;mask[:,432:]=False;mask[314:]=False
    lab,n=label(mask)
    c=[]
    for k in range(1,n+1):
        py,px=np.where(lab==k)
        if len(px)>80:
            c.append((float(px.mean()),float(py.mean()),len(px)))
    assert len(c)==7 and sorted(k for _,_,k in c)==[89,176,176,177,177,178,179]
    cent=np.array(c)[:,:2]
    cR2=r2(*cent.T)
    assert round(cR2,2)==.68
    sf=float(S7_RENDER_DPI)/72
    epix=(rect[1]+(cent[:,1]+0.5)*(rect[3]-rect[1])/412)*sf
    yc=np.polyval(np.polyfit(*S7_RENDER_TICKS,1),epix)
    original_order=sorted(range(9),key=lambda i:yC[i])
    supp_order=np.sort(yc)
    candidate=[]
    for s in itertools.combinations(original_order,len(c)):
        s=np.array(s,dtype=int)
        d=np.abs(yC[s]-supp_order)
        x=np.array(XS_3C['Original'])
        candidate.append({'max_abs_y_difference':float(d.max()),'rmse_y_difference':float(np.sqrt((d*d).mean())),
                          'omitted_original_legend_items':[NAMES[k] for k in range(len(yC)) if k not in s],
                          'original_subset_R2':r2(x[s],Y_3C[s])})
    candidate.sort(key=lambda d:d['rmse_y_difference'])
    # A threshold is just a viable raster alignment sensitivity, not proof of compound identity.
    matches={str(t):[k for k in candidate if k['max_abs_y_difference']<=t] for t in (.35,.5,.65)}
    return {'3c_one_line_four_reads':orig,'3c_lowest_visible_outcome_log2_units':float(yC[low]),
      '3c_lowest_legend_name':NAMES[low],
      'S7d':{'native_image_wh':[501,412],'visible_gray_components':len(c),
             'gray_component_sizes':sorted(k for _,_,k in c),'printed_R2':.68,
             'unweighted_marker_centroid_R2':cR2,
             'reader_error_4px_R2_interval':interval_r2(*cent.T,4,4),
             'visible_y_range_log2_units':[float(yc.min()),float(yc.max())],
             'best_visible_y_alignments':candidate[:2],'alignment_threshold_sensitivity':matches},
      '3b_3c_compound_labels':{'3b_count':len(LABELS_3B),'3c_count':len(NAMES),
              'intersection_count':len(set(NAMES)&set(LABELS_3B)),
              '3b_only':sorted(set(LABELS_3B)-set(NAMES)),'3c_only':sorted(set(NAMES)-set(LABELS_3B))},
      '3a_vs_S7b_base_winners_denominators':[481,466]}


def synthetic():
    # A deterministic analogue of model selection on a fixed OOF prediction matrix (not paper data).
    y=np.arange(4,dtype=float)
    def greedy(P):
        Q=np.zeros(len(y)); k=np.zeros(len(P),dtype=int)
        for i in range(100):
            d=[np.mean((y-(Q+p)/(i+1))**2) for p in P]
            m=min(range(len(P)),key=lambda j:d[j])
            k[m]+=1
            Q+=P[m]
        return k/100
    def audit(P,T):
        w=greedy(P)
        return {'weights':w.tolist(),'same_rows_base_MSE':((P-y)**2).mean(1).tolist(),
                 'same_rows_ensemble_MSE':float(((w@P-y)**2).mean()),
                 'fresh_rows_base_MSE':((T-y)**2).mean(1).tolist(),
                 'fresh_rows_ensemble_MSE':float(((w@T-y)**2).mean())}
    one=audit(np.stack([y+1,y+2]),np.stack([y+1,y+2]))
    two=audit(np.stack([y-1,y+1]),np.stack([y+1,y+3]))
    assert one['weights']==[1,0] and one['same_rows_ensemble_MSE']==1
    assert two['weights']==[.5,.5] and two['same_rows_ensemble_MSE']==0 and two['fresh_rows_ensemble_MSE']==4
    return {'one_contributor_identity':one,'optimized_on_and_scored_same_labels_control':two}


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cache',type=Path,default=HERE/'source_cache')
    a.add_argument('--offline',action='store_true')
    args=a.parse_args()
    roots=get_inputs(args.cache,args.offline)
    out={'pinned_implementation':pinned_source(roots),
         'S5_scores':s5_oracle(roots['supp_pdf']),
         'figure_3_and_S7_analysis':regression(roots),
         'synthetic_controls':synthetic()}
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=='__main__':
    main()
