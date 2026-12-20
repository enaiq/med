#!/usr/bin/env python3
"""Check the pinned public source-archive outputs and extract the exact cross-case claim metrics."""
from argparse import ArgumentParser
from json import loads,dumps
from hashlib import sha256
from pathlib import Path
from urllib.request import Request,urlopen
from concurrent.futures import ThreadPoolExecutor
here=Path(__file__).resolve().parent
p=ArgumentParser();p.add_argument('--repo-dir',type=Path);p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
manifest=loads((here/'evidence-manifest.json').read_text())
commit=manifest['commit']
name=manifest['repository']
assert name=='enaiq/med'
def load(d):
    filename=d['artifact']
    stem=filename.split('/')[2]+'--'+filename.split('/')[-1]
    if a.repo_dir: b=(a.repo_dir/filename).read_bytes()
    elif a.cache_dir: b=(a.cache_dir/stem).read_bytes()
    else:
        url=f'https://raw.githubusercontent.com/{name}/{commit}/{filename}'
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 evidence cross-check'}),timeout=20) as h:b=h.read()
    assert len(b)==d['bytes'] and sha256(b).hexdigest()==d['sha256']
    assert sha256(f'blob {len(b)}\0'.encode()+b).hexdigest()==d['git_blob_sha256']
    return d['id'],loads(b)
with ThreadPoolExecutor(max_workers=8) as ex:x=dict(ex.map(load,manifest['cases']))
G=x['ACC']['raw_CEL']
assert G['same_gsm']==0 and G['shared_full_cel_hash']==63
assert G['pairwise_tests']==dict(decompressed_full_bytes_equal=63,instrument_file_id_equal=63,intensity_block_hash_equal=63)
H=x['LIGHT']['P_row_permutation']
assert (H['permutations_tested'],H['unique_matching_permutations'],H['rows_matched'],H['rows_matched_as_printed'])==(40320,1,8,0)
P=x['PMP']['images']['comparisons']
A,B=P['PDF_fig4A to PDF_fig4B'],P['JPG_fig4A to JPG_fig4B']
assert (A['ransac_inliers'],B['ransac_inliers'])==(152,126)
C=x['MRI-CURVE']['same_condition_aggregate']
assert C['n_compared']==C['within_1_pct_point']==288
F=x['MRI-CURVE']['all_matching_and_mismatched_panel_pairs']
# Pair identities in the frozen figure metadata are of different naming families.
id0={'2_left':2,'2_right':3,'3_left':4,'3_right':5}
off=[d['mean_absolute_pct_point_difference'] for d in F if int(d['sutton_figure'])!=id0[d['guo_panel']]]
assert min(off)>C['max_absolute_pct_point_difference'] and len(off)==12
M=x['MEL']; fields=[sum(map(len,M[k])) for k in ('patient_and_slide_counts','image_quality','diagnostic_metrics')]
assert fields==[24,6,16] and all(len(d['corresponding_r'])==9 for d in M['exploratory_fixed_crop_luminance_correlations'])
J=x['GLAS']['publisher_figures_same_grid']
assert J['rows_columns']==[4,7] and J['same_col_wrong_row_controls_count']==84
assert J['correlation_range_all_same_grid'][0]>J['same_col_wrong_row_controls_range'][1]
N=x['MEN']; grid=N['fig7']; o=sum(N['matching_cells'].values())
assert (o,len(N['fig6']),grid['matched_cells'],grid['controls'])==(80,8,30,60)
assert grid['correlations'][0]>grid['same_column_wrong_row_range'][1]
idx={
 'commit':commit,'result_files':len(x),'distinct_cases':len(x)-1,
 'ACC':{'matched_original_files':G['shared_full_cel_hash'],'shared_logins':G['same_gsm'],'distinct_label_controls':G['cross_accession_nonmatching_pairs']},
 'LIGHT':{'as_printed_matches':H['rows_matched_as_printed'],'permutations':H['permutations_tested'],'exact_solutions':H['unique_matching_permutations'],'omit_riemersma_CI':x['LIGHT']['sensitivity']['omit_Riemersma']['CI95']},
 'PMP':{'PDF_and_JPEG_inliers':[A['ransac_inliers'],B['ransac_inliers']],'PDF_and_JPEG_r':[A['pixel_pearson_luminance'],B['pixel_pearson_luminance']],'PDF_other_panel':P['PDF_fig4A to PDF_fig4C']['ransac_inliers'],'disclosed_same_tissue_control':P['PDF_2011_fig2 to PDF_2012_fig1A']['ransac_inliers']},
 'MRI':{'n_aligned':C['n_compared'],'max_error_percentage_points':C['max_absolute_pct_point_difference'],'wrong_pairs_min_mean_error':min(off),'source_PDF_JATS_sha256':[v['sha256'] for v in x['MRI-TABLE']['sources'].values()]},
 'MEL':{'table_fields':[24,6,16],'panel_positions':9,'pairwise_fixed_crop_r_range':[min(o for j in M['exploratory_fixed_crop_luminance_correlations'] for o in j['corresponding_r']),max(o for j in M['exploratory_fixed_crop_luminance_correlations'] for o in j['corresponding_r'])]},
 'GLAS':{'same_pos_count':28,'same_pos_r':J['correlation_range_all_same_grid'],'wrong_pos_count':84,'wrong_pos_r':J['same_col_wrong_row_controls_range']},
 'MEN':{'identical_table_cells':o,'trajectories':len(N['fig6']),'figure7_same_positions':grid['matched_cells'],'figure7_wrong_positions':grid['controls'],'figure7_same_pos_r':grid['correlations'],'figure7_wrong_pos_r':grid['same_column_wrong_row_range']}}
print(dumps(idx,ensure_ascii=False,indent=2))
