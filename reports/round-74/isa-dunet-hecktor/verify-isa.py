#!/usr/bin/env python3
"""R74: rounded published values and disjoint cohort arithmetic (stdlib only)."""
import json
from decimal import Decimal as D

# 《集成技术》2023 pp.96–104, Methods §2.1, Table 1–3; exact displayed decimals.
rows = {
    '2D-UNet': ('0.732', '7.277', '0.746', '0.804', '0.615'),
    '3D-UNet': ('0.756', '5.927', '0.816', '0.763', '0.647'),
    'Residual-UNet': ('0.752', '6.213', '0.825', '0.755', '0.642'),
    'Dense-UNet': ('0.750', '9.745', '0.843', '0.738', '0.638'),
    'SA-DUNet': ('0.760', '7.551', '0.834', '0.772', '0.649'),
    'ISA-DUNet': ('0.782', '5.661', '0.846', '0.783', '0.675'),
}
published_comparators = {
    'Iantsen_2020_ref27': ('0.772', '6.428'),
    'Xie_Peng_2020_ref28': ('0.766', '7.218'),
}
# First/second round organizer peer-reviewed tables 3 and B.7, respectively.
official_2020_test = {'Iantsen_2020_ref27': ('0.7591','3.27'),
                      'Xie_Peng_2020_ref28': ('0.7355','3.27')}
official_2021_xie = ('0.7785','3.0882')
isa = ('0.782','5.661')
modality = {'CT': ('0.628','6.752'), 'PET': ('0.745','5.456'), 'PET-CT': isa}
cohorts_2021 = {'development':{'HGJ':55,'HMR':18,'CHUS':72,'CHUM':56,'CHUP':23},
                'test':{'CHUV':53,'CHUP':48}}
development = sum(cohorts_2021['development'].values())
test = sum(cohorts_2021['test'].values())
local_train, local_test = 180, development-180
new_center_train = cohorts_2021['development']['CHUP']
assert (development, test) == (224,101)

def diff(lhs, rhs):
    return [str(D(a)-D(b)) for a,b in zip(lhs,rhs)]

def nearest_dice_jaccard(d, j):
    # Exact voxel pooling: J=D/(2-D). Macro can differ by Jensen's inequality.
    eps = D('.0005')
    j_from_d_lo = (d-eps) / (2-d+eps)
    j_from_d_hi = (d+eps) / (2-d-eps)
    return j_from_d_lo <= j+eps and j_from_d_hi >= j-eps

def harmonic(a, b):
    return 2*a*b/(a+b)

checked = {}
for key,row in rows.items():
    d,hd,r,p,j = map(D,row)
    eps = D('.0005')
    checked[key] = {'dice_jaccard_common_pool_compatible': nearest_dice_jaccard(d,j),
                    'equal_weight_macro_necessary_bounds_compatible':
                        (d-eps <= harmonic(r+eps,p+eps) and
                         (d-eps)/(2-d+eps) <= j+eps <= min(p+eps,r+eps,d+eps)+2*eps)}
# Positive control: Abstract improvements match column labels and ratios.
base,ours = map(lambda row: list(map(D,row)), (rows['2D-UNet'],rows['ISA-DUNet']))
relative = [str((D(100)*(ours[i]-base[i])/base[i]).quantize(D('.1'))) for i in (0,2,4)]
assert relative == ['6.8','13.4','9.8']
assert not any(x['dice_jaccard_common_pool_compatible'] for x in checked.values())
assert all(x['equal_weight_macro_necessary_bounds_compatible'] for x in checked.values())
print(json.dumps({
  'cohort_counts': {
      'official_2021':cohorts_2021,
      'reported_local_train_and_test': [local_train, local_test],
      'local_test_as_percent_of_official_development': str((D(100)*local_test/development).quantize(D('.01'))),
      'official_blind_2021_in_local_180_plus_44_if_description_applied':0,
      'old_four_centers_minimum_by_local_role':{'train':local_train-new_center_train,'test':local_test-new_center_train},
      'old_test_CHUV_in_2021_test':53},
  'metrics_order': ['DSC','HD95'],
  'comparison_Table_2': {
    k: {'printed': list(v), 'original_2020_organizer_CHUV_53': list(official_2020_test[k]),
        'printed_minus_official':diff(v,official_2020_test[k]),
        'ISA_minus_printed':diff(isa,v),
        'ISA_minus_2020_organizer_cross_protocol':diff(isa,official_2020_test[k])}
        for k,v in published_comparators.items()
  },
  'Xie_Peng_2021_original_101': {'reported':list(official_2021_xie),
        'ISA_minus_cross_protocol':diff(isa,official_2021_xie)},
  'Table_3_modalities': {'printed':modality,'PET_CT_minus_PET':diff(isa,modality['PET']),
                        'best_HD95':min(modality,key=lambda k:D(modality[k][1]))},
  'Table_1_metric_checks':checked,
  'Abstract_relative_improvements_DSC_recall_Jaccard_pct':relative,
  'Table_1_Precision_vs_2D_UNet_change':str(ours[3]-base[3]),
  'Table_1_HD95_vs_2D_UNet_change':str(ours[1]-base[1])
},ensure_ascii=False,sort_keys=True,indent=2))
