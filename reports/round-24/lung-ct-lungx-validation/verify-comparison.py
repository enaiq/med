#!/usr/bin/env python3
"""Check Figure 4 of the international comparison paper (linked source image)."""
import hashlib
import json
from fractions import Fraction
from urllib.request import Request,urlopen

URL = ('https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/'
       'MediaObjects/12911_2024_2820_Fig4_HTML.png')
SHA = '0668e5f4b1a3c8b037cb49862c10f3fa2c6f51c3fed2f4f82360d534547eda08'


def recalc(tp,fn,fp,tn):
    f = Fraction
    return {'n':tp+fn+fp+tn,'n_true_positive':tp+fn,'n_true_negative':tn+fp,
            'accuracy_pct':float(100*f(tp+tn,tp+fn+fp+tn)),
            'precision_pct':float(100*f(tp,tp+fp)),
            'recall_pct':float(100*f(tp,tp+fn)),
            'f1_pct':float(100*f(2*tp,2*tp+fp+fn))}


def main():
    with urlopen(Request(URL,headers={'User-Agent':'Mozilla/5.0'}),timeout=25) as response:
        b = response.read()
    assert hashlib.sha256(b).hexdigest()==SHA
    # Figure 4 transcribed in native orientation: rows true +/-, columns predicted +/-.
    native = {'LIDC':[[201,9],[19,189]], 'LUNA16':[[189,67],[70,174]], 'LUNGx':[[25,9],[12,27]]}
    table_2 = {'LIDC':[93.3,91.36,95.71,93.48],
               'LUNA16':[72.6,72.3,73.82,73.39], 'LUNGx':[71.23,67.56,73.52,70.42]}
    stated_test_counts = {'LUNA16':[250,250],'LUNGx':[36,37]}
    prose_luna = [[188,68],[81,163]]
    prose_lidc = [[201,9],[23,185]]
    d = {
        'figure_sha256':SHA,'figure_bytes':len(b),'figure_rows':native,
        'table_2_percentage_order':['accuracy','precision','recall','f1'],
        'table_2_percentage':table_2,
        'stated_N_P_N_true_counts_order_positive_negative':stated_test_counts,
        'computed_figure_metrics':{k:recalc(*m[0],*m[1]) for k,m in native.items()},
        'Results_paragraph_LUNA16_rows':prose_luna,'computed_paragraph_LUNA16':recalc(*prose_luna[0],*prose_luna[1]),
        'Results_paragraph_LIDC_rows':prose_lidc,'computed_paragraph_LIDC':recalc(*prose_lidc[0],*prose_lidc[1]),
    }
    print(json.dumps(d,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
