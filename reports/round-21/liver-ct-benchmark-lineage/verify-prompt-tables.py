#!/usr/bin/env python3
"""Check the published binary-segmentation table values, allowing one-decimal display rounding."""
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from urllib.request import Request,urlopen
from hashlib import sha256
import html,json,re

BASE='https://www.nature.com/articles/s41746-026-02371-5/tables/'
TIDS=(1,2,3,4,5,6,7,8,10,11,12)
RND=Decimal('0.05')
def clean(a):
    return re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',a))).strip()

def load(i):
    u=BASE+str(i)
    with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 table replication'}),timeout=16) as f:b=f.read()
    pages=re.findall(r'<table\b[^>]*>(.*?)</table>',b.decode('utf8'),re.I|re.S)
    assert len(pages)==1,(i,len(pages))
    data=[[clean(x) for x in re.findall(r'<t[hd]\b[^>]*>(.*?)</t[hd]>',p,re.I|re.S)]
           for p in re.findall(r'<tr\b[^>]*>(.*?)</tr>',pages[0],re.I|re.S)]
    return i,{'url':u,'html_snapshot_bytes':len(b),'html_snapshot_sha256':sha256(b).hexdigest(),'rows':data}

def H(r,p):
    return 2*r*p/(r+p) if r+p else Decimal(0)

def test(rows):
    cols=rows[0]
    i,j,k=[next(e for e,x in enumerate(cols) if x.startswith(label)) for label in ('Dice','Rec','Prec')]
    d=[]
    for r in rows[1:]:
        a,b,c=[Decimal(r[x]) for x in (i,j,k)]
        hi=H(min(Decimal(100),b+RND),min(Decimal(100),c+RND))
        d.append({'method':r[0],'Dice_display':str(a),'Recall_display':str(b),'Precision_display':str(c),
                'max_common_weight_harmonic_upper':float(hi),'lower_Dice_after_rounding':float(a-RND),
                'gap_percentage_points':float(a-RND-hi),'incompatible_with_same_mask_and_common_weights':a-RND>hi})
    return {'tested':len(d),'incompatible':sum(r['incompatible_with_same_mask_and_common_weights'] for r in d),'models':d}

def norm(x):return x.replace(' (Ours)','')
def row_map(rows):
    labs=['Recall' if 'Rec' in z else 'Precision' if 'Prec' in z else 'Dice' if 'Dice' in z else 'HD95' if 'HD95' in z else z for z in rows[0]]
    return {norm(r[0]):dict(zip(labs[1:],r[1:])) for r in rows[1:]}

if __name__=='__main__':
    with ThreadPoolExecutor(8) as ex:t=dict(ex.map(load,TIDS))
    t3=row_map(t[3]['rows']);t5=row_map(t[5]['rows'])
    print(json.dumps({'sources':t,'same_weights_condition':{i:test(t[i]['rows']) for i in (2,3,4,6,7,11,12)},
        'parallel_published_tables':{'Tables_6_and_12_data_rows_identical':t[6]['rows'][1:]==t[12]['rows'][1:], 'Tables_6_and_12_headers_identical':t[6]['rows'][0]==t[12]['rows'][0],
            'Tables_7_and_11_identical_after_reorder':row_map(t[7]['rows'])==row_map(t[11]['rows']),
            'Tables_3_and_5_common_cells_identical':all(a==t3[k][z] for k,v in t5.items() for z,a in v.items()),
            'Table_8_component_flags_V5_V6':{r[0]:r[1:-1] for r in t[8]['rows'][1:] if r[0].startswith('V5') or r[0].startswith('V6')}},
        },indent=2,ensure_ascii=False))
