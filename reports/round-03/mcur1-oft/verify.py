#!/usr/bin/env python3
"""Exact four-field match, including all groups/weeks in the two labelled OFT source panels.
Run: python verify.py --out check  (or --xlsx path/to/41392_2026_2985_MOESM3_ESM.xlsx)
"""
import argparse,csv,hashlib,io,json,itertools,zipfile
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM3_ESM.xlsx';HASH='d13be72d87a061a8c255bbb22f32d1b4fb2a18eb51a94fbac06d2276cffbab9e';NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}

def read_sheet(w,name):
    z=lambda n:ET.fromstring(w.read(n));target=next(s for s in z('xl/workbook.xml').findall('.//s:sheet',NS) if s.get('name')==name).get('{'+NS['r']+'}id');path=next(k.get('Target') for k in z('xl/_rels/workbook.xml.rels') if k.get('Id')==target);path=path[1:] if path.startswith('/') else 'xl/'+path
    ss=[''.join(t.text or '' for t in a.findall('.//s:t',NS)) for a in z('xl/sharedStrings.xml')];d={}
    for c in z(path).findall('.//s:c',NS):
        v=c.findtext('s:v',None,NS)
        if v is not None:d[c.get('r')]=ss[int(v)] if c.get('t')=='s' else D(v)
    return d

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--xlsx',type=Path);a.add_argument('--out',type=Path,default=Path('.'));q=a.parse_args();q.out.mkdir(parents=True,exist_ok=True);b=q.xlsx.read_bytes() if q.xlsx else urlopen(URL,timeout=120).read();source_bytes=len(b);assert hashlib.sha256(b).hexdigest()==HASH
    with zipfile.ZipFile(io.BytesIO(b)) as w:s7=read_sheet(w,'Figure S7');s8=read_sheet(w,'Figure S8')
    A=[];B=[];partial=[]
    for cols,size in [('CIOU',9),('DJPV',10),('EKQW',10),('FLRX',10)]:
        grp=s7[cols[0]+'23']; assert all(s7[c+'23']==grp for c in cols)
        for n in range(size):
            cells=[c+str(24+n) for c in cols];v=tuple(s7[c] for c in cells);assert all(isinstance(k,D) for k in v);A.append((grp,n+1,cells,v))
    for week,cols in [(2,'BC'),(4,'FG'),(5,'JK'),(6,'NO')]:
        assert str(s8[cols[0]+'23']).strip()==str(week)+' W'
        for col in cols:
            grp=s8[col+'24'];
            for n in range(8):
                cells=[col+str(25+ofs+n) for ofs in (0,22,44,66)];v=tuple(s8.get(c) for c in cells)
                if any(x is None for x in v):
                    partial.append({'week':week,'group':grp,'row_in_group':n+1,'missing_cells':[c for c,x in zip(cells,v) if x is None]});continue
                assert all(isinstance(k,D) for k in v);B.append((week,grp,n+1,cells,v))
    pairs=[(a,b) for a,b in itertools.product(A,B) if a[-1]==b[-1]];cnt=Counter((b[0],b[1]) for a,b in pairs);Bcounts=Counter((b[0],b[1]) for b in B);means={g:format(sum(x[-1][0] for x in B if x[:2]==(4,g))/8,'.4f') for g in ['GFP','ShMCUR1']}
    assert len(A)==39 and len(B)==61 and len(pairs)==16 and len(set(a[-1] for a,b in pairs))==16
    with (q.out/'matches.csv').open('w',newline='') as h:
        w=csv.writer(h,lineterminator='\n');w.writerow(['S7d_group','S7d_group_row','S7d_cells','S8e_week','S8e_group','S8e_group_row','S8e_cells','duration_s','center_distance_m','center_crossings','total_distance_m']);
        for a,b in sorted(pairs,key=lambda x:(x[1][1],x[1][2])):w.writerow([a[0],a[1],';'.join(a[2]),b[0],b[1],b[2],';'.join(b[3]),*map(str,b[-1])])
    result={'doi':'10.1038/s41392-026-02985-x','xlsx':{'url':URL,'sha256':HASH,'bytes':source_bytes},'figure_legend_pdf':{'url':'https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM1_ESM.pdf','bytes':4049532,'sha256':'35c28b2bc72fb450f5f75f33259b2a3ddb030916e94b0109998a6d85879f7826','S7b_d_drawing_page':11,'S7_legend_page':12,'S8e_drawing_page':13,'S8_legend_page':14},'S7d_rows':len(A),'S8e_complete_rows':len(B),'S8e_partial_rows_excluded':partial,'cross_pairs':len(A)*len(B),'full_tuple_matches':len(pairs),'distinct_matching_tuples':len(set(a[-1] for a,b in pairs)),'counts':[{ 'week':k[0],'S8e_group':k[1],'S8e_rows':n,'matching_S7d_rows':cnt[k]} for k,n in Bcounts.items()],'S8e_week4_center_duration_mean_s':means,'S7d_group_counts':dict(Counter(a[0] for a in A)),'field_order':['center duration (seconds)','center distance (metres)','center crossings','total distance (metres)']};(q.out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(f'{len(A)} x {len(B)} pairs; {len(pairs)} exact four-field matches')
if __name__=='__main__':main()
