#!/usr/bin/env python3
"""Read the versioned Source Data and check every same-time organ pairing in Figure 3a.
Requires openpyxl. Emits summary statistics and cell references only.
"""
import argparse, hashlib, io, itertools, json, statistics
from pathlib import Path
from urllib.request import urlopen
from openpyxl import load_workbook

BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC13216350.1/'
FILE='41392_2026_2736_MOESM2_ESM.xlsx'
XLSX_SHA='7507e5954ea20c5f1264492f7672326251552f605e4705fe5fc63f4ff1a5c6a6'

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--xlsx',type=Path);p.add_argument('--output',type=Path,default=Path('results.json'));a=p.parse_args()
    raw=a.xlsx.read_bytes() if a.xlsx else urlopen(BASE+FILE,timeout=40).read();assert hashlib.sha256(raw).hexdigest()==XLSX_SHA
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    sheet=list(w['Fig 3a'].values);O={}; coords={}
    for block,o in enumerate(['Tumor','Liver','Kidney','Heart','Lung','Spleen']):
        off=block*9; assert sheet[off+1][1]=='Fig. 3a ('+o+')';assert [sheet[off+2][c] for c in [2,5,8]]==['AH-Pep','PEG-NA-Pep','PEG-SA-Pep'];O[o]={};coords[o]={}
        for i,t in enumerate([0,1,6,12,24,48]):
            row=4+off+i; arow=sheet[row-1];assert arow[1]==t;O[o][t]=tuple(arow[2:11]);coords[o][t]=f'C{row}:K{row}'
    counts={};matches=[]
    for t in [0,1,6,12,24,48]:
        pairs=list(itertools.combinations(O,2)); same=[(aa,bb) for aa,bb in pairs if O[aa][t]==O[bb][t]];counts[t]={'paired_organ_vectors':len(pairs),'equal_vectors':len(same)}
        if t>0:
            for aa,bb in same:matches.append({'hour':t,'organ_a':aa,'organ_b':bb,'cells_a':coords[aa][t],'cells_b':coords[bb][t],'equal_cells':9,'source_values':O[aa][t],'means':[statistics.mean(O[aa][t][j:j+3]) for j in (0,3,6)],'sample_sd':[statistics.stdev(O[aa][t][j:j+3]) for j in (0,3,6)]})
    assert len(matches)==1 and matches[0]['hour']==12 and (matches[0]['organ_a'],matches[0]['organ_b'])==('Kidney','Spleen')
    positive={}
    for t,label in [(6,'Fig 3b'),(24,'Fig 3c')]:
        rows=list(w[label].values)[3:9];assert {r[1] for r in rows}==set(O)
        positive[t]={'cells':len(rows)*9,'cell_matches':sum(x==y for r in rows for x,y in zip(r[2:11],O[r[1]][t]))}
    x={'doi':'10.1038/s41392-026-02736-y','xlsx':{'url':BASE+FILE,'bytes':len(raw),'sha256':XLSX_SHA},'figure_image':{'url':BASE+'41392_2026_2736_Fig3_HTML.jpg','bytes':92687,'sha256':'b9f0a6ce28cbdf385da3e818bc82f71121752d5b12ba93a131145df7f99eb6ff'},'sheet':'Fig 3a','group_order':['AH-Pep','PEG-NA-Pep','PEG-SA-Pep'],'counts':counts,'nonzero_time_vector_pairs':sum(counts[h]['paired_organ_vectors'] for h in counts if h>0),'nonzero_time_matches':matches,'same_measurement_positive_controls_Fig3a_vs_panels_b_and_c':positive}
    a.output.write_text(json.dumps(x,indent=2)+'\n')
if __name__=='__main__': main()
