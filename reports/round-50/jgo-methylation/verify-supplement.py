#!/usr/bin/env python3
"""Recount original JGO DMR supplementary rows and the reported split units."""
import collections,hashlib,json,math,re,sys
from pathlib import Path
import xlrd
p=Path(sys.argv[1]); x=p/'jgo-tables.xls'; pdf=p/'jgo-original.pdf'
w=xlrd.open_workbook(x); s=w.sheet_by_index(0)
assert s.cell_value(0,0)=='TCGA-DMRs' and s.cell_value(0,8)=='ICGC-DMRs'
assert s.cell_value(1,6)==s.cell_value(1,14)=='FDR'
probes=['cg10547050','cg08823209','cg03306374','cg09568464']
delta={}
all_stats={}
for a,name in [(0,'TCGA'),(8,'ICGC')]:
 b=collections.defaultdict(list)
 for row in range(2,s.nrows):
    f=s.row_values(row)[a:a+7]
    for q in re.findall(r'(?:^|\|)(cg\d{8})(?=$|\|)',str(f[0]))[-1:]:
      if isinstance(f[4],float) and isinstance(f[6],float) and math.isfinite(f[6]):
        b[q].append({'excel_row_1_based':row+1,'raw_P':f[4],'FDR':f[6],'label_logFC':f[1]})
 rows=[r for v in b.values() for r in v]
 all_stats[name]={'CpG_rows':len(rows),'unique_CpG':len(b),'rows_FDR_lt_05':sum(q['FDR']<.05 for q in rows),
    'unique_CpG_FDR_lt_05':sum(any(q['FDR']<.05 for q in v) for v in b.values()),
    'rows_nominal_P_lt_05':sum(q['raw_P']<.05 for q in rows),'lowest_printed_FDR':min(q['FDR'] for q in rows),
    'diagnostic_four_candidates':{k:b.get(k,[]) for k in probes}}
 delta[name]=b
u,v=delta.values(); k=u.keys()&v.keys()
both={z for z in k if min(r['FDR'] for r in u[z])<.05 and min(r['FDR'] for r in v[z])<.05}
tc=[184,10]; ia=[261,25]
tr=[222,18]; va=[223,17]
assert [sum(q) for q in zip(tc,ia)]==[sum(q) for q in zip(tr,va)]
def sha(z):
 with z.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps({'original_sources':{'PDF_sha256':sha(pdf),'Supplement_1_XLS_sha256':sha(x)},
  'published_Supplement_1':all_stats,'CpG_ids_common_by_literal_id':len(k),'common_CpGs_FDR_lt_05_in_both':len(both),
  'original_characterized_labels':{'TCGA_tumor_normal':tc,'ICGC_tumor_normal':ia,'training_tumor_normal':tr,'validation_tumor_normal':va,
    'at_least_ICGC_tumor_and_normal_training':[p-q for p,q in zip(tr,tc)],
    'at_least_ICGC_tumor_and_normal_validation':[p-q for p,q in zip(va,tc)],
    'published_Fig4D_AUC':[.984,.988]}},sort_keys=True,indent=2))
