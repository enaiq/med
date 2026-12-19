#!/usr/bin/env python3
"""Aggregate PRJNA597654 run metadata from NCBI and ENA, no read sequences."""
import argparse,collections,csv,hashlib,io,json,re,statistics,urllib.parse,urllib.request
from pathlib import Path
P='PRJNA597654'
NCBI='https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc='+P
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?'+urllib.parse.urlencode(dict(
 accession=P,result='read_run',
 fields='run_accession,study_accession,experiment_accession,sample_accession,secondary_sample_accession,sample_alias,experiment_title,study_title,scientific_name,library_source,library_strategy,library_selection,first_public,read_count,base_count',format='tsv'))
PAPERS={
 'original_article_pdf':{'loc':'https://pmc-oa-opendata.s3.amazonaws.com/PMC8169837.1/PMC8169837.1.pdf','sha256':'e1bd02de3c67b969cfabdbf09c0b1aed66e0da207e59c5a991485e2be889b287'},
 'publisher_fig2':{'loc':'https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41422-020-00451-z/MediaObjects/41422_2020_451_Fig2_HTML.png','sha256':'55530f676bbc404371b2c6e0b4151700b49e82866ee8eac4e9b21b23d1a02bfe'},
 'publisher_s2_pdf':{'loc':'https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41422-020-00451-z/MediaObjects/41422_2020_451_MOESM2_ESM.pdf','sha256':'7903c6d84acbb7bc716643caf49586f507a3486a42f55434495ffde9f8a6a116'}
}

def sha(b): return hashlib.sha256(b).hexdigest()
def get(url,loc):
 if loc.is_file(): return loc.read_bytes()
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=45) as r:
  b=r.read()
 loc.write_bytes(b)
 return b

def rec(b,sep):
 return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter=sep))

def summarize(rows):
 x=[int(r['spots']) for r in rows]
 return {'n':len(rows),
         'mean_spots':statistics.mean(x),'sample_std_spots':statistics.stdev(x),
         'mean_mate_reads':2*statistics.mean(x),'sample_std_mate_reads':2*statistics.stdev(x),
         'min_spots':min(x),'max_spots':max(x),
         'total_spots':sum(x),'paired_model_counts':dict(collections.Counter(r['Model'] for r in rows)),
         'spots_with_mates_count_equals_spots_and_300_bases_per_spot':
          sum(int(r['spots_with_mates'])==s and int(r['bases'])==300*s and r['LibraryLayout']=='PAIRED' for r,s in zip(rows,x))}

def run(ncbi,en):
 a=rec(ncbi,',')
 b={r['run_accession']:r for r in rec(en,'\t')}
 assert len(a)==len(set(r['Run'] for r in a))==len(b)
 assert set(b)=={r['Run'] for r in a}
 for r in a:
  assert (r['spots'],r['bases'],r['LibraryStrategy'],r['SampleName'],r['Experiment']) == tuple(b[r['Run']][k] for k in ('read_count','base_count','library_strategy','sample_alias','experiment_accession'))
 R=[v for v in a if v['LibraryStrategy']=='RNA-Seq']
 W=[v for v in a if v['LibraryStrategy']=='WXS']
 fate_rule=r'(?:TNP|TN|V|WT)-(?:M[012]|End)(?:-\d+)?'
 F=[v for v in R if re.fullmatch(fate_rule,v['SampleName'])]
 xen=[v for v in F if not v['SampleName'].endswith('-M0')]
 end=[]
 for g in ('TN','TNP','V'):
  rr=[r for r in F if re.fullmatch(rf'{g}-End(?:-\d+)?',r['SampleName'])]
  end.append({'group':g,'n':len(rr),'samples':[r['SampleName'] for r in sorted(rr,key=lambda t:t['SampleName'])],
              'mean_spots':statistics.mean(int(r['spots']) for r in rr)})
 ex={}
 for q in ['SRR10801890','SRR10801889','SRR10829311','SRR11149094']:
  v=next(w for w in a if w['Run']==q)
  ex[q]={k:v[k] for k in ('Run','Experiment','SampleName','spots','bases','Model','LibraryStrategy')}
 return { 'project':P,'sources':{'ncbi':{'url':NCBI,'sha256':sha(ncbi)},'ena':{'url':ENA,'sha256':sha(en)}},
          'article_and_figures':PAPERS,'run_accessions_numeric_and_names_match_both_archives':len(a),
          'eligibility_rule_RNA_fate_time_series_sample_alias':fate_rule,
          'all_RNA_Seq_runs':summarize(R),'fate_RNA_Seq_runs':summarize(F),
          'fate_RNA_Seq_with_no_M0':summarize(xen),'WXS_runs':summarize(W),
          'End_label_breakdown':end,'archive_examples':ex }

def main():
 p=argparse.ArgumentParser(__doc__)
 p.add_argument('--cache',type=Path,default=Path('.prjna597654-source'))
 args=p.parse_args()
 args.cache.mkdir(exist_ok=True,parents=True)
 print(json.dumps(run(get(NCBI,args.cache/'ncbi-run.csv'),get(ENA,args.cache/'ena.tsv')),ensure_ascii=False,indent=2))
if __name__=='__main__': main()
