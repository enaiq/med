#!/usr/bin/env python3
"""Check named baseline fields in issuer PDF tables and the released BA-KD interface."""
import argparse,concurrent.futures,hashlib,json,pathlib,re,subprocess,tempfile
from urllib.request import Request,urlopen
S={
 "bakd-source.pdf":"https://castjournals.cast.org.cn/joweb/zgtxtxxb/CN/PDF/1329401429707567339",
 "pranet-pdf.pdf":"https://arxiv.org/pdf/2006.11392",
 "sun-source.pdf":"https://castjournals.cast.org.cn/joweb/kxjsygc/CN/PDF/1333089866230903149",
 "BA-KD.py":"https://raw.githubusercontent.com/xiaoxiaotuo/BA-KD/f6f9a21d718e1fd5b7384036594baa46cb30600b/BA-KD.py",
}
def get(n,r):
 f=r/n
 with urlopen(Request(S[n],headers={"User-Agent":"Mozilla/5.0"}),timeout=30) as s:
  b=s.read()
 f.write_bytes(b)
def pdf(path):return subprocess.check_output(['pdftotext','-layout',str(path),'-']).decode()
def grab(line,n):return [float(a) for a in re.findall(r"\d\.\d{3}",line)][:n]
def audit(loc):
 root=pathlib.Path(loc);g=pdf(root/'bakd-source.pdf');p=pdf(root/'pranet-pdf.pdf');s=pdf(root/'sun-source.pdf')
 cp=[x for x in p.splitlines() if 'PraNet (Ours)' in x and len(grab(x,8))==6]
 rows=[x for x in g.splitlines() if re.search(r'PraNet\s+0\.\d{3}',x)]
 d={}
 for k,k1,k2 in (('CVC-ClinicDB',1,0),('CVC-ColonDB',2,1),('Kvasir',0,2)):
  v=grab(cp[k1],6);w=grab(rows[k2].split('PraNet',1)[1],4)
  assert w==[v[0],v[1],v[3],v[4]]
  d[k]={"native_PraNet_columns":["mDice","mIoU","weighted_F","S_alpha","E_phi_max","MAE"],
        "native_PraNet_row":v,"BA_KD_columns":["DSC","mIoU","mSen","mSpe"],"BA_KD_reported_PraNet_row":w,
        "published_BA_KD_labeled_as_mSen_mSpe_match_native_S_alpha_E_phi_max":w[2:]==v[3:5]}
 q=pdf(root/'bakd-source.pdf')
 for k in ('CVC-ClinicDB','CVC-ColonDB','Kvasir'):
  m=re.search(r'^\s*'+k+r' +([0-9 ]{3,8}?)\s{2,}(\d+)\s+(\d+)\s+(\d+)',q,re.M)
  if m:d[k]['BA_KD_paper_total_train_test_val']=[int(x.replace(' ','')) for x in m.groups()]
  d[k]['PraNet_release_CVC_Kvasir_test_rows']={'CVC-ClinicDB':62,'CVC-ColonDB':380,'Kvasir':100}[k]
 b=(root/'BA-KD.py').read_text()
 brief=re.findall(r"--(?:train_path|batchsize|decay_rate|decay_epoch)'[\s\S]{1,55}?default=(?:'.*?'|[\d.]+)",b)
 assert all(name in g for name in ('mSen','mSpe','PraNet'))
 print(json.dumps({"native_articles_and_code":{k:{'url':u,'sha256':hashlib.sha256((root/k).read_bytes()).hexdigest()}
                 for k,u in S.items()},
   "BA_KD_metric_lineage":d,"published_BA_KD_cli_defaults_excerpts":brief,
   "Sun_paper_text_checks":{
     "names_three_external_subsets":all(x in s for x in ('CVC-ColonDB','CVC-300','ETIS-LaribPolypDB')),
     "explicit_PraNet_partition_phrase_starts":bool(re.search(r'采用与\s*PraNet\s*相同',s)),
     "print_CVC_ColonDB_380_and_CVC300_60_in_dataset_table_preserve":bool(
        re.search(r'CVC-ColonDB[^\n]+\b380\b',s) and re.search(r'CVC-300[^\n]+\b60\b',s))}},indent=2,ensure_ascii=False,sort_keys=True))
def main():
 p=argparse.ArgumentParser();p.add_argument('--source-dir',type=pathlib.Path);a=p.parse_args()
 if a.source_dir:audit(a.source_dir)
 else:
  with tempfile.TemporaryDirectory(prefix="audit-r37-pdfs") as r:
   d=pathlib.Path(r)
   with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda k:get(k,d),S))
   audit(d)
if __name__=='__main__':main()
