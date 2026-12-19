import concurrent.futures as f,hashlib,json,pathlib,urllib.request as u
from datetime import datetime,timezone
P=pathlib.Path('cell_research')
P.mkdir(exist_ok=True)
clips={
  ('PMC11701123','41422_2024_1025'):range(10,17),
  ('PMC8169837','41422_2020_451'):[10],
  ('PMC7608385','41422_2020_355'):range(15,23),
  ('PMC7784929','41422_2020_374'):[16,18,19,21],
  ('PMC7608415','41422_2020_353'):[13,14],
}
def fetch(j):
 (pmc,tag),n=j
 name=f'{tag}_MOESM{n}_ESM.xlsx'
 url=f'https://pmc-oa-opendata.s3.amazonaws.com/{pmc}.1/{name}'
 record=dict(pmc=pmc,filename=name,url=url)
 for _ in range(3):
  try:
   with u.urlopen(url,timeout=20) as r:
    cap=25*1024*1024
    if int(r.headers.get('Content-Length') or 0)>cap: return dict(record,status='over-cap')
    data=r.read(cap+1)
   if len(data)>cap: return dict(record,status='over-cap')
   if not data.startswith(b'PK'): return dict(record,status='not-XLSX')
   (P/name).write_bytes(data)
   return dict(record,status='ok',bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
  except Exception as exc: error=str(exc)
 return dict(record,status='error',error=error)
jobs=[(a,n) for a,b in clips.items() for n in b]
with f.ThreadPoolExecutor(max_workers=12) as pool: results=list(pool.map(fetch,jobs))
(P/'manifest.json').write_text(json.dumps(dict(checked=datetime.now(timezone.utc).isoformat(),files=results),indent=2))
for z in results: print(z['filename'],z['status'],z.get('bytes'),z.get('error'),flush=True)
