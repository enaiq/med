#!/usr/bin/env python3
"""Download only manifest-listed journal figure files to a local working directory. Never redistribute files with this report."""
import concurrent.futures,hashlib,json,pathlib,sys,urllib.request,shutil
H=pathlib.Path(__file__).resolve().parent; data=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else H;data.mkdir(exist_ok=True,parents=True)
core=(H/'manifest.json').read_bytes();assert hashlib.sha256(core).hexdigest()=='5e372e0bf13296a901b7748d339a9ac05de51c37e52631d39c222729a0f92283'
if (data/'manifest.json').resolve()!=(H/'manifest.json').resolve():(data/'manifest.json').write_bytes(core)
def get(m):
    dest=data/m['file']
    if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==m['sha256']:return
    with urllib.request.urlopen(m['url'],timeout=70) as f:b=f.read()
    if hashlib.sha256(b).hexdigest()!=m['sha256']:raise ValueError('Hash mismatch: '+m['file'])
    dest.write_bytes(b)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:list(pool.map(get,json.loads(core)))
print('Verified all source figures.')

