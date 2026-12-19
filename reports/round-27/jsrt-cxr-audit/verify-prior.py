#!/usr/bin/env python3
"""Probe public, finite novelty-index snapshots; neither submit nor contact anyone."""
import csv
import concurrent.futures
import hashlib
import io
import json
import urllib.error
import urllib.request

BASE = 'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/'
DOI = ['10.7507/1001-5515.202211079','10.13976/j.cnki.xk.2020.0242',
       '10.13609/j.cnki.1000-0313.2021.12.023','10.2214/ajr.174.1.1740071','10.1016/j.media.2005.02.002','10.3390/biomedicines10112839']
TERM = DOI + ['PMC10600435','Non-local attention and multi-task learning based lung segmentation','202211079',
             'PMC9687210','基于Mask R-CNN模型的胸片肺结节检测性能评估','CLNDAT_EN','Segmentation02','93.57%']
URL = {
 'Blacklight RNG CSV':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'Metascience RNG':BASE+'europepmc-rng/csv',
 'Metascience supplement':BASE+'europepmc-supplementary-files-scan/csv',
 'Metascience authors':BASE+'authors-with-retractions-scan/csv',
 'Metascience image':BASE+'misc-within-paper-image-scans/csv',
 **{d:'https://api.crossref.org/works/'+d for d in DOI},
}


def verify(item):
    k,url = item
    try:
        req = urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req,timeout=18) as r:
            raw = r.read()
            status = r.status
    except (urllib.error.URLError,TimeoutError) as e:
        return {'check':k,'url':url,'status':str(e)}
    record = {'check':k,'url':url,'status':status,'bytes':len(raw),
              'sha256':hashlib.sha256(raw).hexdigest()}
    if k in DOI:
        data = json.loads(raw)['message']
        record.update({'title':data.get('title',[]), 'update_to':data.get('update-to',[]),
                       'update_policy':data.get('update-policy'), 'relation':data.get('relation',{})})
    else:
        text = raw.decode('utf-8-sig',errors='replace')
        lower = text.casefold()
        row_ct = len(list(csv.reader(io.StringIO(text))))-1
        record.update({'rows':row_ct,'literal_casefold_hits':{term:lower.count(term.casefold()) for term in TERM}})
    return record


if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=len(URL)) as executor:
        print(json.dumps(list(executor.map(verify,URL.items())),indent=2,ensure_ascii=False))
