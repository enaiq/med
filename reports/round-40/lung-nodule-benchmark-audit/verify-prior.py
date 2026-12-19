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
DOI = ['10.7507/1001-5515.202011058','10.1016/j.media.2017.06.015','10.1109/wacv.2018.00079',
       '10.1109/access.2019.2903587','10.1186/s12911-024-02820-9','10.1117/12.2654216','10.1038/s43856-023-00388-5','10.5281/zenodo.3723295']
TERM=DOI+['基于多尺度注意力机制的三维卷积神经网络肺结节检测算法','MS-CSANet','CACNNID','DDDG-GAN','LUNA16',
          'A three dimensional convolutional neural network pulmonary nodule detection algorithm','0.662 0.746 0.815 0.864 0.902']
URL = {
 'Blacklight RNG CSV':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'Metascience RNG':BASE+'europepmc-rng/csv',
 'Metascience supplement':BASE+'europepmc-supplementary-files-scan/csv',
 'Metascience authors':BASE+'authors-with-retractions-scan/csv',
 'Metascience image':BASE+'misc-within-paper-image-scans/csv',
 **{d:('https://api.datacite.org/dois/' if d.startswith(('10.5281/','10.17632/')) else 'https://api.crossref.org/works/')+d for d in DOI},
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
    if k.startswith(('10.5281/','10.17632/')):
        data = json.loads(raw)['data']['attributes']
        record.update({'title':data.get('titles',[]),'version':data.get('version'),
                       'related_identifiers':data.get('relatedIdentifiers',[])})
    elif k in DOI:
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
