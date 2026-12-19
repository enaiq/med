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
DOI = ['10.1038/s41746-026-02830-z','10.3389/fphar.2025.1564339','10.1093/nar/gkz1007','10.1093/nar/gkab836','10.1093/bib/bbab390','10.1186/s12859-026-06665-z','10.1016/S1875-5364(25)60942-3']
TERM = DOI+['DSimSynergy','MD-Syn','DrugCombDB','Harmonizing across datasets','One-hot news']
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
