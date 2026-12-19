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
DOI = ['10.1002/cac2.70021','10.1038/s41598-025-94931-0','10.18632/aging.102556','10.1016/j.cell.2017.09.028','10.1038/s41467-021-26299-4']
TERM = DOI+['Relative expression orderings based prediction of treatment response to Anti-PD-1 immunotherapy in advanced melanoma','Immunosuppressive JAG2+ tumor-associated neutrophils hamper PD-1 blockade response in ovarian cancer','Robust immunoscore model to predict the response to anti-PD1 therapy in melanoma','GSE91061','GSE115821','GSE168204']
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
