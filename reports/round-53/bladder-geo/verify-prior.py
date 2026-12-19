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
DOI = ['10.3971/j.issn.1000-8578.2023.22.1214','10.3389/fmolb.2021.688298','10.3389/fimmu.2022.909324','10.3892/or.2017.5433']
TERM = DOI+['GSE13507','GSE19423','GSE37815','GSM340542','基因芯片筛选原发性膀胱癌差异表达基因','Identification of a Prognostic Signature Associated With the Homeobox Gene Family for Bladder Cancer','Immunogenomic Characteristics of Cell-Death-Associated Genes with Prognostic Implications in Bladder Cancer']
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
