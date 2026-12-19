#!/usr/bin/env python3
"""Raw paths:
  china26.pdf: https://www.yxh408.com/standards/download.html?id=1962
  burgos.html: https://oup.silverchair-cdn.com/article-minimal/8044855
  burgos-abs.xml: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=40036375&retmode=xml
  fuertes-author.pdf: https://scienhub.org/uploads/2022/03/Irene-Fuertes.pdf
  richel.xml: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20716208&retmode=xml
  rodriguez.xml: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38217494&retmode=xml
Fuertes publisher abstract values: https://journals.sagepub.com/doi/10.1177/0956462419864506
"""
import argparse
import hashlib
from html import unescape
import json
from pathlib import Path
import re
import subprocess
import unicodedata
from xml.etree import ElementTree as E

def norm(s):
    return re.sub(r'\s+','',unicodedata.normalize('NFKC',s)).casefold()

def infer(a,b,c):
    # Response percentages in tenths of one percent; routine nearest one decimal.
    out=[]
    for n in range(1,96):
        sets=[[k for k in range(n+1) if (2*val-1)*n <= 2000*k < (2*val+1)*n] for val in (a,b,c)]
        out.extend([n,x,y,z] for x in sets[0] for y in sets[1] for z in sets[2] if x+y==z)
    return out

def pub(doc):
    return ''.join(E.parse(doc).getroot().itertext())

def pdf(doc,first,last):
    return subprocess.check_output(['pdftotext','-f',str(first),'-l',str(last),'-layout',str(doc),'-'],text=True)

def audit(directory):
    spec={
      'china26.pdf':(lambda p:pdf(p,7,7), ['55.2%','57.1%','82.1%','治疗后 48 周复发率为','30.4%','50% 的患者']),
      'burgos.html':(lambda p:unescape(re.sub(r'<[^>]+>', '', p.read_text())), ['Responding patients were followed up for 48 weeks','7 (30.4%) in the cidofovir arm','37.3% (95% CI: 18.6%–65.1%)','41% (95% CI: 22.5%–66.5%)']),
      'burgos-abs.xml':(pub,['82.1%','recurrence was observed in 7 participants (28%)','7 (30.4%)']),
      'fuertes-author.pdf':(lambda p:pdf(p,50,50),['Total patients = 63','57,1% (n=36)','33,3% (n=21)','9,5% (n=6)']),
      'richel.xml':(pub,['A total of 46 patients with AIN','Eighteen patients (39%)','50% of the complete responders had a recurrence']),
      'rodriguez.xml':(pub,['resolution of HSIL','227 and 260 HSIL episodes','61.7%','73.1%','36.3%','28%'])
    }
    result={}
    for name,(method,anchors) in spec.items():
        path=directory/name
        found=norm(method(path))
        assert all(norm(x) in found for x in anchors),(name,[x for x in anchors if norm(x) not in found])
        result[name]={'anchors':len(anchors),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    return result

p=argparse.ArgumentParser()
p.add_argument('--raw-dir',type=Path)
args=p.parse_args()
m={'fuertes_itt_candidate_n_complete_partial_total':infer(125,338,463),
   'fuertes_on_treatment_candidate_n_complete_partial_total':infer(149,403,552),
   'fuertes_good_tolerability_pct':100*36/63,
   'burgos_arm_rows':[
     {'n':n,'responders':r,'response_pct':100*r/n,'recurrences':e,'observed_recurrence_pct':100*e/r,
      'km48_pct':km,'km48_minus_observed_percentage_points':km-100*e/r}
      for n,r,e,km in [(36,25,7,39.0),(28,23,7,37.3),(36,22,8,41.0)]]}
assert m['fuertes_itt_candidate_n_complete_partial_total']==[[80,10,27,37]]
assert m['fuertes_on_treatment_candidate_n_complete_partial_total']==[[67,10,27,37]]
if args.raw_dir:
    m['raw_checks']=audit(args.raw_dir)
print(json.dumps(m,ensure_ascii=False,indent=2,sort_keys=True))
