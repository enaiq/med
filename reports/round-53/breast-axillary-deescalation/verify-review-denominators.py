#!/usr/bin/env python3
from argparse import ArgumentParser
from hashlib import sha256
from html import unescape
from xml.etree import ElementTree as ET
import re
from decimal import Decimal, ROUND_HALF_UP
from json import dumps, loads
from pathlib import Path

p=loads(Path(__file__).with_name("review-denominator-inputs.json").read_text(),parse_float=Decimal)
cli=ArgumentParser();cli.add_argument('--sources',type=Path);args=cli.parse_args()
if args.sources:
    docs={}
    for name, spec in p["sources"].items():
        data=(args.sources/name).read_bytes()
        assert sha256(data).hexdigest()==spec['sha256']
        if name.endswith('xml'):
            docs[name]=' '.join(''.join(ET.fromstring(data).itertext()).split())
        else:
            docs[name]=' '.join(unescape(re.sub(r'<[^>]+>',' ',data.decode('utf-8'))).split())
    assert re.search(r'omission of SLNB \(708 patients\).{0,40}697 patients',docs['cancers.xml'])
    assert 'Mandatory axillary ultrasound' in docs['cancers.xml']
    assert all(v in docs['wjo.html'] for v in ('15.3%','9.1%','5.1%','23.7%','29.5%'))
s,b=p["SOUND"],p["BOOG"]
def count(n,target):
    return [k for k in range(n+1) if (Decimal(100*k)/n).quantize(Decimal(".1"),rounding=ROUND_HALF_UP)==target]
def cross(ns, values):
    return [[count(n,t) for t in row] for n,row in zip(ns,values)]
n, rev=s["published_trial_n_omission_then_biopsy"],s["review_n_omission_then_biopsy"]
assert n==rev[::-1] and n!=rev and sum(n)==1405
E=b["meeting_recap_number_of_events"]; N=b["meeting_recap_number_of_patients"]; q=b["review_table_percent_local_regional_distant"]
c=cross(E,q)
assert c==[[[9],[3],[14]],[[8],[8],[26]]]
assert not any(Decimal(str(100*ci[0]/n)).quantize(Decimal('.1'),rounding=ROUND_HALF_UP)==qi for nn,row,qr in zip(N,c,q) for ci,qi in zip(row,qr) for n in [nn])
print(dumps({"SOUND_same_total":sum(n), "SOUND_trial":n, "SOUND_review":rev, "BOOG_case_event_denominator_integer_candidates":c,
 "BOOG_same_possible_event_numerators_over_recap_patient_denominators_percent":[[round(100*a[0]/n,4) for a in row] for n,row in zip(N,c)],
 "BOOG_recap_evaluable_sum":sum(N),"BOOG_AACR_evaluable_sum":sum(b["AACR_evaluable"])},indent=2))
