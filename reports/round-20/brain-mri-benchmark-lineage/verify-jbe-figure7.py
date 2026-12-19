#!/usr/bin/env python3
"""Check the published JBE Figure 7 counts against the MRI archive aggregate."""
import json
from pathlib import Path
from hashlib import sha256
from urllib.request import Request, urlopen

src='https://cdn.ncbi.nlm.nih.gov/pmc/blobs/dd95/13519812/b3ddfd59b497/swyxgcxzz-43-4-828-7.webp'
chart=[[297,3,0,0],[3,297,4,2],[0,1,404,0],[0,1,0,299]]
labels=['glioma','pituitary','notumor','meningioma']
support=[sum(r) for r in chart];n=sum(support)
P=Path(__file__).resolve().parent/'exact-mri-results.json'
# Pass an in-memory aggregate when validating independently without a checkout.
A=globals().get('INPUT_AGGREGATES')
if A is None:A=json.loads(P.read_text())
with urlopen(Request(src,headers={'User-Agent':'Mozilla/5.0 replication'}),timeout=20) as r:
    b=r.read()
assert b[:4]==b'RIFF' and b[8:12]==b'WEBP'
counts={k:[A['archives'][k]['classes'][v]['folders']['testing'] for v in labels] for k in ('nickparvar-v1','nickparvar-v2')}
d=sum(chart[i][i] for i in range(4))
print(json.dumps({'figure_source':{'url':src,'bytes':len(b),'sha256':sha256(b).hexdigest()},
                  'figure_7_true_rows_and_predicted_columns_order':labels,'matrix':chart,'total':n,'correct':d,'accuracy':d/n,
                  'figure_true_support':support,'archive_testing_support_same_order':counts,
                  'figure_support_minus_v1':[a-b for a,b in zip(support,counts['nickparvar-v1'])],
                  'v1_support_multiset_same':sorted(support)==sorted(counts['nickparvar-v1'])},indent=2))
