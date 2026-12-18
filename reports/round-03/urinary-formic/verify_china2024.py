#!/usr/bin/env python3
"""Check the national report's actual link target, not the title suggested by a search result."""
import argparse, re, json, html, hashlib
from pathlib import Path
from urllib.request import urlopen, Request

P=argparse.ArgumentParser(); P.add_argument('html_file',nargs='?',type=Path,help='Full-text HTML (not the journal abstract/landing page)')
a=P.parse_args()
url='https://journal.rjh.com.cn:8443/fileSHRJ/journal/article/zdxllysj/html/article/2024/1671-2870/1671-2870-23-03-219.shtml'
b=a.html_file.read_bytes() if a.html_file else urlopen(Request(url,headers={'User-Agent':'medical-literature-review/1.0'}),timeout=35).read()
s=b.decode('utf-8')
p=re.search(r'<p\b[^>]*\bid="p00400"[^>]*>(.*?)</p>',s,re.S).group(1)
b85=s[re.search(r'<div\b[^>]*\bid="b85"[^>]*>',s).end():]
cite=re.search(r'<mixed-citation[^>]*>(.*?)</mixed-citation>',b85,re.S).group(1)
def txt(v):return ' '.join(html.unescape(re.sub(r'<[^>]+>',' ',v)).split())
key=re.search(r'早期AD筛查中的AUC为([\d.]+)，灵敏度为([\d.]+)%，特异度为([\d.]+)%.*?\'b(\d+)\'',p)
assert key and key[4]=='85'
title=txt(re.search(r'<p class="cankaowenxian-xx-z">(.*?)</p>',cite,re.S).group(1))
assert 'Gut microbiome, cognitive function and brain structure' in title
print(json.dumps({'source':{'fulltext':url,'url_at_journal':'https://www.qk.sjtu.edu.cn/jdcp/CN/abstract/abstract48583.shtml','pdf':'https://www.qk.sjtu.edu.cn/jdcp/fileup/1671-2870/PDF/1724233418236-1564798641.pdf','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()},'locator':'section 3.3.3 <p id=p00400> to ref <div id=b85>','auc':float(key[1]),'sensitivity_percent':float(key[2]),'specificity_percent':float(key[3]),'citation_number':int(key[4]),'referenced_title':title,'referenced_doi':'10.1186/s40035-022-00323-z','study_matching_the_three_numbers':'10.3389/fnagi.2022.1046066; Figure 4','later_report_citation':'10.1136/gpsych-2024-102020; reference 40'},ensure_ascii=False,indent=2))
