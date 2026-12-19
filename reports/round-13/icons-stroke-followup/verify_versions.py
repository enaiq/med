#!/usr/bin/env python3
"""Check three published versions using Poppler pdftotext and Python 3."""
import argparse
import json
import re
import subprocess

def pdf(path):
    s=subprocess.run(['pdftotext','-layout',path,'-'],capture_output=True,text=True,check=True).stdout
    return s.split('\f')
def fold(s):return ' '.join(s.replace('＞','>').replace('≦','≤').split())
def trace(path):
    pages=pdf(path)
    abstract=None
    for i,page in enumerate(pages[:4],start=1):
        m=re.search(r'improved PSCI group\s*:\s*with MoCA-2w\s*≤\s*(2\d*)\s*and MoCA-3\s*m\s*>\s*22',fold(page),flags=re.I)
        if m:
            abstract=[i,int(m[1])]
            break
    cell='40/476'
    pages_with_counts=[i for i,p in enumerate(pages,start=1)
          if all(t in p for t in ['40/476','22/210','6/50','58/318','100/476','62/210','11/50','111/318'])]
    p_no=[]
    for i in pages_with_counts:
        v=fold(pages[i-1]); p_no.append([i,all(k in v for k in ('1.01','1.36','2.17','1.34','1.54','1.99'))])
    return {'abstract_first_improved_group_pdf_page_and_2w_threshold':abstract,
            'pdf_pages_with_3m_four_group_all_eight_event_fractions_and_presence_of_six_printed_ORs':p_no}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('preprint_v1');p.add_argument('preprint_v2');p.add_argument('journal_printed')
    a=p.parse_args()
    results={key:trace(v) for key,v in vars(a).items()}
    for label,expected_cutoff,table_page in [('preprint_v1',22,9),('preprint_v2',2,15),('journal_printed',2,6)]:
        r=results[label]
        assert r['abstract_first_improved_group_pdf_page_and_2w_threshold'][1]==expected_cutoff,r
        assert [table_page,True] in r['pdf_pages_with_3m_four_group_all_eight_event_fractions_and_presence_of_six_printed_ORs'],r
    print(json.dumps(results,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
