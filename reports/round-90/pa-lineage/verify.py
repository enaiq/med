#!/usr/bin/env python3
"""Aggregate-only audit of PA expression lineage, publication figures and risk sets."""
import argparse, collections, gzip, hashlib, itertools, json, re, subprocess, tarfile, unicodedata
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path
from urllib.parse import urlsplit

import fitz
import numpy as np
from lxml import etree

HOME=Path(__file__).resolve().parent
SERIES=(50161,66354,86574)
P=argparse.ArgumentParser(description=__doc__)
P.add_argument('--cache',required=True,type=Path)
P.add_argument('--output',type=Path)
P.add_argument('--raw-archives',type=Path,help='Optional directory containing the three official series RAW tar files; emit only raw aggregate checks.')
args=P.parse_args()

def semi(raw):
    return raw.rstrip('\r\n').split('\t')

def series(n,values):
    src=args.cache/f'GSE{n}.matrix.gz'
    fields=collections.defaultdict(list)
    with gzip.open(src,'rt') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):break
            x=semi(line)
            if x[0].startswith('!Sample'):fields[x[0]].append([k.strip('"') for k in x[1:]])
        all_ids=fields['!Sample_geo_accession'][0]
        a=[]
        for i,gsm in enumerate(all_ids):
            attrs=[e[i] for e in fields['!Sample_characteristics_ch1']]
            attrs.append(fields['!Sample_source_name_ch1'][0][i])
            z=' '.join(attrs).casefold()
            g='PA' if 'pilocytic astrocytoma' in z else ('normal_brain' if
              ('disease state: normal' in z or 'tissue: normal brain (' in z) else None)
            if not g:continue
            ref=re.fullmatch(r'reanalysis of (GSM\d+)',fields['!Sample_description'][0][i])
            raw_name=Path(urlsplit(fields['!Sample_supplementary_file'][0][i]).path).name
            assert re.fullmatch(r'GSM\d+_[\w .-]+\.CEL\.gz',raw_name,re.I)
            a.append((i+1,gsm,g,ref[1] if ref else gsm,raw_name))
        data={}
        if values:
            header=semi(f.readline());assert tuple(k.strip('"') for k in header[1:])==tuple(all_ids)
            for line in f:
                if line.startswith('!'):break
                x=semi(line)
                data[x[0].strip('"')]=[float(x[i]) for i,*_ in a]
    return a,data,len(all_ids)

def lineage(items):
    group_names=('PA','normal_brain')
    src={r[1]:r for z,_,_ in items.values() for r in z}
    for g in group_names:
        a=[[r for r in items[n][0] if r[2]==g] for n in SERIES]
        assert all(src[r[3]][2]==g for b in a for r in b)
    news={}
    scores={}
    for g in group_names:
        rows={n:[r for r in items[n][0] if r[2]==g] for n in SERIES}
        origins={n:{r[3] for r in rows[n]} for n in SERIES}
        all_roots=set().union(*origins.values())
        news[g]={'entries_by_series':{f'GSE{n}':len(rows[n]) for n in SERIES},
                 'source_profiles_in_union':len(all_roots),'entries_across_series':sum(map(len,rows.values())),
                 'reanalysis_edges_by_series':{f'GSE{n}':sum(r[1]!=r[3] for r in rows[n]) for n in SERIES},
                 'series_intersections':{f'GSE{x}/GSE{y}':len(origins[x]&origins[y]) for x,y in itertools.combinations(SERIES,2)},
                 'source_profiles_by_archive_multiplicity':dict(sorted(collections.Counter(
                     sum(r in orig for orig in origins.values()) for r in all_roots).items()))}
    assert [news[g]['source_profiles_in_union'] for g in group_names]==[15,17]
    for x,y in itertools.combinations(SERIES,2):
        rx,ax,_=items[x];ry,ay,_=items[y]
        common=sorted(ax.keys()&ay.keys())
        d1=np.asarray([ax[v] for v in common]);d2=np.asarray([ay[v] for v in common])
        corr=np.corrcoef(np.c_[d1,d2].T)[:len(rx),len(rx):]
        pairs={}
        for g in group_names:
            group=(np.array([r[2]==g for r in rx])[:,None]&np.array([r[2]==g for r in ry])[None,:])
            same=(np.array([r[3] for r in rx])[:,None]==np.array([r[3] for r in ry])[None,:])&group
            diff=group&~same
            lo,hi=float(corr[same].min()),float(corr[diff].max())
            assert lo>hi
            pairs[g]={'matched_source_pairs':int(same.sum()),'different_source_pairs':int(diff.sum()),
                      'min_matched_r':round(lo,8),'max_different_r':round(hi,8),
                      'different_source_pairs_r_gt_0_99':int((corr[diff]>.99).sum())}
        scores[f'GSE{x}/GSE{y}']={'common_GPL570_probe_set_ids':len(common),'groupwise':pairs}
    return {'roots':news,'pairwise_pearson_processed':scores,
            'full_series_columns':{f'GSE{n}':items[n][2] for n in SERIES}}

def content_sha(stream):
    s=hashlib.sha256()
    with gzip.GzipFile(fileobj=stream,mode='rb') as f:
        while (c:=f.read(1024*1024)):s.update(c)
    return s.digest()

def raw_aggregate(records):
    entries={r[1]:(r,n,h) for n,items in records.items() for r,h in items}
    groups=('PA','normal_brain')
    panel={}
    for g in groups:
        q=[(r,h) for items in records.values() for r,h in items if r[2]==g]
        source={r[3] for r,h in q}
        assert len({h for r,h in q})==len(source)
        panel[g]={'all_files':len(q),'distinct_full_decompressed_CEL_digests':len({h for r,h in q}),
                  'matched_parent_by_series':{},'parent_checks_by_series':{}}
        for n,v in records.items():
            e=[(r,h) for r,h in v if r[2]==g and r[1]!=r[3]]
            panel[g]['matched_parent_by_series'][f'GSE{n}']=sum(h==entries[r[3]][2] for r,h in e)
            panel[g]['parent_checks_by_series'][f'GSE{n}']=len(e)
            assert panel[g]['matched_parent_by_series'][f'GSE{n}']==len(e)
    sets=[{h for q in records.values() for r,h in q if r[2]==g} for g in groups]
    panel['cross_group_exact_matches']=len(sets[0]&sets[1])
    return panel

def local_raw(items):
    rec={}
    for n,(a,_,_) in items.items():
        with tarfile.open(args.raw_archives/f'GSE{n}_RAW.tar','r:*') as tar:
            indexes={Path(k.name).name:k for k in tar.getmembers() if k.isfile()}
            r=[]
            for v in a:
                assert v[4] in indexes, 'A selected original CEL is absent from the supplied official archive.'
                with tar.extractfile(indexes[v[4]]) as b:r.append((v,content_sha(b)))
            rec[n]=r
    return raw_aggregate(rec)

def normalize(s):
    s=unicodedata.normalize('NFKC',s).replace('−','-').replace('–','-')
    return re.sub(r'\s+','',s)

def expect(s,*strings):
    for x in strings: assert normalize(x) in normalize(s),x

def pdf(name,page):
    return subprocess.check_output(['pdftotext','-raw','-f',str(page),'-l',str(page),str(args.cache/name),'-'],text=True,stderr=subprocess.DEVNULL)

def native(name,num,xref,wh):
    with fitz.open(args.cache/name) as d:
        info=next(x for x in d[num-1].get_image_info(xrefs=True) if x['xref']==xref)
        p=fitz.Pixmap(d,xref)
        assert (p.width,p.height)==wh
        return {'page':num,'xref':xref,'pixels':list(wh),'decoded_sha256':hashlib.sha256(p.samples).hexdigest(),'pdf_pt_bbox':info['bbox']}

def zhang():
    final='zhang23-formal.pdf';pre='zhang22pre.pdf'; gdc='gdc-lgg.pdf'
    expect(pdf(final,1),'10.1016/j.wneu.2023.05.006','normal brain tissues (n','upregulated and 144 downregulated','GSE50161, GSE66354, and GSE86574')
    expect(pdf(final,2),'Cancer Genome Atlas database','for each hub gene in PA patients were plotted using the GEPIA2','median value of each hub gene')
    expect(pdf(final,4),'GABRA2: Logrank P ¼ 0.0072, HR (high) ¼ 2.8','(HR) ¼ 0.0099, n (high) ¼ 48, n (low) ¼ 48',
       '0.002, HR (high) ¼ 3.2, p (HR) ¼ 0.0034, n (high) ¼ 47, n')
    expect(pdf(final,6),'Figure 4. The overall survival curve','Pilocytic astrocytoma patients mapped using GEPIA2')
    expect(pdf(pre,4),'Survival curves for each Hub gene in LGG patients were plotted')
    expect(pdf(pre,6),'the survival curves for each Hub gene in LGG and normal brain samples','257, n(low) = 257')
    expect(pdf(pre,12),'Figure 4','The overall survival curve of the top 10 Hub genes in PA patients')
    expect(pdf(gdc,1),'Grade II','Grade III','Enrollment: LGG')
    g=etree.parse(str(args.cache/'gepia.xml'))
    expect(' '.join(g.xpath('//body//text()')),'The Expression Analysis contains eight tabs','Custom Data Analysis contains two tabs','Cancer Subtype Classifier and Expression Comparison')
    a=etree.parse(str(args.cache/'tcgalgg.xml'))
    expect(' '.join(a.xpath('//abstract//text()')),'World Health Organization grades II and III')
    return {'version_of_record':{'discovery_entries':[40,36],'label_in_figure4':'PA','methods_public_tool':'GEPIA2',
      'figure4_native':native(final,6,95,(1520,2045)),
      'GABRA2':{'hi_lo':[48,48],'HR_hi':2.8,'logrank_p':.0072,'HR_p':.0099},
      'RIMS1':{'hi_lo':[47,48],'HR_hi':3.2,'logrank_p':.002,'HR_p':.0034}},
      'public_preprint':{'group_reported_in_methods':'LGG','group_reported_in_figure4_caption':'PA',
           'numbers_per_group_in_four_highlighted_comparisons':[257,257],'highlights':['SLC12A5','TMEM151B','RAB3C','BEST3'],
           'figure4_native':native(pre,12,40,(693,828))},
      'TCGA_LGG_enrollment_histologic_grades':[2,3]}

def gather(s,table):
    doc=etree.parse(str(args.cache/s))
    return [[' '.join(''.join(c.itertext()).split()) for c in r] for r in doc.xpath(f'//table-wrap[@id="{table}"]//tbody/tr')]

def int1(s):
    return int(re.match(r'\d+',s)[0])

def pctl(n,d,places=1):
    return float((Decimal(100)*n/d).quantize(Decimal(10)**(-places),rounding=ROUND_HALF_UP))

def observed_integer_percent(p,n):
    return [i for i in range(n+1) if pctl(i,n)==p]

def km_support(n):
    # Expand tied failures into induced adjacent risk steps. A censoring skips
    # such a step. Positive products use any subset of r = 2,...,n.
    ans={Fraction(1)}
    for k in range(2,n+1):ans|={x*Fraction(k-1,k) for x in ans}
    return sorted(ans | {Fraction(0)})

def yang():
    doc=etree.parse(str(args.cache/'chen23.xml'))
    b=' '.join(doc.xpath('//body//text()'))
    expect(b,'54 patients lost during the follow-up','in the 430 patients with brain tumors','Patients lost for follow up were not included in this table')
    a=gather('chen23.xml','T1');c=gather('chen23.xml','T2')
    t1={r[0]:r[1:] for r in a}
    total,ben,mal=(t1[k] for k in ['All tumors (N=484)','Benign tumors (N=240)','Malignant tumors (N=244)'])
    part=a[:-3]; nsum=sum(int(re.search(r'N=(\d+)',k[0])[1]) for k in part)
    msum=sum(int1(k[1]) for k in part)
    begin={r[0].split(' (')[0]:r for r in c}
    dm=begin['DMG'];expect(dm[0],'N=6');assert dm[4]=='13.1'
    support=km_support(6)
    assert 13.1 < pctl(support[1].numerator,support[1].denominator)
    assert not any(pctl(x.numerator,x.denominator)==13.1 for x in support)
    range_checks={n:[str(v) for v in km_support(n) if pctl(v.numerator,v.denominator)==13.1] for n in range(6,11)}
    assert all(not range_checks[n] for n in range(6,10)) and range_checks[10]==['21/160']
    assert pctl(33,34)==97.1 and begin['EP'][4]=='97.1'
    printed=begin['All tumors'];mal_t,ben_t=begin['Malignant tumors'],begin['Benign tumors']
    tx_cols=lambda row:[int1(row[1]),int1(row[2])]
    ymax=printed[0].split('N=')[1].split(')')[0]
    tv=list(map(sum,zip(tx_cols(mal_t),tx_cols(ben_t))))
    return {'text_full_lost_and_analyzed':[484,54,430],'table2_all':int(ymax),'table2_benign_malignant':[216,211],
      'table2_km_DMG_n6':{'printed_one_year_percent':13.1,'min_positive':str(support[1]),'positive_support':list(map(str,support[1:])),
         'standard_initial_n_6_to_10_values_rounding_to_13_1':range_checks,
         'n10_ATRT_zero_is_attainable':0 in km_support(int(re.search(r'N=(\d+)',begin['AT/RT'][0])[1])),'n34_EP_single_event_calibration_percent':pctl(33,34)},
      'table2_radiotherapy_chemotherapy':{'printed_all':tx_cols(printed),'printed_malignant':tx_cols(mal_t),'printed_benign':tx_cols(ben_t),
       'subgroups_sum':tv,'subgroup_sums_over_printed_N437':[pctl(i,437) for i in tv],
       'printed_all_percent':[34.1,40.8],'integer_numerators_over_437':[observed_integer_percent(x,437) for x in [34.1,40.8]]},
      'table1_males':{'histology_counts_sum':nsum,'histology_males_sum':msum,'total_males_printed':int1(total[0]),
          'behavior_subgroups_males_sum':int1(ben[0])+int1(mal[0])}}

def liu():
    a=gather('china3180.xml','Tab1');b=gather('china3180.xml','Tab2')
    def unpack(r):
        return [int1(c) if c!='-' else 0 for c in r[1:]]
    pa=next(r for r in a if r[0]=='Pilocytic astrocytoma')
    top=next(r for r in b if r[0]=='Pilocytic astrocytoma')
    ns=[sum(unpack(r)[j] for r in a) for j in range(3)]
    st,inf,sp=unpack(pa);assert [st,inf,sp]==[140,222,8] and ns==[1774,1292,114]
    expect(top[1],'362 (11.8)')
    return {'table1_axis_totals_supratentorial_infratentorial_spinal':ns,'table1_PA_site_counts':[st,inf,sp],
      'PA_intra_percent_all_intra':pctl(st+inf,ns[0]+ns[1]),'PA_share_all_operated_CNS':pctl(st+inf+sp,sum(ns)),
      'PA_share_in_spinal_only':pctl(sp,ns[2]),'PA_share_supratentorial':pctl(st,ns[0]),'PA_share_infratentorial':pctl(inf,ns[1])}

def hashes():
    for x in json.loads((HOME/'sources.json').read_text())['sources']:
        q=args.cache/x['file']
        with q.open('rb') as fh:h=hashlib.file_digest(fh,'sha256').hexdigest()
        assert h==x['sha256'] and q.stat().st_size==x['bytes'],q.name

hashes()
pack={n:series(n,not args.raw_archives) for n in SERIES}
out=local_raw(pack) if args.raw_archives else {
    'GEO':lineage(pack),'Zhang':zhang(),'Yang_pediatric_neurosurgery':yang(),'Liu_CNS_domestic_positive_control':liu()}
s=json.dumps(out,sort_keys=True,indent=2,ensure_ascii=False)+'\n'
if args.output:args.output.write_text(s)
else:print(s,end='')
