#!/usr/bin/env python3
"""Reproduce aggregate checks on Yan et al.'s publicly linked data only."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
from itertools import combinations
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
PD = ('DD10010', 'DD10011')
AMD = ('DD10005', 'DD10009')
AMD_BULK = ('DD20003', 'DD20004', 'DD20006')
OTHER_PD = ('DD10033', 'DD20005')
OTHER_AMD = (*AMD_BULK, 'DD10027', 'DD10028')
AFFECTED = frozenset(PD + AMD)
DETAILS = PD + AMD + ('DD10033', 'DD10034', 'DD10027', 'DD10028')
GENES = ('MAPT', 'SPP1', 'CD74')


def require(value, reason):
    if not value:
        raise ValueError(reason)


def entity(raw):
    value = json.loads(raw)
    require(value['code'] == 200, 'Source did not return a successful public response')
    return value['data']


def get(url, sha256, name, source_dir):
    local = source_dir / name if source_dir is not None else None
    if local is not None:
        raw = local.read_bytes()
    else:
        with urlopen(Request(url, headers={'User-Agent': 'Mozilla/5.0'}), timeout=35) as response:
            raw = response.read(5_000_001)
    require(len(raw) <= 5_000_000, f'Source exceeds declared read limit: {name}')
    require(hashlib.sha256(raw).hexdigest() == sha256, f'Frozen SHA-256 mismatch: {name}')
    return raw


def plain(p):
    return ' '.join(''.join(p.itertext()).split())


def primary_sources(src):
    article = ET.fromstring(src['article.xml'])
    agarwal = ET.fromstring(src['agarwal.xml'])
    lyu = ET.fromstring(src['lyu.xml'])
    schreiter = ET.fromstring(src['schreiter.xml'])
    orozco = ET.fromstring(src['orozco.xml'])
    pd_words = [plain(p).lower() for p in agarwal.iter('p')]
    amd_words = [plain(p).lower() for p in lyu.iter('p')]
    liver_words = [plain(p).lower() for p in schreiter.iter('p')]
    dd_words = [plain(p).lower() for p in article.iter('p')]
    orozco_words = [plain(p).lower() for p in orozco.iter('p')]
    geo_pd = src['kamath-geo.txt'].decode()
    geo_liver = src['source-hep-geo.txt'].decode()
    geo_agarwal = src['agarwal-geo.txt'].decode()
    geo_lyu = src['lyu-geo.txt'].decode()
    links = {
        'GSE140231': PD, 'GSE155288': AMD, 'GSE178265': ('DD10033','DD10034'),
    }
    tests = {
        'directory_describes_DEG_frequency_and_highlights_SPP1': any(
            'frequency analysis module' in p and 'spp1' in p and 'top 30' in p for p in dd_words
        ),
        'directory_describes_enrichment_against_disease_signatures': any(
            'enrichment analysis' in p and 'degenerative disease signature genes' in p for p in dd_words
        ),
        'directory_highlights_MAPT_in_AD_oligodendrocytes': any(
            'mapt' in p and 'oligodendrocytes' in p and '409,155' in p for p in dd_words
        ),
        'directory_declares_DEG_thresholds': any(
            '0.05' in p and 'min.pct' in p and '≥ 0.1' in p and 'seurat' in p for p in dd_words
        ),
        'agarwal_selects_five_clinically_neurological_disease_free_controls': any(
            'five controls' in p and 'absence of neurological clinical disease' in p for p in pd_words
        ),
        'agarwal_uses_matched_cortex_and_SN': any(
            'matched cortical and sn' in p for p in pd_words
        ),
        'agarwal_GEO_confirms_12_paired_region_samples_and_two_replicates': all(
            k in geo_agarwal for k in ('5 control','12 matched samples','2 SN replicates')
        ),
        'lyu_GEO_confirms_the_two_regions_use_the_same_two_donors': sum(
            'and p' in x and 'peripheral retina from the same' in x
            for ln in geo_lyu.lower().splitlines() if ln.startswith('!series_summary')
            for x in ln.split('. ')
        ) == 2,
        'orozco_single_nucleus_profiles_include_control_and_AMD': any(
            'single-nucleus rna-seq' in p and 'control and amd eyes' in p for p in orozco_words
        ),
        'directory_detail_catalogue_independently_links_source_accessions': all(
            entity(src[f'{id}-summary.json'])['dataDownload'].endswith(code)
            for code, ids in links.items() for id in ids
        ),
        'agarwal_records_one_coexisting_CAA': any(
            'cerebral amyloid angiopathy' in p and 'one individual' in p for p in pd_words
        ),
        'lyu_single_cell_has_two_donors_without_gross_pathology': any(
            'two adult donors' in p and 'lacking grossly visible chorioretinal pathology' in p for p in amd_words
        ),
        'lyu_bulk_has_parallel_diagnosis_grouping': any(
            '13 macula samples (6 control, 4 early amd, and 3 advanced amd)' in p
            and '15 periphery samples (8 control, 4 early amd, and 3 advanced amd)' in p for p in amd_words
        ),
        'kamath_GEO_describes_PD_cases_and_controls': 'both PD patients and matched controls' in geo_pd,
        'schreiter_uses_histologically_normal_adjacent_tissue': any(
            'liver tissue samples from the periphery' in p and 'unimpaired appearance and structure' in p
            for p in liver_words
        ),
        'schreiter_GEO_design_is_age_grouping_9_and_8': bool(
            re.search(r'!Series_overall_design = Examination.*?from 9 patients.*?and 8 patients', geo_liver)
        ),
    }
    require(all(tests.values()), 'Primary-source fingerprint checks failed')
    return tests


def repair_known_header(raw):
    h, repairs = [], []
    i = 0
    while i < len(raw):
        s = raw[i]
        if s.endswith(' - activated_CD8_positive'):
            require(i + 1 < len(raw) and raw[i+1].startswith('_alpha_beta_T_cell - '), 'Header fragment mismatch')
            repairs.append({'raw_field_numbers': [i+1, i+2], 'joined_column': len(h)+1})
            s += ',' + raw[i+1]
            i += 1
        m = re.fullmatch(
            r"(.+) - (Down|Up) - (DD\d{5}) - (scRNA-seq|RNA-seq)",
            s,
        )
        require(m, f'Column name does not end with a recognized direction/data ID/type: {s}')
        h.append(s)
        i += 1
    return h, repairs


def csv_controls():
    u = 'Example - Tissue - activated_CD8_positive,_alpha_beta_T_cell - Up - DD12345 - scRNA-seq'
    raw_pos = next(csv.reader([u]))
    quoted_neg = next(csv.reader(['"' + u + '"']))
    one = [['EXAMPLE']]
    return {
        'positive_unquoted_internal_comma': len(raw_pos) != len(one[0])
            and repair_known_header(raw_pos)[0] == [u],
        'negative_standard_quoted_header': len(quoted_neg) == len(one[0])
            and repair_known_header(quoted_neg) == ([u], []),
    }


def value_key(row):
    return 'Up' if float(row['log2FC']) > 0 else 'Down'


def class_key(row):
    val = row['typeClass'] or ''
    if val.startswith('post_mortem_interval_hours_') and ' vs post_mortem_interval_hours_' in val:
        return 'post-mortem interval category vs category'
    if re.fullmatch(r'\d+-year vs \d+-year', val):
        return 'age category vs category'
    return val


def describe_details(details):
    stats = {}
    for id, ob in details.items():
        rows = ob['data']
        require(len(rows) == 40 and all(r['datasetID'] == id for r in rows), f'First page mismatch: {id}')
        d = dict(sorted(Counter(class_key(r) for r in rows).items()))
        stats[id] = {'records_on_first_page': len(rows), 'endpoint_reported_total_records': ob['count'],
                      'class_kinds_on_first_page': d}
    return stats


def full_comparison_class_options(src):
    out = {}
    for id in DETAILS:
        options = entity(src[f"{id}-classes.json"])
        require(isinstance(options, list), 'Malformed comparison options')
        desc = dict(sorted(Counter(class_key({'typeClass': c}) for c in options).items()))
        specific = {'comparison_option_count':len(options), 'class_kinds':desc}
        if id in AFFECTED:
            keys = set()
            pairs = set()
            for c in options:
                a, b = c.split(' vs ')
                keys.update([a,b])
                pairs.add(tuple(sorted((a,b))))
            exhaustive = pairs == set(combinations(sorted(keys), 2))
            expected_kind, n = (
                ('post-mortem interval category vs category',5) if id in PD
                else ('age category vs category',2)
            )
            require(desc == {expected_kind:n*(n-1)//2} and len(keys)==n and exhaustive,
                    'Unexpected source comparison universe')
            specific.update({'distinct_group_count':len(keys),
                             'all_unordered_group_pairs':exhaustive})
        out[id] = specific
    return out


def select_live(rows, gene):
    a = defaultdict(Counter)
    for r in rows:
        require(r['gene'] == gene, f'Wrong gene in {gene} search')
        a[r['datasetID']][value_key(r)] += 1
    return dict(sorted((k, dict(sorted(v.items()))) for k, v in a.items()))


def join_gene_page(src, names, gene):
    obs = [entity(src[n]) for n in names]
    all_rows = [r for o in obs for r in o['data']]
    require(all(o['count'] == len(all_rows) for o in obs), f'{gene} rows incomplete')
    require(len({r['id'] for r in all_rows}) == len(all_rows), f'{gene} duplicate API keys')
    require(all(r['gene'] == gene and r['species'] == 'Homo sapiens' for r in all_rows), f'{gene} or species mismatch')
    return all_rows


def reproduce_frequency(src, gene, rows):
    f = entity(src['freq-overall-up.json'])
    names = f['xAxis']['data']
    pos = names.index(gene)
    observed = {a['key']:a['value'][pos] for a in f['yAxis']}
    require(len(observed) == len(f['yAxis']), 'Frequency disease labels repeat')
    selected = [r for r in rows if value_key(r) == 'Up']
    counted = Counter(r['diseaseName'] for r in selected)
    replace = Counter(r['diseaseName'] for r in selected if r['datasetID'] in AFFECTED)
    require(all(r['diseaseName'] in observed for r in selected), 'Some positive records are absent from chart categories')
    require(all(v == counted[d] for d, v in observed.items()), 'Displayed and visible-record totals differ')
    revised = Counter({d: obs-replace[d] for d, obs in observed.items()})
    require(not any(v < 0 for v in revised.values()), 'Removal gave an invalid count')
    return {
        'original_chart_rank': pos+1, 'chart_total_by_label': observed,
        'labels_checked': len(observed), 'exact_matches': len(observed), 'original_chart_total': sum(observed.values()),
        'positive_label_count': sum(v > 0 for v in observed.values()),
        'affected_record_counts_by_label': dict(replace), 'affected_records_of_both_signs': sum(
            r['datasetID'] in AFFECTED for r in rows),
        'aggregate_after_removing_only_four_audited_datasets': sum(revised.values()),
        'positive_labels_after_removing_only_four_audited_datasets': sum(v > 0 for v in revised.values()),
        'all_directions_records_in_gene_search': len(rows),
        'live_counts_by_dataset_and_direction': select_live(rows, gene),
    }


def reproduce_disease_leads(src):
    keys = [
        ("Parkinson’s disease", "pd-smart", "Up", "HSPA1A", PD, ("DD10033",)),
        ("Parkinson’s disease", "pd-smart", "Down", "SLC6A1-AS1", PD, ("DD10033",)),
        ("Macular degeneration", "amd", "Up", "EIF5A", AMD, ("DD10027","DD10028")),
        ("Macular degeneration", "amd", "Down", "TPI1", AMD, ("DD10027","DD10028")),
    ]
    out = {}
    for disease, alias, sign, gene, affected, control in keys:
        chart = entity(src[f"freq-{alias}-{sign.lower()}.json"])
        require(chart["xAxis"]["data"][0] == gene, f"{gene} is not the first item")
        one = next(a for a in chart["yAxis"] if a["key"] == disease)
        n = one["value"][0]
        traced = {}
        for id in affected + control:
            a = entity(src[f"{id}-{gene}.json"])
            r = a["data"] or []
            require(a["count"] == len(r) and all(x["gene"] == gene and x["datasetID"] == id for x in r),
                    f"Incomplete or misjoined dataset/gene: {id} {gene}")
            traced[id] = {"returned_rows_all_signs":len(r), "count_for_chart_sign":sum(
                          value_key(x)==sign for x in r),
                          "disease_labels":sorted({x["diseaseName"] for x in r}),
                          "class_kinds":dict(sorted(Counter(class_key(x) for x in r).items()))}
        by_affected = sum(traced[x]["count_for_chart_sign"] for x in affected)
        require(by_affected == n, f"Selected comparison classes do not add to the chart tally: {gene}")
        out[gene] = {"chart_label":disease, "sign":sign, "chart_leading_gene_count":n,
                     "sum_of_audited_non_case_comparisons":by_affected, "named_table_counts":traced}
    out["ASCII_Parkinson_frequency_response"] = {
        s: len(entity(src[f"freq-pd-ascii-{s}.json"])["xAxis"]["data"]) for s in ["up","down"]
    }
    return out


def archive_stats(src):
    b = gzip.decompress(src['signatures.dat'])
    rdr = csv.reader(io.StringIO(b.decode('utf-8'), newline=''))
    raw_header = next(rdr)
    rows = list(rdr)
    h, repairs = repair_known_header(raw_header)
    widths = Counter(map(len, rows))
    require(widths == {len(h):len(rows)} and len(set(h)) == len(h), 'Repaired export is not a rectangular unique table')
    dedup = []
    direct = []
    for col in zip(*rows):
        vals = [a.strip() for a in col if a.strip()]
        require(len(vals) == len(set(vals)), 'Unexpected duplicate within a published signature column')
        direct.append(len(vals))
        dedup.append(set(vals))
    by_id = defaultdict(list)
    by_h = {}
    signature_genes = defaultdict(list)
    for i, s in enumerate(h):
        id = re.search(r' - (DD\d{5}) - ', s)[1]
        by_id[id].append(i)
        by_h[s] = i
        for g in GENES:
            if g in dedup[i]:
                signature_genes[g].append(i)
    def allgenes(ids):
        return set.union(set(), *(dedup[i] for id in ids for i in by_id[id]))
    def scopes(ids):
        subs = [i for id in ids for i in by_id[id]]
        return {'cols':len(subs), 'gene_by_column':sum(direct[i] for i in subs),
                'unique_symbols':len(allgenes(ids)),
                'gene_memberships': {g:sum(i in signature_genes[g] for i in subs) for g in GENES}}
    def compare(x, y):
        a, b = allgenes(x), allgenes(y)
        return {'overlap':len(a&b), 'first_only':len(a-b), 'second_only':len(b-a)}

    example_headers = [
        "Parkinson's disease - Substantia nigra - ODC - Down - DD10011 - scRNA-seq",
        "Parkinson's disease - Substantia nigra - ODC - Up - DD10011 - scRNA-seq",
        'Macular degeneration - Peripheral retina - Horizontal - Down - DD10009 - scRNA-seq',
        "Alzheimer's disease - Brain - oligo - Up - DD10001 - scRNA-seq",
        "Alzheimer's disease - Brain - oligo - Down - DD10001 - scRNA-seq",
    ]
    examples = {}
    for s in example_headers:
        i = by_h[s]
        examples[s] = {'corrected_column_number': i+1,
                       'same_position_header_with_plain_unpaired_csv_reader': raw_header[i],
                       'gene_count': direct[i],
                       'first_matching_csv_line': {
                           g:next((r+2 for r,row in enumerate(rows) if row[i] == g), None) for g in GENES
                       }}
    synth = csv_controls()
    require(all(synth.values()), 'CSV positive and negative controls failed')
    return {
        'decompressed_sha256':hashlib.sha256(b).hexdigest(), 'header_plain_fields':len(raw_header),
        'all_rows_width_histogram':dict(widths), 'headers_after_local_join':len(h),
        'ordinary_header_pairing_wrong_at_data_positions':sum(a!=b for a,b in zip(raw_header,h)),
        'joined_header_fragments':repairs, 'header_synthetic_controls':synth,
        'genes_by_column_sum':sum(direct), 'unique_genes_across_columns':len(set.union(*dedup)),
        'individual_datasets':{i:scopes((i,)) for i in sorted(set(DETAILS+OTHER_PD+AMD_BULK+('DD10001','DD20007')))},
        'audit_PD':scopes(PD), 'other_PD_same_disease_in_export':scopes(OTHER_PD),
        'audit_AMD':scopes(AMD), 'other_AMD_same_paper_bulk':scopes(AMD_BULK),
        'other_AMD_all_downloaded_same_disease':scopes(OTHER_AMD),
        'added_only_relative_to_other_PD_aggregate':compare(PD,OTHER_PD),
        'added_only_relative_to_same_paper_bulk_AMD_aggregate':compare(AMD,AMD_BULK),
        'comparison_AMD_to_other_all_downloaded':compare(AMD,OTHER_AMD),
        'SPP1_all_column_memberships':len(signature_genes['SPP1']),
        'example_export_coordinates':examples,
        'DD20007_Hepatitis_export_positions': [i+1 for i in by_id['DD20007']],

    }


def map_example(src):
    mapped = join_gene_page(src, ['mapt.json', 'gene-MAPT-p2.json'], 'MAPT')
    a = [r for r in mapped if r['datasetID']=='DD10001' and r['cellType']=='oligo']
    require(len(a)==1, 'AD reference gene match failed')
    exact = a[0]
    require(exact['typeClass'] == 'AD vs Control', 'AD reference group mismatch')
    return {'genome_search_records': len(mapped), 'data_id': exact['datasetID'],
            'cell_type': exact['cellType'], 'class': exact['typeClass'],
            'log2FC': exact['log2FC'], 'adjusted_p': exact['padjust']}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--source-dir', type=Path, help='Use local files named by sources.json')
    args = p.parse_args()
    manifest = json.loads((HERE/'sources.json').read_text())
    def one(item):
        k, val = item
        return k, get(val['url'], val['sha256'], k, args.source_dir)
    with ThreadPoolExecutor(max_workers=4) as ex:
        src = dict(ex.map(one, manifest.items()))
    catalogue = [r for j in ['meta1.json','meta2.json'] for r in entity(src[j])['data']]
    chosen = {r['datasetID']:{k:r[k] for k in ['disease','tissue','doi','omics']}
              for r in catalogue if r['datasetID'] in (set(DETAILS)|set(AMD_BULK)|set(OTHER_PD)|{'DD10001','DD20007'})}
    require(set(DETAILS).issubset(chosen), 'Catalogued details do not join')
    details = {id:entity(src[f'{id}-dea-ex.json']) for id in DETAILS}
    rows = join_gene_page(src, ['spp1.json','gene-SPP1-p2.json','gene-SPP1-p3.json'], 'SPP1')
    require(all(class_key(r).startswith('post-mortem') for r in rows if r['datasetID'] in PD), 'SPP1 PD class differs')
    require(all(class_key(r).startswith('age category') for r in rows if r['datasetID'] in AMD), 'SPP1 AMD class differs')
    cd = join_gene_page(src, ['gene-CD74-p1.json','gene-CD74-p2.json'], 'CD74')
    require(all(class_key(r).startswith('post-mortem') for r in cd if r['datasetID'] in PD), 'CD74 PD class differs')
    require(all(class_key(r).startswith('age category') for r in cd if r['datasetID'] in AMD), 'CD74 AMD class differs')
    cross = json.loads(src['crossref.json'])['message']
    result = {'source_document_checks':primary_sources(src),
              'crossref_update_links': {k:cross.get(k, []) for k in ('update-to','updated-by')},
              'public_catalogue':chosen,
              'first_page_details':describe_details(details),
              'public_dropdown_all_comparison_options':full_comparison_class_options(src),
              'SPP1_frequency_chart_crosscheck':reproduce_frequency(src,'SPP1',rows),
              'CD74_frequency_chart_crosscheck':reproduce_frequency(src,'CD74',cd),
              'disease_frequency_leads':reproduce_disease_leads(src),
              'archive':archive_stats(src),
              'MAPT_live_AD_example':map_example(src)}
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False))


if __name__ == '__main__':
    main()
