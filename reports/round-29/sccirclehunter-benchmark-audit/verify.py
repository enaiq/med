"""Recompute the scCirclehunter source-lineage and statistical audit.

Python 3.10+ and openpyxl. Individual accessions are used transiently for the
published workbook join and GEO lookups; the output contains aggregate results.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from html.parser import HTMLParser
from itertools import product
from math import comb, erfc, exp, log, log2, pi, sqrt
from pathlib import Path
from urllib.request import Request, urlopen
from xml.etree import ElementTree as ET
import io
import json
import re

from openpyxl import load_workbook

SOURCE = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf-8"))
FIG_S3 = {
    "Colorectal Cancer": (22, 37), "Clear Cell Renal Cell Carcinoma": (6, 16),
    "Glioblastoma": (15, 5), "Liver Cancer": (1, 15), "Glioma": (7, 3),
    "Pancreatic Cancer": (1, 6), "Vestibular Schwannomas": (0, 6),
    "Prostate Cancer": (1, 4), "Peripheral Nerve Tumor": (1, 1),
    "Cutaneous Squamous Cell Carcinoma": (0, 1),
}
FIG_S6_A = {  # Fig. S6a exact triples in order (ecMDM4, ecEGFR, ecPDGFRA)
    "110": 336, "101": 86, "111": 23, "001": 7, "100": 3, "010": 1,
}
FIG_S6_STATE_N = (93, 261, 60, 63)  # OPC, NPC, AC, MES
FIG_S6_REPORT = (("ecEGFR", 1, (54, 82, 92, 63), "1.68e-09"),
                 ("ecPDGFRA", 2, (34, 23, 5, 33), "1.44e-04"))
ID, TY, CALL = "GSM/EGA/SRA", "Type_fixed", "ecDNA detection"


def get_bytes(url):
    with urlopen(Request(url, headers={"User-Agent": "research-table-audit/1.0"}),
                 timeout=60) as handle:
        return handle.read()


def read_sources(source_dir):
    for name, meta in SOURCE["frozen"].items():
        raw = (source_dir / name).read_bytes() if source_dir else get_bytes(meta["url"])
        if sha256(raw).hexdigest() != meta["sha256"]:
            raise ValueError(f"Frozen source changed: {name}")
        yield name, raw


def geo_provenance(extras, source_dir):
    collected = defaultdict(list)
    for accession, group in sorted(extras.items()):
        assert re.fullmatch(r"GSM[0-9]+", accession)
        cached = source_dir / f"{accession}.soft" if source_dir else None
        raw = (cached.read_bytes() if cached and cached.is_file()
               else get_bytes(SOURCE["geo_public"]["sample_url_template"].format(accession=accession)))
        vals = re.findall(r"^!Sample_source_name_ch1 = (.*?)\r?$", raw.decode("utf-8"), re.M)
        assert list(map(str.casefold, vals)) == [group.casefold()]
        series = sorted(set(re.findall(r"^!Sample_series_id = (GSE[0-9]+)\r?$",
                                      raw.decode("utf-8"), re.M)))
        assert series == SOURCE["geo_public"]["expected"][group]["series"]
        collected[group].append(sha256(raw).hexdigest())
    for group, hashes in collected.items():
        assert sorted(hashes) == SOURCE["geo_public"]["expected"][group]["sha256_multiset"]
    return {group: {"samples": len(hashes), "series": SOURCE["geo_public"]["expected"][group]["series"]}
            for group, hashes in sorted(collected.items())}


def sheet(raw, expected_title):
    wb = load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    ws = wb[expected_title]
    it = ws.values
    title = next(it)[0]
    fields = next(it)
    records = [dict(zip(fields, row)) for row in it]
    wb.close()
    assert all(None not in r for r in records)
    return title, records


def source_sheets(inputs, source_dir):
    s2_title, s2 = sheet(inputs["MOESM3.xlsx"], "Table S2")
    s3_title, s3 = sheet(inputs["MOESM4.xlsx"], "Table S3")
    assert "148" in s2_title and "148 tumor samples" in s3_title
    lab = {r[ID]: r for r in s2}
    assert len(lab) == len(s2) and not any(x is None for x in lab)
    s2pos = {x for x, r in lab.items() if r[CALL] == "ecDNA+"}
    s2neg = {x for x, r in lab.items() if r[CALL] == "ecDNA-"}
    assert len(s2pos) + len(s2neg) == len(lab)
    source_ids = {r[ID] for r in s3}
    assert all(r[TY] == lab[r[ID]][TY] for r in s3 if r[ID] in lab)
    groups = defaultdict(list)
    discrepancy = defaultdict(list)
    for row, r in enumerate(s3, 3):
        groups[r["ecDNA"]].append(r)
        if r[ID] not in lab:
            discrepancy[r[TY]].append((row, r))
    assert all(len({r[ID] for r in rs}) == 1 for rs in groups.values())
    extras = {r[ID]: t for t, rows in discrepancy.items() for _, r in rows}
    cross = geo_provenance(extras, source_dir)
    extra = {
        t: {"xlsx_rows": [i for i, _ in rows],
            "samples": len({r[ID] for _, r in rows}),
            "ecDNA_structures": len({r["ecDNA"] for _, r in rows}),
            "ecDNA_segments": len(rows), "geo_series": cross[t]["series"]}
        for t, rows in sorted(discrepancy.items())
    }
    fig_labels = {t: [sum(r[TY] == t and r[CALL] == c for r in s2)
                      for c in ("ecDNA+", "ecDNA-")] for t in sorted({r[TY] for r in s2})}
    assert {t: tuple(v) for t, v in fig_labels.items()} == FIG_S3
    depth = min(r["depth_mean"] for r in s3)
    coverage = min(r["high_coverage"] for r in s3)
    def num(x):
        return int(str(x).replace(",", ""))
    widths = []
    for rs in groups.values():
        w = {num(r["group_width"]) for r in rs}
        assert len(w) == 1
        width = w.pop()
        assert width == sum(num(r["width_bp"]) for r in rs)
        widths.append(width)
    assert min(widths) >= 10_000 and max(widths) <= 20_000_000 and depth > 5 and coverage > .1

    def count_duplicates(cols):
        counts = Counter(tuple(sorted(tuple(str(r[c]) for c in cols) for r in rs))
                         for rs in groups.values())
        return {"repeated_signatures": sum(n > 1 for n in counts.values()),
                "repeated_multisegment_signatures": sum(n > 1 and len(k) > 1 for k, n in counts.items())}
    base = ["chrom", "start", "end", "strand"]
    return {"table_s2_total_sources": len(lab), "table_s2_fig_s3a_exact_counts_pos_neg": fig_labels,
            "table_s2_total_pos": len(s2pos), "table_s2_total_neg": len(s2neg),
            "table_s3_sources": len(source_ids), "table_s3_segments": len(s3),
            "s2_positive_present_in_s3": len(source_ids & s2pos),
            "s2_negative_present_in_s3": len(source_ids & s2neg),
            "s3_inside_and_total_structures": [sum(rs[0][ID] in lab for rs in groups.values()), len(groups)],
            "s3_outside_s2": extra,
            "qualifying_width_min_max": [min(widths), max(widths)],
            "qualifying_min_depth_mean": depth, "qualifying_min_high_coverage": coverage,
            "count_control_exact_coordinates": count_duplicates(base),
            "count_control_exact_coordinates_plus_measures":
                count_duplicates(base + ["linked_reads", "depth_mean", "high_coverage"])}


def words(element):
    return " ".join("".join(element.itertext()).split())


def sections(article, title):
    return next(e for e in article.iter("sec") if e.find("title") is not None and words(e.find("title")) == title)


def published_method(article, r_source):
    d = words(sections(article, "CIBERSORTx estimation"))
    keys = [("OPC", "OPC"), ("NPC", "NPC"), ("AC", "AC"), ("MES", "MES"),
            ("Macrophage", "macrophages"), ("Oligodendrocyte", "oligodendrocytes"),
            ("T cell", "T cells")]
    available = {key: int(re.search(re.escape(word) + r" \(n = (\d+)\)", d).group(1))
                 for key, word in keys}
    per = int(re.search(r"random subset of (\d+) cells", d).group(1))
    assert sum(available.values()) == int(re.search(r"annotated (\d+) cells", d).group(1))
    assert "GSE131928" in d and "47 TCGA-GBM samples" in d
    slots = len(available) * per
    distinct = sum(min(per, n) for n in available.values())
    count = int(re.search(r"47 TCGA-GBM samples", d).group().split()[0])
    factor = words(sections(article, "Assigning ecDNA to cells").find(".//disp-formula"))
    assert "log 2" in factor and r"all\; mapped\; reads" in factor
    lines = r_source.splitlines()
    assert 'paste0("chr", c(1:22))' in lines[159]
    assert "AllReads = sum(count)" in lines[163]
    assert "RegionReads = sum(count)" in lines[167]
    assert "Region_logcpm = log(Region_cpm +" in lines[170] and "1))" in lines[171]
    assert "cluster2.pct > cluster1.pct" in lines[372]
    assert "fisher.test(ec.condition)" in lines[391]
    assert "round(fisher.test.p, 2)" in lines[392]
    assert "if (useGMM | runGMM)" in lines[526]
    example = [{"all_mapped": total, "autosomal_mapped": auto, "region_reads": region,
                "published_log2": round(log2(region * 1e6 / total), 12),
                "release_ln1p": round(log(1 + region * 1e6 / auto), 12)}
               for total, auto, region in [(1000, 800, 4), (1100, 1100, 5)]]
    assert example[0]["published_log2"] < example[1]["published_log2"]
    assert example[0]["release_ln1p"] > example[1]["release_ln1p"]
    return {"reference_cells": available, "tcga_profiles": count, "slots_if_filled": slots,
            "max_distinct_from_published_pool": distinct,
            "min_repeat_slots_if_filled": slots - distinct,
            "applying_different_score_definitions_to_synthetic_counts": example}


def pooled(article):
    d = words(sections(article, "Creating mixtures of ecDNA+ and ecDNA‒ cells"))
    pos = int(re.search(r"(\d+) SW480", d).group(1))
    neg = int(re.search(r"(\d+) DLD1", d).group(1))
    start, stop, step = map(int, re.search(r"from (\d+)% to (\d+)% in (\d+)% increments", d).groups())
    repeat = int(re.search(r"proportion was repeated (\d+) times", d).group(1))
    n = int(re.search(r"total of (\d+) cells were randomly sampled", d).group(1))
    fractions = range(start, stop + 1, step)
    calls = n * len(fractions) * repeat
    return {"available_SW480_DLD1": [pos, neg], "mixtures": len(fractions) * repeat,
            "draw_slots": calls, "minimum_reused_placements": calls - pos - neg,
            "conditional_min_shared_two_90_percent_pools_SW480": 2 * n * stop // 100 - pos,
            "conditional_min_shared_two_10_percent_pools_DLD1": 2 * n * (100 - start) // 100 - neg}


class PreBlocks(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.blocks = []
        self._active = False
    def handle_starttag(self, tag, attrs):
        if tag == "pre":
            self._active = True
            self.blocks.append("")
    def handle_endtag(self, tag):
        if tag == "pre":
            self._active = False
    def handle_data(self, data):
        if self._active:
            self.blocks[-1] += data


def fisher(matrix):
    (a, b), (c, d) = matrix
    r1, r2, successes = a+b, c+d, a+c
    weights = [comb(r1, x) * comb(r2, successes-x) for x in
               range(max(0, successes-r2), min(r1, successes)+1)]
    observed = comb(r1, a) * comb(r2, c)
    return float(Fraction(sum(w for w in weights if w <= observed), sum(weights)))


def demo(raw):
    p = PreBlocks()
    p.feed(raw.decode("utf-8"))
    expected = [(27, 31, 33, "ecPDGFRA"), (35, 39, 41, "ecEGFR"),
                (43, 47, 49, "ecMDM4_malignant"), (52, 56, 58, "ecMDM4_with_normal")]
    assert "tumor cells only" in p.blocks[43] and "normal cells can be used as control" in p.blocks[51]
    out = {}
    for coord, gmm, km, label in expected:
        assert label.split("_")[0] in p.blocks[coord] or label == "ecMDM4_with_normal"
        cells = {}
        for method, i in [("GMM", gmm), ("k_means", km)]:
            groups = re.search(r"ecDNA\+\s+(\d+)\s+(\d+)\s+ecDNA-\s+(\d+)\s+(\d+)", p.blocks[i]).groups()
            a, b, c, d = map(int, groups)
            m = [[a,b],[c,d]]
            f = fisher(m)
            p_logged = float(re.search(r"P-value of fisher.test is ([0-9.]+)\.",
                                       p.blocks[i+1]).group(1))
            assert round(f, 2) == p_logged
            assert fisher(m[::-1]) == f
            cells[method] = {"cells": a+b+c+d, "model_positive": a+b, "discordant_positive": a+c,
                             "table_rows_model_positive_negative_cols_discordant_positive_negative": m,
                             "two_sided_exact_p": f, "p_logged_rounded": p_logged}
        out[label] = cells
    return out


def case_figure():
    n = FIG_S6_STATE_N
    fig_a_marg = [sum(c for t, c in FIG_S6_A.items() if t[i] == "1") for i in range(3)]
    o = {}
    for marker, index, rounded_pcts, orig_p in FIG_S6_REPORT:
        allowed = [[i for i in range(total+1) if abs(Fraction(100*i, total)-pct) < Fraction(1,2)]
                   for total, pct in zip(n, rounded_pcts)]
        feasible = [x for x in product(*allowed) if sum(x) == fig_a_marg[index]]
        assert len(feasible) == 1
        pos = feasible[0]
        neg = tuple(x-y for x, y in zip(n, pos))
        total = sum(n)
        stat = sum((actual - grp * col/total)**2 / (grp * col/total)
                   for row in (pos, neg) for col, actual in zip(n, row) for grp in (sum(row),))
        half = stat/2
        p = erfc(sqrt(half)) + 2*sqrt(half)*exp(-half)/sqrt(pi)  # chi-square df=3
        assert f"{p:.2e}" == orig_p
        o[marker] = {"rounded_percentages": list(rounded_pcts), "fig_s6e_or_f_chi2": stat,
                     "positive": list(pos), "negative": list(neg), "full_p": p}
    return {"Fig_S6a_label_counts_order_MDM4_EGFR_PDGFRA": FIG_S6_A,
            "Fig_S6a_label_margins_in_order": fig_a_marg,
            "counts_outside_displayed_nonempty_intersections": sum(n) - sum(FIG_S6_A.values()),
            "Fig_S6e_f_cell_counts_OPC_NPC_AC_MES": n, "Fig_S6e_f_chi_square_df3": o,
            "EGFR_PDGFRA_overlap_from_upset": FIG_S6_A["111"],
            "their_expected_overlap_under_cell_label_independence": fig_a_marg[1]*fig_a_marg[2]/sum(n)}


def main():
    p = ArgumentParser()
    p.add_argument("--source-dir", type=Path)
    args = p.parse_args()
    raw = dict(read_sources(args.source_dir))
    article = ET.fromstring(raw["article.xml"])
    kidney = words(sections(article, "ecDNA and mitochondrial transfer"))
    assert "(3/6)" in kidney and "(2/13)" in kidney
    out = {"table_lineage": source_sheets(raw, args.source_dir),
           "methods": published_method(article, raw["ecDNA_assign.R"].decode("utf-8")),
           "figure_2c_design_bounds": pooled(article),
           "released_gbm_demo": demo(raw["scCirclehunter_downstream_demo.html"]),
           "published_figure_s6_controls": case_figure(),
           "fig_s11c_donor_two_sided_fisher": {"donor_positive_totals": [[3,6],[2,13]],
                                             "p": fisher([[3,3],[2,11]])}}
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
