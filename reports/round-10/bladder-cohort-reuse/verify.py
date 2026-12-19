#!/usr/bin/env python3
"""Replay GEO identities, author-reported DSS risk scores and raw Illumina overlap."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from itertools import zip_longest
from statistics import median, correlation

import openpyxl
import xlrd

PUB = "https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC7993680.1/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE32nnn/"
URL = {
    "train_scores": PUB+"aging-13-202553-s007.txt",
    "test_scores": PUB+"aging-13-202553-s008.txt",
    "train_clinical": PUB+"aging-13-202553-s004.xls",
    "test_clinical": PUB+"aging-13-202553-s005.xlsx",
    "train_geo": GEO+"GSE32894/matrix/GSE32894_series_matrix.txt.gz",
    "test_geo": GEO+"GSE32548/matrix/GSE32548_series_matrix.txt.gz",
    "train_raw": GEO+"GSE32894/suppl/GSE32894_non-normalized_308UCsamples.txt.gz",
    "test_raw": GEO+"GSE32548/suppl/GSE32548_non-normalized.txt.gz",
}
HASH = {
    "train_scores": "3560917cc69507f16a81039e60cc4dadda7852b946c8d9cffc39a5ce26d7d787",
    "test_scores": "f3685e70fd2a23da729aaf397366f617f8ed81d2a086ba9361751ccf9115eecc",
    "train_clinical": "4fe1797fea5f6aa7e1fed3231efe4a00e9369300bfa5afd6895b843307e60690",
    "test_clinical": "5432ca92bc201c3b6d7606926f6164fc90f3b31a5c69ef07ebdca0e32ba21e51",
    "train_geo": "a9d7f7967c15892b5f8d8e342171f379a7968eb782442814abc9ccbd3428de2b",
    "test_geo": "e27dd44069c98612f6d163fed3f39dc7806f15c0cd0b188fd94c8b9b7e0fc503",
    "train_raw": "e868ef79e4398670906492cad871a7d85470248f13befb3ea2762851fd1bc844",
    "test_raw": "aa151139b6bfe6f07c7b428524507d07a6b432068262e0cf550ad7a1ce992590",
}
IDENT = re.compile(r"(UC_[0-9]{4})_([0-9]+[a-z]?)")
DETECT = b".detection.p.value"


def specimen(s):
    return IDENT.search(s)[0]


def lineage(s):
    return IDENT.search(s)[1]


def grouped(ids):
    m = {lineage(v): v for v in ids}
    assert len(m) == len(ids), "repeated patient key inside one source"
    return m


def fetch(k):
    u = URL[k]
    for i in range(3):
        try:
            q = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(q, timeout=48) as f:
                b = f.read()
            actual = hashlib.sha256(b).hexdigest()
            if actual != HASH[k]:
                raise ValueError(f"{k}: source digest {actual} differs from audit snapshot")
            return b
        except (OSError, TimeoutError):
            if i == 2:
                raise
            time.sleep(i+1)


def series_meta(b):
    f = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)), encoding="utf-8")
    cols, char = {}, {}
    for row in csv.reader(f, delimiter="\t"):
        if not row:
            continue
        k, *v = row
        if k == "!series_matrix_table_begin":
            break
        if k == "!Sample_characteristics_ch1":
            for i, s in enumerate(v):
                if ":" in s:
                    a, z = s.split(":", 1)
                    char.setdefault(a.strip().lower(), {})[i] = z.strip()
        elif k in {"!Sample_title", "!Sample_geo_accession"}:
            cols[k] = v
    l = list(zip(cols["!Sample_title"], cols["!Sample_geo_accession"]))
    ids = {specimen(t): (gsm, i) for i, (t, gsm) in enumerate(l)}
    assert len(ids) == len(l)
    return ids, char


def score_table(b):
    head, *lines = b.decode().splitlines()
    ids, tm, ev, sc = list(csv.reader(lines, delimiter="\t"))
    assert [r[0] for r in [ids, tm, ev, sc]] == ["", "time", "status", "scores"]
    assert len(ids) == len(tm) == len(ev) == len(sc)
    declared = int(re.search(r"\(N=([0-9]+)\)", head)[1])
    scores = {k: (float(t), int(e), float(s)) for k, t, e, s in
              zip(ids[1:], tm[1:], ev[1:], sc[1:])}
    assert len(scores) == len(ids)-1
    assert all(t >= 0 and e in (0, 1) and math.isfinite(s) for t,e,s in scores.values())
    return declared, scores


def clinical(b, training):
    if training:
        sheet = xlrd.open_workbook(file_contents=b).sheet_by_index(0)
        rows = (sheet.row_values(i) for i in range(2, sheet.nrows))
        ext = lambda r:(int(r[2]), str(r[1]).lower()[:1])
    else:
        sheet = openpyxl.load_workbook(io.BytesIO(b), read_only=True, data_only=True).worksheets[0]
        rows = sheet.iter_rows(min_row=3, values_only=True)
        ext = lambda r:(int(r[1]), str(r[2]).lower()[:1])
    return {r[0]: ext(r) for r in rows if IDENT.fullmatch(str(r[0]))}


def maybe_float(v):
    try:
        return math.isfinite(float(v))
    except (ValueError, TypeError):
        return False


def risk_eval(scores, train_threshold, test_threshold):
    fits = list(scores)
    n, event = len(fits), sum(e for _,e,_ in fits)
    valid, good, tied, event_censor_same_time = 0, 0, 0, 0
    for t,e,s in fits:
        if not e:
            continue
        for tt,ee,ss in fits:
            if t < tt:
                valid += 1
                good += s>ss
                tied += s==ss
            if t == tt and not ee:
                event_censor_same_time += 1

    def logrank(c):
        u = v = 0
        for t in sorted({t for t,e,_ in fits if e}):
            risk = [(tt,e,s) for tt,e,s in fits if tt >= t]
            deaths = [(tt,e,s) for tt,e,s in risk if tt == t and e]
            nr, nh = len(risk),sum(s>c for _,_,s in risk)
            nd, hd = len(deaths),sum(s>c for _,_,s in deaths)
            u += hd - nd*nh/nr
            if nr > 1:
                v += nd*(nr-nd)*nh*(nr-nh)/(nr*nr*(nr-1))
        x = u*u/v if v else None
        nh = sum(s>c for _,_,s in fits)
        d = sum(e for _,e,s in fits if s>c)
        return {"high_n":nh,"low_n":n-nh,"high_events":d,"low_events":event-d,
                "chisq":x,"p":math.erfc(math.sqrt(x/2)) if x is not None else None}

    return {"n":n,"events":event,"comparable_pairs":valid,"concordant_pairs":good,"tied_scores":tied,
            "event_censor_same_time_pairs_excluded":event_censor_same_time,
            "harrell_c_strict_time":(good+tied/2)/valid,
            "logrank_test_median_locked":logrank(test_threshold),
            "logrank_training_median_locked":logrank(train_threshold)}


def raw_open(b):
    f = gzip.GzipFile(fileobj=io.BytesIO(b))
    hdr = next(line.rstrip(b"\r\n").split(b"\t") for line in f if line.startswith(b"ID_REF\t"))
    idx = {v:i for i,v in enumerate(hdr[1:],1)}
    def lines():
        for line in f:
            if line.startswith(b"ILMN_"):
                a = line.rstrip(b"\r\n").split(b"\t")
                assert len(a)==len(hdr)
                yield a
    return idx, lines()


def raw_compare(a, b):
    la, lr = raw_open(a)
    rb, rr = raw_open(b)
    keys = sorted({k for k in la if not k.endswith(DETECT)} &
                  {k for k in rb if not k.endswith(DETECT)})
    ii = [(la[k],rb[k],la[k+DETECT],rb[k+DETECT]) for k in keys]
    eq = [[0,0] for k in keys]
    seen = set()
    for l,r in zip_longest(lr,rr):
        assert l is not None and r is not None and l[0]==r[0] and l[0] not in seen, (
            "raw probe ordering/coverage differs from the audit snapshots"
        )
        seen.add(l[0])
        for (i,j,p,q), c in zip(ii,eq):
            c[0] += l[i]==r[j]
            c[1] += l[p]==r[q]
    return len(seen), {k.decode():c for k,c in zip(keys,eq)}


def run(crosswalk=None, with_raw=False):
    keys = [k for k in URL if with_raw or not k.endswith("_raw")]
    with ThreadPoolExecutor(len(keys)) as pool:
        b = dict(zip(keys,pool.map(fetch,keys)))
    declared_tr, tr = score_table(b["train_scores"])
    declared_te, te = score_table(b["test_scores"])
    gg, gt = [series_meta(b[k]) for k in ("train_geo","test_geo")]
    geo_tr, geo_tr_fields = gg
    geo_te, _ = gt
    cl_tr, cl_te = [clinical(b[k], i==0) for i,k in enumerate(("train_clinical","test_clinical"))]
    gm_tr, gm_te, wm_tr, wm_te = [grouped(x) for x in (geo_tr,geo_te,tr,te)]
    geo_common = sorted(gm_tr.keys() & gm_te.keys())
    win = sorted(wm_tr.keys() & wm_te.keys())
    exact = tr.keys() & te.keys()
    names = list(geo_tr_fields)
    tn = [k for k in names if k.replace("_"," ").startswith("time to dod")][0]
    en = [k for k in names if k.replace("_"," ").startswith("dod event")][0]
    valid_times, valid_events = geo_tr_fields[tn],geo_tr_fields[en]
    eligible = {k for k,(_,i) in geo_tr.items() if maybe_float(valid_times.get(i))
                and valid_events.get(i,"").lower() in ("yes","no")}
    assert set(tr) <= set(cl_tr) and set(te) <= set(cl_te)
    assert set(tr) <= set(geo_tr) and set(te) <= set(geo_te)
    score_geo_agree = [sum(v[0]==float(valid_times[geo_tr[k][1]]) and
                           v[1]==(valid_events[geo_tr[k][1]].lower()=="yes")
                           for k,v in tr.items() if k in eligible)]

    p1,p2 = median(v[2] for v in tr.values()),median(v[2] for v in te.values())
    def ev(choices,table=te):
        return risk_eval([table[k] for k in choices],p1,p2)
    walt = [wm_te[k] for k in win]
    kept = [v for k,v in wm_te.items() if k not in wm_tr]
    outcomes = {
        "training":ev(tr,tr),"test_all":ev(te),"test_common_patient_keys_only":ev(walt),
        "test_after_removing_common_patient_keys":ev(kept),
        "test_after_removing_only_same_specimen_key":ev([k for k in te if k not in exact]),
    }
    event_equiv = lambda k: tr[wm_tr[k]][1] == te[wm_te[k]][1]
    days_equiv = lambda k: abs(tr[wm_tr[k]][0]-te[wm_te[k]][0]) < 0.006
    si = {k:(cl_tr[wm_tr[k]],cl_te[wm_te[k]]) for k in win}
    out = {
        "source_digests":{k:HASH[k] for k in keys},
        "geo":{"GSE32894":len(geo_tr),"GSE32548":len(geo_te),
               "common_gsm":len({g for g,_ in geo_tr.values()} & {g for g,_ in geo_te.values()}),
               "common_patient_keys":len(geo_common),"exact_specimen_keys":len(geo_tr.keys()&geo_te.keys()),
               "GSE32894_numeric_months_and_yes_no_DOD":len(eligible),
               "GSE32548_patient_keys_shared_with_eligible_GSE32894":
                   len(grouped(eligible).keys() & gm_te.keys()),
               "training_published_score_keys_equal_eligible_GEO":set(tr)==eligible,
               "published_training_time_exact_and_event_match":score_geo_agree[0],
               "GSE32894_time_field":tn,"GSE32894_event_field":en},
        "author_score_overlap":{"training_declared":declared_tr,"test_declared":declared_te,
               "training":len(tr),"test":len(te),"same_patient_key":len(win),"same_specimen_key":len(exact),
               "same_event":sum(event_equiv(k) for k in win),
               "followup_within_0_006_months":sum(days_equiv(k) for k in win),
               "same_recorded_sex":sum(a[1]==b[1] for a,b in si.values()),
               "same_recorded_age":sum(a[0]==b[0] for a,b in si.values()),
               "risk_score_pearson":correlation([tr[wm_tr[k]][2] for k in win],
                                              [te[wm_te[k]][2] for k in win]),
               "different_specimen_patient_keys":[k for k in win if wm_tr[k]!=wm_te[k]],
               "published_clinical_rows":[len(cl_tr),len(cl_te)],
               "clinical_test_id_without_published_score":sorted(cl_te.keys()-te.keys()),
               "public_train_score_median":p1,"public_test_score_median":p2},
        "risk_results":outcomes,
    }
    pairs = {}
    if with_raw:
        n,pairs = raw_compare(b["train_raw"], b["test_raw"])
        signal = {k for k,(a,p) in pairs.items() if a==n}
        detect = {k for k,(a,p) in pairs.items() if p==n}
        both = signal & detect
        out["raw"] = {"shared_probes":n,"raw_same_specimen_keys":len(pairs),
                      "all_signal_strings_equal":len(signal),"all_detection_p_strings_equal":len(detect),
                      "both_entire_columns_equal":len(both),
                      "all_signal_strings_equal_in_both_score_tables":len(signal&exact),
                      "both_entire_columns_equal_in_both_score_tables":len(both&exact)}
        outcomes["test_after_removing_only_raw_identical_signals"] = ev([k for k in te if k not in signal or k not in tr])
        outcomes["test_after_removing_only_raw_identical_both_columns"] = ev([k for k in te if k not in both or k not in tr])
    if crosswalk:
        with open(crosswalk,"w",encoding="utf-8",newline="") as f:
            cw = csv.writer(f,lineterminator="\n")
            cw.writerow(["public_Lund_patient_key", "GSE32894_specimen","GSE32548_specimen",
                         "GSE32894_GSM","GSE32548_GSM","in_training_scores","in_test_scores",
                         "score_event_equal","score_followup_within_0_006_months",
                         "supplementary_clinical_sex_equal","supplementary_clinical_age_equal",
                         "shared_raw_probes","exact_raw_signal_cells","exact_raw_detection_p_cells"])
            for k in geo_common:
                a,c = gm_tr[k],gm_te[k]
                e,t = (int(event_equiv(k)),int(days_equiv(k))) if k in win else ("","")
                sx,ag = (int(si[k][0][1]==si[k][1][1]),int(si[k][0][0]==si[k][1][0])) if k in si else ("","")
                raw = [n,*pairs[a]] if (with_raw and a==c and a in pairs) else ["","",""]
                cw.writerow([k,a,c,geo_tr[a][0],geo_te[c][0],int(a in tr),int(c in te),e,t,sx,ag,*raw])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--with-raw",action="store_true",help="also verify two original raw gzip supplements (about 78 MB)")
    p.add_argument("--crosswalk",help="optional CSV path; only GEO identifiers and comparison flags")
    a = p.parse_args()
    print(json.dumps(run(a.crosswalk,a.with_raw),indent=2))
