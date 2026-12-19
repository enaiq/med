#!/usr/bin/env python3
"""Silva Figures 2–6: manual figure transcription and aggregate variance checks."""
import json
import math

# Each printed row: drug N/mean/SD, placebo N/mean/SD.
forest = {
    "2_ADAS-Cog13":[
        [93,2.91,.659,90,4.77,.660], [607,32.72,12.44,677,34.53,12.00],
        [93,2.91,.659,90,4.77,.660], [431,29.77,10.65,460,31.17,10.37]],
    "3_ADCS-iADL":[
        [93,-3.98,.738,90,-5.20,.743], [591,44.53,11.06,661,34.53,12.00],
        [93,-3.98,.738,90,-5.20,.743], [420,46.12,10.26,451,31.17,10.37]],
    "4_CDR-SB":[
        [93,1.22,.176,90,1.58,.178], [598,5.25,3.21,672,5.80,3.22],
        [93,1.22,.176,90,1.58,.178], [424,4.64,2.90,459,5.13,2.93]],
    "5_iADRS":[
        [93,-6.86,1.135,91,-10.06,1.141], [583,96.98,20.87,653,93.82,20.38],
        [93,-6.86,1.135,91,-10.06,1.141], [418,101.31,18.23,444,98.88,17.96]],
    "6_MMSE":[
        [91,-2.35,.386,90,-2.98,.390], [600,20.71,5.52,679,19.79,5.51],
        [91,-2.35,.386,90,-2.98,.390], [429,22.00,4.90,465,21.30,4.82]],
}
expected = {
    "2_ADAS-Cog13":(-1.86,-1.99,-1.72),
    "3_ADCS-iADL":(6.82,.16,13.48),
    "4_CDR-SB":(-.36,-.40,-.33),
    "5_iADRS":(3.19,2.96,3.42),
    "6_MMSE":(.64,.56,.71),
}
# JAMA Table 2 observed ADCS-iADL, following the same donor-first order.
proper_raw = {1:(43.30,10.61), 3:(45.10,9.82)}
# ClinicalTrials.gov NCT03367403 outcome measures [0..4], direct adjusted comparison.
mintun = {
    "2_ADAS-Cog13":[93,93,2.91,.659,4.77,.660,-1.86,-3.63,-.09,.040,.898],
    "3_ADCS-iADL":[93,91,-3.98,.738,-5.20,.743,1.21,-.77,3.20,.230,1.009],
    "4_CDR-SB":[93,90,1.22,.176,1.58,.178,-.36,-.83,.12,.139,.239],
    "5_iADRS":[93,91,-6.86,1.135,-10.06,1.141,3.20,.12,6.27,.042,1.560],
    "6_MMSE":[91,90,-2.35,.386,-2.98,.390,.64,-.40,1.67,.227,.525],
}
z = 1.959963984540054


def effect(row):
    n1,m1,s1,n0,m0,s0 = row
    return m1-m0, s1*s1/n1+s0*s0/n0


def intact(rows, method="REML"):
    m,v = zip(*(effect(r) for r in rows))
    w = [1/t for t in v]
    wtot = sum(w)
    mean = sum(y*wi for y,wi in zip(m,w))/wtot
    q = sum(wi*(y-mean)**2 for y,wi in zip(m,w))
    tau2 = max(0.,(q-(len(w)-1))/(wtot-sum(wi*wi for wi in w)/wtot))
    tau2_dl = tau2
    if method == "REML":
        def score(t):
            wt = [1/(vi+t) for vi in v]
            sw = sum(wt)
            mw = sum(yi*wi for yi,wi in zip(m,wt))/sw
            a = sum(wi**2 * (yi-mw)**2 for yi,wi in zip(m,wt))
            return a - (sw - sum(wi**2 for wi in wt)/sw)
        if score(0) <= 0:
            tau2 = 0.
        else:
            lo,hi = 0.,1.
            while score(hi) > 0:
                hi *= 2
            for _ in range(80):
                mid = (lo + hi)/2
                if score(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            tau2 = (lo + hi)/2
    w = [1/(t+tau2) for t in v]
    rw = sum(w)
    s = sum(y*wi for y,wi in zip(m,w))/rw
    se = math.sqrt(1/rw)
    return {"mean":s,"ci":[s-z*se,s+z*se], "p_2s":math.erfc(abs(s/se)/math.sqrt(2)),
            "tau2_model":tau2,"tau2_dl":tau2_dl,"q":q}


checks = {}
for name, rows in forest.items():
    assert rows[0] == rows[2]
    r = mintun[name]
    assert rows[0][1:3] == [r[2],r[3]] and rows[0][4:] == [r[4],r[5]]
    res = intact(rows)
    assert tuple(round(v,2) for v in [res["mean"],*res["ci"]]) == expected[name]
    n = [sum(row[i] for row in rows) for i in (0,3)]
    m,v = effect(rows[0])
    checks[name] = {"picture_combined":res,"picture_sum_n":n,
                    "overlap_entries":sum(rows[2][i]+rows[3][i] for i in (0,3)),
                    "mintun_picture_se":math.sqrt(v),"mintun_picture_ci":[m-z*math.sqrt(v),m+z*math.sqrt(v)],
                    "mintun_registry_p":r[9], "mintun_registry_ci":r[7:9],
                    "mintun_registry_se":r[10], "mintun_registry_model_n":r[:2]}
adcs = forest["3_ADCS-iADL"]
adas = forest["2_ADAS-Cog13"]
for pos in (1,3):
    assert adcs[pos][4:] == adas[pos][4:]
    assert adcs[pos][3] != adas[pos][3]
replaced = [row[:4]+list(proper_raw[pos]) if pos in proper_raw else row[:] for pos,row in enumerate(adcs)]
checks["3_ADCS-iADL"]["using_declared_DerSimonian_Laird_method"] = intact(adcs, method="DL")
checks["3_ADCS-iADL"]["sims_picture_diffs"] = [effect(adcs[pos])[0] for pos in (1,3)]
checks["3_ADCS-iADL"]["sims_correct_raw_level_diffs"] = [effect(replaced[pos])[0] for pos in (1,3)]
checks["3_ADCS-iADL"]["sims_published_ncs2_baseline_change_diffs"] = [1.70,1.83]
checks["3_ADCS-iADL"]["isolate_placebo_column_only_other_known_issues_retained"] = intact(replaced)
print(json.dumps(checks, indent=2, allow_nan=False))
