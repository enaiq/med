"""Independent standard-library reconstruction from published aggregate fields."""
import json
from math import erfc, exp, log, sqrt
from pathlib import Path
import sys

Z = 1.959963984540054


def dl(rows):
    y = [log(h) for h, _, _ in rows]
    v = [(log(u/l)/(2*Z))**2 for _, l, u in rows]
    w = [1/x for x in v]
    sw = sum(w)
    fixed = sum(a*b for a,b in zip(y,w))/sw
    q = sum(a*(b-fixed)**2 for a,b in zip(w,y))
    df = len(rows)-1
    tau = max(0, (q-df)/(sw-sum(a*a for a in w)/sw))
    wr = [1/(x+tau) for x in v]
    mu = sum(a*b for a,b in zip(y,wr))/sum(wr)
    se = 1/sqrt(sum(wr))
    return (exp(mu), exp(mu-Z*se), exp(mu+Z*se),
            q, 100*max(0,1-df/q), tau, mu, se)


def show(name,val):
    h,l,u,q,i2,tau,_,_=val
    print(f"{name}: HR {h:.9f} [{l:.9f}, {u:.9f}]; Q={q:.7f}; I^2={i2:.5f}%; tau^2={tau:.8f}")


def main(data):
    f = data["flow"]
    raw, fig = f["text_section_3_1"], f["figure_1"]
    assert fig["identified"] - fig["duplicate_excluded"] == fig["screened"]
    assert fig["screened"] - sum(fig["exclusion_boxes"]) == fig["full_text_assessed"]
    assert sum(fig["exclusion_boxes"]) == fig["screening_exclusions_total"]
    assert raw["included_studies"] == raw["rct"] + raw["single_arm_parent_trials"]
    assert fig["included_studies"] == raw["rct"] + f["section_3_3_1_single_arm_cohorts"]
    print("Abstract-screening flow, text minus figure:",
          raw["identified"] - fig["identified"], raw["full_text_assessed"] - fig["full_text_assessed"])
    print("Included units: text",raw["included_studies"],"figure",fig["included_studies"])

    t = data["trials"]
    pfs, os = ([r[k] for r in t] for k in ("pfs", "os"))
    assert [sum(r["n"][a] for r in t) for a in (0,1)] == [1359,1358]
    by_cancer = [r["cancer"]=="BC" for r in t]
    by_age_sg = [r["median_age_by_arm"][0]<60 for r in t]
    by_age_tpc = [r["median_age_by_arm"][1]<60 for r in t]
    assert by_cancer == by_age_sg == by_age_tpc == [True,True,True,False,False]
    print("Identical breast vs other and <60 vs >=60 trial partitions:",by_cancer)

    p=data["published"]
    for tag,rows in (("OS",os),("PFS",pfs)):
        result = dl(rows)
        breast = dl([r for r,b in zip(rows,by_cancer) if b])
        other = dl([r for r,b in zip(rows,by_cancer) if not b])
        assert tuple(round(x,3) for x in result[:3]) == tuple(p["overall"][tag])
        assert tuple(round(x,3) for x in breast[:3]) == tuple(p["breast"][tag])
        show(tag, result)
        show(tag+" breast", breast)
        p_proxy=erfc(abs(breast[6]-other[6])/(sqrt(2)*sqrt(breast[7]**2+other[7]**2)))
        print(f"{tag} exploratory between-subgroup log-Wald proxy P={p_proxy:.7f}, same for either partition.")

    table=[r[:] for r in os]
    table[0][0]=float(p["ascent_os_table2_display"])
    show("OS if Table 2 printed 0.5 is treated as 0.50",dl(table))
    assert round(dl(table)[0],3) == .717

    sa=data["single_arm"]
    for k in ("PFS","OS","DOR"):
        a,b,c=(sa[loc][k] for loc in ("abstract", "body_section_3_3_2","native_figure6"))
        print(f"Single-arm {k} abstract/body/figure: {a}/{b}/{c}")
        assert a != b
    for k in ("ORR","DCR","CBR"):
        a,b,c=(sa["response_rates_pct"][loc][k] for loc in
               ("abstract", "body_section_3_3_3", "native_figure6"))
        print(f"Single-arm {k} abstract/body/figure: {a}/{b}/{c}")
        assert a != b == c
    print("PASS: public aggregate verification.")


if __name__ == "__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    with path.open(encoding="utf-8") as handle:
        main(json.load(handle))
