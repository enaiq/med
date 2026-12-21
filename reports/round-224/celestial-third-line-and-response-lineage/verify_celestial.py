"""Reproduce public CELESTIAL group-count checks without network."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys

def dec(x):
    return Decimal(str(x))

def pct(x,n,k=4):
    return (dec(x)*100/dec(n)).quantize(dec("1e-"+str(k)),ROUND_HALF_UP)

def fisher_2s(x,n,y,m):
    total=x+y
    def ways(z):
        return comb(n,z)*comb(m,total-z)
    return Fraction(sum(ways(z) for z in range(max(0,total-m),min(n,total)+1)
                        if ways(z)<=ways(x)),comb(n+m,total))

def main(e):
    assert e["trial_id"] == "NCT01908426"
    p=e["published"]
    cn=e["chinese_and_upstream"]
    assert sum(p["randomized"])==cn["north_total_printed"]==707
    assert sum(cn["north_orr_arm_n"])==708
    assert cn["asco_orr_treatment_arm_n"]==cn["north_orr_arm_n"][0]==471
    assert sum(p["safety"])==704
    s=p["prior_n_categories"]
    assert [sum(s["experimental"]),sum(s["control"])]==p["randomized"]
    assert [s["experimental"][2],s["control"][2]]==p["third_line"]==[130,62]
    assert sum(p["third_line"])==cn["north_third_line_said_cabozantinib"]==192
    print("Third-line stratum:",p["third_line"],"total %",pct(192,707,2))
    n,m=p["randomized"]
    x,y=p["orrr_confirmed_pr"]
    x1,y1=p["sd"]
    assert [x+x1,y+y1]==p["dcr_total"]==[300,79]
    rates=[pct(x+x1,n),pct(y+y1,m)]
    assert rates==[dec("63.8298"),dec("33.3333")]
    assert [pct(x+x1,n,0),pct(y+y1,m,0)]==[64,33]
    print("Disease control: %",", ".join(map(str,rates)))
    alt=pct(x,cn["asco_orr_treatment_arm_n"])
    assert pct(x,n)==dec("3.8298") and alt==dec("3.8217")
    assert pct(x,n,0)==pct(x,471,0)==4
    p_fisher=float(fisher_2s(x,n,y,m))
    assert round(p_fisher,4)==p["ema_orr_p_fisher_display"]
    assert p["ema_orr_p_stratified"]!=round(p_fisher,4)
    assert dec(p["fda_os_p"]).quantize(dec("0.001"),ROUND_HALF_UP)==dec(p["os_p_printed"])
    assert p["os_p_printed"]==cn["fan_os_table_p"]
    print("ORR unstratified two-sided Fisher",f"{p_fisher:.10f}")
    print("Regulatory stratified ORR P:",p["ema_orr_p_stratified"],"; OS P:",p["fda_os_p"])

if __name__=="__main__":
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("evidence.json")
    data=globals().get("INPUT")
    main(json.loads(p.read_text(encoding="utf-8")) if data is None else data)
