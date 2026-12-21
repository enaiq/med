"""Check public adult TOWER aggregate percentages using exact decimal display rules."""
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
import json

try:
    obj = INPUT
except NameError:
    obj = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def pct(k,n):
    return D(100)*D(k)/D(n)

def rdnum(x, place):
    return x.quantize(D(place),rounding=ROUND_HALF_UP)

c=obj["comparisons"]
r,s=c["randomized"],c["exposed"]
assert (sum(r),sum(s),[a-b for a,b in zip(r,s)])==(405,376,[4,25])
assert sum(s)==c["domestic_2025_included_wording_n"]
print(f"Randomized {r} ({sum(r)}), treated {s} ({sum(s)}); differences {[a-b for a,b in zip(r,s)]}")
cr=[pct(a,b) for a,b in zip(c["composite_cr"],r)]
assert [int(rdnum(x,"1")) for x in cr]==c["ne_jm_composite_pct"]
sol=lambda target: [k for k in range(r[1]+1) if rdnum(pct(k,r[1]),"1")==target]
assert sol(5)==[7] and sol(25)==[33,34] and c["composite_cr"][1]==33
print(f"Composite remission: {[str(rdnum(x,'0.1')) for x in cr]}%; 5%-compatible k={sol(5)} and 25%-compatible k={sol(25)}")
i=[rdnum(pct(k,n),"0.1") for k,n in zip(c["grade3_or_higher_infection"],s)]
assert i==list(map(D,c["cn2026_reported_overall_pct"]))
assert i[1]-i[0]==D("18.2")
a=c["ne_jm_all_grade3_or_higher_pct"]
assert a[1]-a[0]==5
print(f"Grade >=3 infections {i[0]}% vs {i[1]}%, not the abstract's all grade >=3 AEs {a[0]}% vs {a[1]}%")
