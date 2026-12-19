#!/usr/bin/env python3
"""R73 Figure 6 optional subgroup integer fingerprint.
Pixel anchors denote published plateau centers; endpoint anchors can be vertical.
Invoke python subgroup-check.py [path_to_original_Figure_6_JPEG].
"""
from hashlib import sha256
from io import BytesIO
from json import dumps
from math import sqrt
from pathlib import Path
from statistics import mean
from sys import argv
from urllib.request import urlopen
from PIL import Image

u = "https://pmc-oa-opendata.s3.amazonaws.com/PMC8185867.1/cbm-18-517-g006.jpg"
b = Path(argv[1]).read_bytes() if len(argv) > 1 else urlopen(u, timeout=35).read()
assert sha256(b).hexdigest() == "16d7ef563e2bc377090fcb9e9ec7e8066df1d8676a816c56bf9a90077608dd22"
im = Image.open(BytesIO(b)).convert("RGB")
data = {
  "I": {
    "N": 98,
    "D": 15,
    "axis": [
      19.5,
      217
    ],
    "blue": [
      [
        585,
        24.5
      ],
      [
        606,
        27.5
      ],
      [
        632,
        30.5
      ],
      [
        652,
        32.5
      ],
      [
        658,
        35.5
      ],
      [
        698,
        38.5
      ]
    ],
    "red": [
      [
        570,
        27.5
      ],
      [
        597,
        35.5
      ],
      [
        615,
        43
      ],
      [
        632,
        51.5
      ],
      [
        655,
        66.5
      ],
      [
        686,
        74.5
      ],
      [
        709,
        82.5
      ]
    ]
  },
  "II": {
    "N": 16,
    "D": 9,
    "axis": [
      279.5,
      467.5
    ],
    "blue": [
      [
        112,
        295.5
      ],
      [
        142,
        311
      ],
      [
        166,
        342.5
      ],
      [
        206,
        358.5
      ]
    ],
    "red": [
      [
        120,
        326.5
      ],
      [
        155,
        373.5
      ],
      [
        167,
        467.5
      ]
    ]
  },
  "III": {
    "N": 36,
    "D": 25,
    "axis": [
      277,
      467
    ],
    "blue": [
      [
        339,
        288
      ],
      [
        392,
        299
      ],
      [
        418,
        310.5
      ],
      [
        425,
        321.5
      ],
      [
        452,
        344
      ]
    ],
    "red": [
      [
        307,
        286.5
      ],
      [
        321,
        296.5
      ],
      [
        343,
        306.5
      ],
      [
        361,
        326.5
      ],
      [
        372,
        336.5
      ],
      [
        396,
        416.5
      ],
      [
        418,
        437
      ],
      [
        438,
        467
      ]
    ]
  },
  "IV": {
    "N": 21,
    "D": 20,
    "axis": [
      278.5,
      466.5
    ],
    "blue": [
      [
        570,
        305
      ],
      [
        619,
        386
      ],
      [
        652,
        412.5
      ],
      [
        699,
        440
      ]
    ],
    "red": [
      [
        582,
        332
      ],
      [
        603,
        399.5
      ],
      [
        618,
        426.5
      ],
      [
        630,
        453.5
      ],
      [
        640,
        466.5
      ]
    ]
  }
}


def hue(color, x, y):
    r,g,b=im.getpixel((x,y))
    if color=="blue":
        return b>r+23 and b>g+16
    return r>g+25 and r>b+24


def search(n, ds, axis, blue, red):
    top, bottom = axis
    out = []
    for m in range(1,n):
        for d in range(min(m,ds)+1):
            if not 0<=ds-d<=n-m:
                continue
            errors=[]; steps=[]
            for yy,k,end in ((blue,m,d),(red,n-m,ds-d)):
                g=[min(end,max(0,round(k*(q-top)/(bottom-top)))) for q in yy[:-1]]+[end]
                if any(a>=b for a,b in zip(g,g[1:])):
                    break
                errors.extend(q-top-z*(bottom-top)/k for q,z in zip(yy,g))
                steps.append(g)
            else:
                out.append((sqrt(mean(t*t for t in errors)),m,n-m,d,ds-d,steps,max(abs(t) for t in errors)))
    return sorted(out)


def view(a):
    e,n,m,d,r,steps,emax=a
    return {"rmse_px":e,"max_abs_px":emax,"low_high_n":[n,m],"low_high_deaths":[d,r],"cumulative_death_steps":steps}


result={}
for s,t in data.items():
    for color in ("blue","red"):
        for x,y in t[color]:
            assert any(hue(color,c,r) for c in range(x-3,x+4) for r in range(round(y)-2,round(y)+3)), (s,color,x,y)
    a=search(t["N"],t["D"],t["axis"],[y for x,y in t["blue"]],[y for x,y in t["red"]])
    result[s]={"all_candidates":len(a),"best":view(a[0]),"next":view(a[1])}
    if s in ["III","IV"]:
        from math import ceil
        ptop,pzero=t["axis"]
        first=t["blue"][0][1]
        result[s]["first_blue_drop_lower_group_n_if_unweighted_KM_by_per_coordinate_tolerance"]={
          str(tol):ceil((pzero-ptop-2*tol)/(first-ptop+2*tol)) for tol in (1,2,3)
        }
print(dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
