"""从上海原PDF提取图1的色线位置。python extract_curve.py zhang.pdf；需Pillow和Poppler。"""
import json
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

from PIL import Image

HERE=Path(__file__).resolve().parent
F=json.loads((HERE/"inputs.json").read_text())["shanghai_2020"]["figure1"]
source=Path(sys.argv[1]).resolve(strict=True)
with TemporaryDirectory(dir=source.parent) as d:
    prefix=Path(d)/"raw"
    subprocess.run(["pdfimages","-f","3","-l","3","-png",str(source),str(prefix)],check=True)
    im=Image.open(str(prefix)+"-000.png").convert("RGB")
    assert list(im.size)==F["native_size"], im.size
    x0,x300=F["overall_panel_x0_x300"]
    a=F["nominal_x_scan_buffer"]
    data=[]
    for t in range(0,F["last_reported_month"]+1,F["rectangle_months"]):
        x=round(x0+t*(x300-x0)/300)
        rows=[]
        for j in range(x-a,x+a+1):
            for y in range(30,206):
                r,g,b=im.getpixel((j,y))
                if b>=110 and b-r>=40 and b-g>=35 and not (j>=881 and y<55):
                    rows.append(y)
        assert rows,t
        data.append([t,x,min(rows),median(rows),max(rows)])
    print(json.dumps(data,ensure_ascii=False,indent=2))
