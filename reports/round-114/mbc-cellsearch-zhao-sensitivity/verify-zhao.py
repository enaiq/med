#!/usr/bin/env python3
"""DL audit of Zhao 2023 Figure 3A; all values are published aggregate HR rows."""
import json
from math import exp, fsum, log, sqrt

ROWS = [["CellSearch","Smerage",1.94,1.52,2.47],["CellSearch","Trapp",2.07,1.01,4.24],["CellSearch","Hall",2.29,1.12,4.67],["CellSearch","Radovich",2.3,0.95,5.57],["CellSearch","Karhade",2.36,0.84,6.65],["CellSearch","Rack",2.447,1.491,4.015],["CellSearch","Hayes",2.45,1.64,3.65],["CellSearch","Larsson",2.52,1.58,4.01],["CellSearch","Hayashi",3.096,1.313,7.302],["CellSearch","Dawood",3.1,1.8,5.2],["CellSearch","Jacot",3.6,2.3,5.8],["CellSearch","Shiomi-Mouri",3.816,1.839,7.917],["CellSearch","Wallwiener",4.79,2.95,7.79],["CellSearch","Cristofanilli",6.49,2.1303,19.7735],["Not CellSearch","Ramirez",0.386,0.223,0.668],["Not CellSearch","Jueckstock",1.47,0.96,2.23],["Not CellSearch","Yang",1.934,0.607,6.168],["Not CellSearch","Pang",4.98,2.06,12.02]]
def dl(rows):
    y=[log(r[2]) for r in rows]
    v=[(log(r[4]/r[3])/3.92)**2 for r in rows]
    w=[1/x for x in v]
    s=fsum(w)
    center=fsum(a*b for a,b in zip(w,y))/s
    q=fsum(a*(b-center)**2 for a,b in zip(w,y))
    df=len(rows)-1
    tau=max(0,(q-df)/(s-fsum(a*a for a in w)/s))
    i2=max(0,100*(q-df)/q)
    w=[1/(a+tau) for a in v]
    s=fsum(w)
    m=fsum(a*b for a,b in zip(w,y))/s
    return dict(n=len(rows),HR=round(exp(m),9),CI95=[round(exp(m+d*1.96/sqrt(s)),9) for d in (-1,1)],
        Q=round(q,9),I2_percent=round(i2,9),tau2=round(tau,9))
def grouping(rows):
    return dict(overall=dl(rows),CellSearch=dl([r for r in rows if r[0]=="CellSearch"]),
      other_label=dl([r for r in rows if r[0]=="Not CellSearch"]))
def changed(rows,move=False):
    key="CellSearch" if move else "Not CellSearch"
    return [r if r[1]!="Ramirez" else [key,r[1],1/r[2],1/r[4],1/r[3]] for r in rows]
def pick_mother(rows,retain="Hayes"):
    return [r for r in rows if r[1] not in ("Hayes","Cristofanilli") or r[1]==retain]
z=next(r for r in changed(ROWS) if r[1]=="Ramirez")
print(json.dumps({
    "reciprocal_Ramirez_CTC_positive_vs_negative":[round(x,9) for x in z[2:]],
    "reciprocal_EPISPOT_separate_estimate_control":[round(1/x,9) for x in (.467,.883,.247)],
    "same_trial_two_OS_rows_printed_weight_percent":round(7.00+3.47,2),
    "same_trial_two_PFS_DFS_rows_printed_weight_percent":round(8.17+2.80,2),
    "published_orientation_and_groups":grouping(ROWS),
    "reciprocal_only_same_groups":grouping(changed(ROWS)),
    "reciprocal_also_move_to_CellSearch":grouping(changed(ROWS,True)),
    "reciprocal_move_and_keep_Hayes":grouping(pick_mother(changed(ROWS,True))),
    "reciprocal_move_and_keep_Cristofanilli":grouping(pick_mother(changed(ROWS,True),"Cristofanilli"))
},indent=2,ensure_ascii=False,sort_keys=True))
