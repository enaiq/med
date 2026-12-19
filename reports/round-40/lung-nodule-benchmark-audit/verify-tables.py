#!/usr/bin/env python3
"""Audit source table equivalences, printed performance, and public endpoint implementation."""
import argparse, decimal as D, hashlib, json, re, shutil, subprocess, urllib.request, zipfile
from pathlib import Path

SOURCES = {
 "Zhao2022":"https://pmc.ncbi.nlm.nih.gov/articles/PMC9927347/",
 "DeepLung2018":"https://arxiv.org/pdf/1801.09555",
 "DeepLungReadme":"https://raw.githubusercontent.com/uci-cbcl/DeepLung/caa79ca248e0684bd2b2df844c868eb772cf5012/README.md",
 "Zuo2019":"https://ieeexplore.ieee.org/ielx7/6287639/8600701/08662660.pdf#page=10",
 "HuAttributionEarlier":"https://www.mdpi.com/2076-3417/9/16/3261",
 "CACNNIDPaper":"https://fei-lab.org/wp-content/uploads/2025/07/Lungnodule_Hao_2023SPIE.pdf",
 "CACNNIDCode":"https://codeload.github.com/MIAinCS/CACNNID/zip/49b504424a2b77f40a7a0ade72b615c4c0baa8f8",
 "SaihoodArticle":"https://link.springer.com/content/pdf/10.1186/s12911-024-02820-9.pdf",
 "SaihoodFig4":"https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/MediaObjects/12911_2024_2820_Fig4_HTML.png",
 "SaihoodFig11":"https://media.springernature.com/full/springer-static/image/art%3A10.1186%2Fs12911-024-02820-9/MediaObjects/12911_2024_2820_Fig11_HTML.png",
}
FILES={"deep-readme.md":"DeepLungReadme","deep.pdf":"DeepLung2018","cac.pdf":"CACNNIDPaper","cac-code.zip":"CACNNIDCode",
       "bmc.pdf":"SaihoodArticle","bmc-fig4.png":"SaihoodFig4","bmc-fig11.png":"SaihoodFig11"}
T1={
 "Lin_R-CNN_ref9":[692,771,809,863,895,914,923,838],
 "Dou_3D_CNN_ref25":[659,745,819,865,906,933,946,839],
 "Liao_Deep_leaky_ref26":[662,746,815,864,902,918,932,834],
 "Bray_Deep_Lung_ref27":[692,769,824,865,893,917,933,842],
 "Krizhevsky_Deep_CNN_ref28":[672,694,714,739,766,787,822,742],
 "Shi_LIF-Net_ref29":[702,746,797,842,861,915,936,828],
 "Xie_Deep_CNN_ref30":[734,744,763,796,824,832,834,790],
 "Hu_SE_ref31":[655,745,807,849,880,907,925,824],
 "Pezeshk_CNN_ref32":[637,723,804,865,907,938,952,832],
 "Eun_2D_CNN_ref33":[688,726,813,865,899,930,947,838],
 "own_MS-CSANet":[697,759,826,871,902,919,935,844],
}
T3={
 "Res18_3D":[662,746,815,864,902,918,932,834],
 "Res18+MSB":[672,764,807,870,887,920,925,835],
 "Res18+CBAM":[689,750,819,876,907,918,930,841],
 "Res18+CBAM+MSB":[689,772,804,867,896,908,923,837],
 "Res18+MSB+CBAM":[697,759,826,871,902,919,935,844],
}
PUBLISHED={
 "Zuo_2019_Table5_MRC_6loss":[672,694,714,739,766,787,822,742],
 "Xiao_2019_Table3_UACNN":[655,745,807,849,880,907,925,824],
}
# Hao et al., Table 1 (first three columns) and Table 2 (last four, in integer bps).
CAC=[
[89,138,78997,9420,9899,9898,9659],
[89,170,70842,9059,9894,9892,9476],
[89,181,74277,9227,9895,9893,9561],
[89,158,75792,8924,9878,9876,9401],
[89,170,76413,9706,9859,9858,9782],
[89,127,75564,9134,9911,9909,9522],
[89,154,76517,9221,9872,9870,9546],
[89,120,74943,9167,9853,9852,9510],
[88,195,74293,9128,9906,9904,9517],
[88,144,75780,9653,9743,9743,9698],
]
BMC={
 "Figure4_Scenario1_proposed":[201,9,19,189],
 "Figure4_Scenario2_LUNA16_proposed":[189,67,70,174],
 "Figure4_Scenario2_LUNGx_proposed":[25,9,12,27],
 "Figure11_Scenario2_Pyramid":[166,82,91,161],
 "Figure11_Scenario2_Reinforcement":[152,90,99,159],
 "Figure11_Scenario2_MD-GAN":[142,98,101,159],
 "Figure11_Scenario2_proposed":[189,67,70,174],
 "Scenario2_proposed_body_text_scores":[142,101,98,159],
}
def round_rat(n,d):
    return D.Decimal(n)/D.Decimal(d)
def match_positive(n,bps):
    return [i for i in range(n+1) if abs((10000*i/n)-bps)<=.50000001]
def ztext(path,end):
    with zipfile.ZipFile(path) as z:
        n=next(n for n in z.namelist() if n.endswith("/"+end))
        return z.read(n).decode()
def rows_readme(t):
    ans={}
    for line in t.splitlines():
        parts=line.strip().split()
        sub=[" ".join(parts[:-8]),*parts[-8:]] if len(parts)>=9 else []
        if len(sub)==9 and all(re.fullmatch("0[.]\\d+",x) for x in sub[1:]):
            ans[sub[0]]=[int(D.Decimal(x)*1000) for x in sub[1:]]
    assert {"3D RES","3D DPN","DIAG_ConvNet","Dou et al 2017"}<=ans.keys()
    return ans
def pdf(path):
    return subprocess.check_output(["pdftotext","-layout",str(path),"-"]).decode()
def main(path,b):
    table2=json.loads(b.read_bytes())["luna"]["folds"]
    t=path/"deep-readme.md"
    trusted=rows_readme(t.read_text())
    old=dict(trusted,**PUBLISHED)
    comparisons={f"{where}:{q}":[k for k,v in old.items() if v==r] for where,table in [("zhao_table1",T1),("zhao_table3",T3)] for q,r in table.items()}
    assert comparisons["zhao_table3:Res18_3D"]==["3D RES"]
    src_deep=pdf(path/"deep.pdf")
    assert all(m in src_deep for m in ("Faster R-CNN is 83.4%","Faster R-CNN is 84.2%"))
    cac_pdf=pdf(path/"cac.pdf")
    for needle in ("95.67%", "98.71%", "78997","76517"):
        assert needle in cac_pdf, needle
    tran=ztext(path/"cac-code.zip","train.py")
    prep=ztext(path/"cac-code.zip","tools/data_preprocessing.py")
    terminal=tran.split("def validate(",1)[1]
    markers= ["_, pred = torch.max(output, 1)","all_preds.extend(pred.cpu().numpy())",
              "auc = roc_auc_score(all_targets, all_preds)","Sensitivity = TP/float(TP+FN)","Specificity = TN/float(TN+FP)"]
    assert all(m in terminal for m in markers)
    assert "candidates_V2.csv" in prep
    outer=[]
    for i,(n,p,q,se,sp,ac,ar) in enumerate(CAC):
        fold=table2[str(i)]
        assert (n,p,q)==(fold["scans"],fold["v2_positive_candidates"],fold["v2_negative_candidates"])
        exact=match_positive(p,se)
        assert len(exact)==1
        tp=exact[0]
        y=[fp for fp in range(max(0,round(q*(1-sp/10000))-8),min(q,round(q*(1-sp/10000))+8)+1)
           if abs(10000*(q-fp)/q-sp)<=.50000001 and abs(10000*(tp+q-fp)/(p+q)-ac)<=.50000001 and abs(5000*(tp/p+(q-fp)/q)-ar)<=.50000001]
        outer.append({"fold":i,"published_bps":[se,sp,ac,ar],"true_positive_candidates_from_rounded_sensitivity":tp,
                      "false_positive_candidates_joint_integer_range":[min(y),max(y)] if y else None,
                      "printed_AUC_minus_average_printed_sen_spe_bps":ar-(se+sp)/2})
    bmctxt=pdf(path/"bmc.pdf")
    assert all(x in " ".join(bmctxt.split()) for x in ("72.6%", "72.3%", "true positives (142), true negatives (159), false positives"))
    assert BMC["Scenario2_proposed_body_text_scores"]==[BMC["Figure11_Scenario2_MD-GAN"][i] for i in [0,2,1,3]]
    def cm(row):
        tp,fn,fp,tn=row;n=sum(row)
        return {"printed_counts_TP_FN_FP_TN":row,"n":n,"ground_truth_support":[tp+fn,tn+fp],
                "accuracy":(tp+tn)/n,"precision":tp/(tp+fp),"recall":tp/(tp+fn),"F1":2*tp/(2*tp+fn+fp)}
    referenced={q:{k:{"reported_from_rounded_sensitivity":sum(v[:7])/7000,"printed_cpm":v[7]/1000} for k,v in tab.items()}
                for q,tab in [("table1",T1),("table3",T3)]}
    return {"sources":SOURCES,"digests":{n:hashlib.sha256((path/n).read_bytes()).hexdigest() for n in FILES},
            "zhao_FROC_rows_from_original_tables_as_thousandths":{"table1":T1,"table3":T3,"historical_tables":old,"equal_rows":comparisons,"cpm_average_control":referenced},
            "hao_all_10_folds_exactly_reproduce_paper_Table1_from_official_v2":True,
            "hao_public_code_uses_argmax_labels_in_AUC":True,"hao_table2_integer_and_average_check":outer,
            "Saihood_BMC_original_matrix_recalculation":{k:cm(r) for k,r in BMC.items()}}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source-dir",required=True,type=Path)
    p.add_argument("--benchmark",required=True,type=Path);p.add_argument("--fetch-missing",action="store_true")
    a=p.parse_args()
    if a.fetch_missing:
        a.source_dir.mkdir(exist_ok=True,parents=True)
        for n,k in FILES.items():
            dst=a.source_dir/n
            if not dst.exists():
                with urllib.request.urlopen(urllib.request.Request(SOURCES[k],headers={"User-Agent":"Mozilla/5.0"}),timeout=60) as r,dst.open("wb") as f:
                    shutil.copyfileobj(r,f)
    print(json.dumps(main(a.source_dir,a.benchmark),indent=2,sort_keys=True))
