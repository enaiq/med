"""Read original Elsevier Workbook into a minimal numeric fixture."""
from openpyxl import load_workbook
import json
from sys import argv
w=load_workbook(argv[1],data_only=True,read_only=False)
def cell(sheet,row,col):
    return w["Table S"+str(sheet)].cell(row,col).value
def ints_text(sheet,row,cols):
    return [str(cell(sheet,row,c)).split()[0] for c in cols]
f = dict(
    cohort={"PET_positive":276,"PET_negative":155,"MCI_dementia_PET_positive":275,"MCI_dementia_PET_negative":126},
    table2_fixed_fda_reference_counts={"PET_or_CSF_positive":255,"PET_or_CSF_negative":244,"correct_positive":201,"incorrect_positive":18,"intermediate_positive":49,"intermediate_negative":49,"incorrect_negative":5,"correct_negative":177},
    guideline_p1087={"MCI_dementia_pTau217_90_intermediate_range":["4.5","16.8"],"MCI_dementia_pTau217_95_intermediate_range":["28.5","43.4"],"within_20pct_target_range":[91,94]},
    article_sec3_4={"full_pTau217_90_intermediate_range":["2.8","13.7"],"full_pTau217_95_intermediate_range":["21.1","35.5"]},
    assay_rows=[],
    table2_fixed=dict(
      med_keys=["accuracy", "PPV", "NPV", "intermediate", "sen_low", "spec_low", "sen_high", "spec_high"],
      rows=[
        ["Fujirebio p-tau217",["0.22","0.34"],"88.3 94.0 80.1 8.8 88.4 83.2 79.0 91.0"],
        ["Fujirebio p-tau217",["0.229","0.516"],"87.8 95.8 79.6 23.7 88.0 83.2 58.0 95.5"],
        ["Fujirebio p-tau217",["0.12","0.29"],"92.6 92.9 91.7 18.8 97.1 63.9 81.2 89.0"],
        ["Fujirebio p-tau217",["0.185","0.325"],"90.3 93.2 85.5 11.6 92.4 79.4 79.7 89.7"],
        ["Fujirebio p-tau217/Aβ42",["0.007","0.009"],"86.7 87.1 86.0 3.7 93.8 67.1 92.8 75.5"],
        ["Fujirebio p-tau217/Aβ42",["0.0074","0.0132"],"89.6 91.2 86.3 10.4 93.8 69.0 86.6 85.2"],
        ["Fujirebio p-tau217/Aβ42",["0.00370","0.00738"],"85.5 84.4 94.9 19.7 99.3 23.9 93.8 69.0"],
        ["Beckman p-tau217",["0.564","1.1518"],"89.0 96.4 81.1 24.1 89.1 83.2 58.7 96.1"],
        ["Vazyme p-tau217",["3.3","5.0"],"86.9 93.6 77.1 13.5 87.3 75.5 74.6 91.0"],
        ["Lychix p-tau217",["0.154","0.210"],"90.8 93.0 86.8 8.6 93.5 76.1 86.9 88.4"],
        ["iomicsBio p-tau217",["0.529","0.758"],"89.0 90.4 86.0 9.1 93.8 67.5 88.4 83.1"]]),
    quoter_manufacturer_threshold="0.47", beckman_manufacturer_threshold="0.7281",
    metric_keys={"S8_S11":["sensitivity","specificity","accuracy","PPV","NPV"],"S12":["accuracy","PPV","NPV","intermediate"]})
for i in range(15):
    assay=cell(8,3+i,1)
    d={"assay":assay,"seven_single_marker_assays":"/" not in assay and "Manufacturer" not in assay,
       "S5":{"Fujirebio_pair_cell":f"{chr(67+i)}5" if i else None,"pair_n":cell(5,5,3+i) if i else 431},
       "S8":{"row":3+i,"youden":str(cell(8,3+i,2)),"metrics":ints_text(8,3+i,range(3,8))},
       "S11":{"row":4+i,"metrics":ints_text(11,4+i,[10,14,6,18,22])},
       "S12":{},"S13":{}}
    for target,row in [(90,4+i),(95,22+i)]:
        assert assay==cell(12,row,1)
        d["S12"][str(target)]={"row":row,"cutoffs":ints_text(12,row,[2,3]),"metrics":ints_text(12,row,[4,5,6,7])}
    for population,row in [("all",6+i),("MCI_dementia",26+i)]:
        assert assay==cell(13,row,1)
        d["S13"][population]={"row":row,"ordered_90_to_95":[ints_text(13,row,[col,col+1,col+2]) for col in range(2,18,3)]}
    f["assay_rows"].append(d)
print(json.dumps(f,ensure_ascii=False,indent=2))
