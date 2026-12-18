# 方法对照：检测数守恒与正确细胞母集合

## 查证结果

以 Qian 等的独立泛癌单细胞研究为对照，[论文](https://www.nature.com/articles/s41422-020-0355-0)的结直肠癌、肺癌和卵巢癌联合发现集得到 **451 项同基因跨簇比较，区间分离 0 项**；作为人为错误分母对照，将乳腺癌验证集细胞并入发现集，得到 **340/451 项相互不相容（计入单列本身无可行整数的配对）**。

[正文的发现集](https://pmc.ncbi.nlm.nih.gov/articles/PMC7608385/#Par6)使用三种癌症，[乳腺癌](https://pmc.ncbi.nlm.nih.gov/articles/PMC7608385/#Sec11)用于另行验证。对照脚本从[补表 S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC7608385.1/41422_2020_355_MOESM16_ESM.xlsx)的 `cell subtype` 页匹配簇人数，再用[补表 S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC7608385.1/41422_2020_355_MOESM17_ESM.xlsx)中 9 个可以定位全部目标簇人数的工作表计算。S5 本身定义了两列分别为目标簇与其他簇的检出比例。对照沿用[胰腺癌主核查补件](addendum-zh.md)的保守舍入边界，调用同一整数区间函数。证据与复算见 [`calibration-results.json`](calibration-results.json)、`python3 verify_calibration.py`。

## 范围

人为错误分母是对照操作，不是 Qian 等论文的异常；该对照说明不同母集合会制造分离，不能替代对胰腺癌原始分析细胞清单的核验。
