# 原始来源与复算入口

本目录使用机构与出版社公开发布的档案。下载文件由来源方托管；[matched-ids.csv](matched-ids.csv)保留公开样本编号、队列和匹配指示。

## 论文定位

| 对象 | 原始定位与版本 |
|---|---|
| **Lei Zheng、Jin-jing He、Kai-xiang Zhao、Ya-fei Pan、Wei-xian Liu（2024）** | [出版社全文](https://www.sciencedirect.com/science/article/pii/S2468054024000246)；[PMC 原 XML](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC10950607.1/PMC10950607.1.xml)、[原 PDF](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC10950607.1/PMC10950607.1.pdf)、[图 8 源图](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC10950607.1/gr8.jpg)。§2.1 与表 1 两组去向及记录特征；§2.5 锁定的线性公式与中位数分组；§2.6 生存曲线和 survivalROC；正文结果与图 8B/C（原版页 417）验证结果。图 8C 三个 AUC 标签按 365/1095/1825 天为 0.81/0.86/0.83。图 8B 的分组 HR 为 5.76［4.09,8.09］，正文 P=1.1×10⁻²⁸。 |
| **Wang 等（2022，ICOS）** | [Frontiers 原文](https://www.frontiersin.org/journals/oncology/articles/10.3389/fonc.2022.946967/full)；Methods → Sample collection 描述 CGGA301、CGGA325 及样本交叠；[图 11 源图](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC9582985.1/fonc-12-946967-g011.jpg) G 为 CGGA301 按年龄、WHO、IDH 调整模型（连续 ICOS）；[图 S10](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC9582985.1/Image_10.tif) D 为 CGGA325 的二分类 ICOS/二分类年龄调整模型，低/高 ICOS 184/124、HR 1.57［1.19,2.09］、P=.002。 |
| **Liu 等（2023，iMeta）** | [出版社正文 Methods → Data sources and processing](https://onlinelibrary.wiley.com/doi/full/10.1002/imt2.127)；[PMC 索引](https://pmc.ncbi.nlm.nih.gov/articles/PMC10989959/)及[原始补充表工作簿](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC10989959.1/IMT2-2-e127-s002.xlsx)的 Table S5 页；RNA 发现组 532 = 144+139+249，七套微阵列合并外部验证 758，含 CGGA301 124 条。S5 为汇总量，S6/S7 单行资料为郑大自有样本。 |
| **Zhao 等（2021，CGGA 资源说明）** | [资源原文](https://doi.org/10.1016/j.gpb.2020.10.005)；[机构 About](https://www.cgga.org.cn/about.jsp)、[机构下载](https://www.cgga.org.cn/download.jsp)、[旧版本入口](https://www.cgga.org.cn/download_old_version.jsp)。采用固定 dataset ID 及文件名区分序列批次。 |
| **期刊归属** | [ISSN 中国／北京记录](https://portal.issn.org/resource/ISSN/2468-0540)；[科爱期刊页面](https://www.keaipublishing.com/en/journals/non-coding-rna-research/)。 |
| **方法参照** | [CRAN survivalROC](https://cran.r-project.org/web/packages/survivalROC/)列 KM 与 NNE 选项。复算 IPCW 输出为公开数据敏感性指标，由代码明确权重，和出版社原图指标分列。 |

## 原始文章文件完整性（SHA-256）

| 文件 | SHA-256 |
|---|---|
| Zheng XML | fe8b6bee93a77e02d41a7477322e45e7b42c8bc4ee4ca90ef43b08a6944cfea8 |
| Zheng PDF | 00759a528c81a34869a007165553ad1dcd0a62ffc12e93074a1f969340710ed3 |
| Zheng Figure 8 (JPG) | d9c34296af13d5236291dc9030bb91350013f5286ab17ebfb7b39f6cb5151635 |
| Wang Figure 11 (JPG) | bc8ef0bb87d729a86ce188b23ccf12bc17539ecf5606e9931268ea99480ed861 |
| Wang Figure S10 (TIFF) | 9993cc077fb6995bc4585a5f5f6c2336f4c32a225ec0f85ea4a25465655ea0b0 |
| Liu Supporting Tables (XLSX) | 159896d4037a237c46cc2c0cdba5241732a1979f3cb96a3e5aa0c87fc34402fe |

## 原始数据及复算

临床文件：2020-05-06 官方档 ([301](https://www.cgga.org.cn/download/20200506/CGGA.mRNA_array_301_clinical.20200506.txt.zip)、[325](https://www.cgga.org.cn/download/20200506/CGGA.mRNAseq_325_clinical.20200506.txt.zip)、[693](https://www.cgga.org.cn/download/20200506/CGGA.mRNAseq_693_clinical.20200506.txt.zip)、[WES286](https://www.cgga.org.cn/download/20200506/CGGA.WEseq_286_clinical.20200506.txt.zip))；[2019-11-28 档](https://www.cgga.org.cn/download/20191128/download.jsp)对应文件路径和摘要见 verify.py。表达文件来自 CGGA 原发的[芯片基因级矩阵](https://www.cgga.org.cn/download/20200506/CGGA.mRNA_array_301_gene_level.20200506.txt.zip)及 [325 RSEM FPKM 矩阵](https://www.cgga.org.cn/download/20200506/CGGA.mRNAseq_325.RSEM-genes.20200506.txt.zip)。所有输入完整摘要写入脚本。

Python 3、NumPy、SciPy：
~~~
OPENBLAS_NUM_THREADS=1 python3 verify.py --cache ./cgga-inputs --crosswalk matched-ids.csv > results.json
~~~

对照字段：CGGA_ID 完全相同；存活时长取 OS，事件取 Censor（1 死亡、0 删失）；同号计数包括发布记录，可用 OS 和事件列另计。机器结果的 versions 包含两版各队列基数与表 1 可复核边际值。旧版临床敏感性使用同一 2020 表达档，以区分随访字段修订与样本重用。
