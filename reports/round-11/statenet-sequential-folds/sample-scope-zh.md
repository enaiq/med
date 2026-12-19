# StateNet 补充核查：双归档、样本门槛与细胞系身份映射

1. **正文报出 800 与 100 两个样本门槛，归档中的 CCLE 代码逐池保留细胞数 >100 的细胞系。** Discussion 首段将排除少于 800 个细胞的样本与 159,372 个细胞、245 个细胞系并列叙述；Materials and methods → *Pan-cancer commonalities from NMF and clustering* 首段报告剔除 20 个少于 100 个细胞的数据集、270 个进入 NMF。若将 800 理解为这 245 个最终细胞系各自的最低数量，共需至少 196,000 个细胞，差 36,628 个；在该划分中至少 46 个系低于 800。[出版正文](https://academic.oup.com/gpb/article/24/3/qzaf123/8362871)；[辅助函数第 289–293 行](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/CellLine_Atlas_Part2.R#L289-L293)；[九个池第 458–482 行](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/CellLine_Atlas_Part2.R#L458-L482)。
2. **表 S6 中的两个前列腺细胞系指纹列，经 S3 映射得到同一组稳定标识。** S3 `Cell Line Details` 第 239 行 `LNCAPCLONEFGC`、第 241 行 `LNCaP` 均列出 `ACH-000977 / SIDM00683 / CVCL_1379`。S6 `Cell State Fingerprint` 中 `DT3` 的 `LNCAP` 峰值为 EMT-III `0.95210`（`DT13`），`DU3` 的 `LNCAPCLONEFGC` 峰值为 Hypoxia/Lipid Metabolism `0.92295`（`DU21`）。两列 21 维指纹有 16 个分量数值相异，余弦相似度为 `0.0028654564`。Cellosaurus 将 LNCaP 登记为 `CVCL_0395`，其子克隆 LNCaP clone FGC 登记为 `CVCL_1379`。[作者补件原始 ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13833375.1/qzaf123_supplementary_data.zip)；[LNCaP](https://www.cellosaurus.org/CVCL_0395)；[子克隆 FGC](https://www.cellosaurus.org/CVCL_1379)；[Sanger 模型 SIDM00683](https://cellmodelpassports.sanger.ac.uk/passports/SIDM00683)。

论文：Wen 等，*Profiling Cell-state Fingerprints Based on Deep Learning Model with Meta-programs of Pan-cancer*，*Genomics, Proteomics & Bioinformatics*，DOI [10.1093/gpbjnl/qzaf123](https://doi.org/10.1093/gpbjnl/qzaf123)。本件补充[折间模型复用与表 S5 分母核查](report-zh.md)。

## 样本阶段和分母

| 位置或阶段 | 可核实规则及计数 |
|---|---|
| 正文 Methods 的单细胞质控 | 按细胞的检测基因数等变量过滤；单位为每细胞检测特征数。 |
| Methods 的 NMF 输入 | 文字记载移除 20 个细胞数 `<100` 的 scRNA-seq datasets，270 个用于 NMF。 |
| 归档 NMF 代码的 CCLE 子集 | 按 `Pool × CellLine` 分池、在九个池中调用 `rm_lowCL(..., min_num=100)`。辅助函数正文写死 `>100`；文字规则与源码在恰为 100 时选留结果相反。 |
| Discussion 的全景概述 | 写明移除细胞数 `<800` 的 samples；文字同段报告 159,372 个细胞、245 个细胞系。 |

两种分母情形分别计算。245 个非空细胞系划分同一批 159,372 个细胞时，每有一组低于 800，至多减少 799 个细胞，故至少 `ceil((245×800−159372)/799)=46` 个低于 800。若改把 270 个 NMF 数据集作为同一批细胞的非空互斥划分，按相同算法需至少 216,000 个，差 56,628 个，最低 71 个组低于 800。

## 指纹与标识

先将列名与 S3 名称统一大写、去除标点，按名称匹配后比较三种公开资源 ID。S3 共 275 个元数据行、264 个标准化名称；S6 共 245 列，242 列按名匹配 S3，194 列可连接完整的 ID 三元组。在完整三元组的 18,721 个无序列对比较中，记录同一三元组的列对为上述 1 对。Sanger 将 `SIDM00683` 与子克隆的 DepMap、Cellosaurus 标识共同列出；作者 R 代码[第 211 行](https://github.com/ZebinWen/Pan-cancer-Cell-Line/blob/9a94474516a37055877e08e9f0d243fc50b2d26b/CellLine_Atlas_Part2.R#L211)将自建批次 CL3 中的 `LNCaP` 设为 `LNCAP` 标签。S3 的组别单位为元数据行；该表用于标识查对。

## 复算

- 双归档字节比较见[归档核验](archive-checks.json)。
- `python3 verify_scope.py`（需 `openpyxl`）→ [scope-checks.json](scope-checks.json)，包括逐个来源 SHA-256、S3/S6 精确坐标及算式。

## 证据边界

两份公开归档锁定已发布源代码；它们均缺少训练用 CSV、实际折划分和权重。保存分支调用在原样执行到该处会报参数错误，表 S5 的实际运行版本仍需作者提供。800 的算式只检验最终总体；若 800 是更早的预筛，后续质控或抽样可使每组低于 800。精确的筛选前后计数及恰好 100 的个案需逐组清单。LNCAP 两列可能对应不同批次的同一克隆，也可能在 S3 把母系写成子克隆；记录冲突本身不判定实物来源或作者意图。按 DOI、门槛、标签和公开讨论/勘误索引查询，结果指向原论文；原创性结论限于这些公开可检索记录。
