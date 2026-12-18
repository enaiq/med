# 鼻咽癌免疫治疗标志物：DIPPER 分组阈值及图表结果的对应差异

## 核实的问题

1. **论文写作 `0.0577`，公开工作簿支持 `0.577%` 这一分组阈值。** [正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11496634/#Sec8)与[补表 10（第 11 页）](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_MOESM1_ESM.pdf#page=11)给两项试验同一临界值 `0.0577`。[工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_MOESM2_ESM.xlsx)的 CONTINUUM 比例栏中位数为 `0.00577`（即 **0.577%**），可复得[图 6c](https://pmc.ncbi.nlm.nih.gov/articles/PMC11496634/#Fig6)低组 125/249。DIPPER 在工作簿百分数栏以 `0.577` 划分得到低组 128/262，两臂为 67、61，逐组吻合图 6d；以印刷值 `0.0577` 作同一栏阈值则得到低组 23/262，两臂为 12、11。[逐组汇总和阈值范围](results.json)
2. **DIPPER 低、高两组的 HR 和 log-rank P 有两个刊载版本。** [图 6d](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_Fig6_HTML.jpg)低组为 **HR 0.31，P=.009**，高组为 **HR 1.24，P=.57**；[补表 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_MOESM1_ESM.pdf#page=11)同样指向图 6d，却列低组 **HR 0.35，P=.016**，高组 **HR 1.19，P=.657**。按作者发布的 262 条随访记录重算，低组 **HR 0.30825，P=.009261**，高组 **HR 1.24063，P=.567847**，均复得正文与图 6d 版本；治疗与高低分组交互检验复得 **P=.019685**。[复算输出](results.json)

## 原始资料与分组

Huang 等，*Signal Transduction and Targeted Therapy*，2024，9:285，[DOI](https://doi.org/10.1038/s41392-024-01988-w)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/39438442/)。[期刊主办方](https://www.nature.com/sigtrans/partner)为四川大学华西医院。本论文是鼻咽癌三期试验 CONTINUUM（[NCT03700476](https://clinicaltrials.gov/study/NCT03700476)）和 DIPPER（[NCT03427827](https://clinicaltrials.gov/study/NCT03427827)）的标志物分析。此处复核基线肿瘤组织 Ki67⁺ Treg 占总 T 细胞的比值，以及按其高低分组的无事件生存（EFS）。

- **CONTINUUM。** 工作簿 `Fig. 5!A3:A251` 载有 249 个基线组织比值；`Fig. 6!F3:I251` 载有两臂、分层、EFS 事件和随访时间。中位数 `0.00577` 对应 125 低、124 高；比例栏最大值为 `0.05733`。与 125 人低组相容的比例阈值区间为 `[0.00577, 0.00578)`，其中低组定义为小于或等于阈值。
- **DIPPER。** `Fig. S11!A3:C264` 载有按两臂划分的标志物数值；`Fig. 6!L3:O264` 载有图 6d 相应生存记录。按两臂低组人数分别为 67 和 61 反推，共同阈值区间为 `[0.573778, 0.582201)`（区间端点此处取近似；见 [JSON](results.json)）。`0.577` 落在两臂共同区间；128/262 为 48.85%，与补表所写的约第 49 百分位吻合。按印刷值 `0.0577` 直接读成比例，再换算为 `5.77%`，则 DIPPER 的低组计为 261/262。[原件与计算](results.json)

| 第 0 月人数 | 图 6d 低组 | `0.0577` 施于 DIPPER 百分数栏 | `0.577` 施于 DIPPER 百分数栏 |
|---|---:|---:|---:|
| aPD1 | 67 | 12 | 67 |
| 观察 | 61 | 11 | 61 |
| 合计 | 128 | 23 | 128 |

## 生存结果复算

按[原文统计方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC11496634/)分别对两亚组做以治疗为单一协变量的 Cox 回归，使用 Efron 并列事件处理、Wald 95% CI 和双侧 log-rank 检验。另在全队列 Cox 模型中加入治疗、标志物高低分组和两者的乘积，用 Wald 检验复算交互。将并列事件改为 Breslow 时，DIPPER 低组和高组 HR 仍约为 0.308、1.241。[完整算法与结果](verify.py)

| 试验与分组 | 治疗组事件/人数 | 对照组事件/人数 | 复算治疗 HR（95% CI） | 复算 log-rank P |
|---|---:|---:|---:|---:|
| CONTINUUM，低 | 3/60 | 13/65 | 0.2246（0.0640–0.7885） | .010674 |
| CONTINUUM，高 | 16/68 | 14/56 | 0.9882（0.4823–2.0248） | .972892 |
| DIPPER，低 | 6/67 | 16/61 | 0.3082（0.1206–0.7880） | .009261 |
| DIPPER，高 | 15/64 | 13/70 | 1.2406（0.5899–2.6091） | .567847 |

作为同一数据重复呈现的正对照，按治疗臂匹配图 6c/d 与补图 S12a–d 的“分层、事件、随访时间”三元组并保留重复次数，两处共 **511/511** 条相符。它们分别按分层和按治疗臂展示同一批记录。[匹配计数](results.json)

## 复现与排重

安装 `openpyxl`、`numpy`、`scipy` 后运行 `python verify.py --output results.json`；已有[固定版本工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC11496634.1/41392_2024_1988_MOESM2_ESM.xlsx)可用 `--xlsx 文件名`。脚本校验作者工作簿 SHA-256，仅输出汇总；原版图 6 和补件的定位与字节指纹也载于[复算输出](results.json)。[查重和更正记录](prior-checks.json)列出 Blacklight、Metascience Observatory、Handmer、Crossref、PubMed 及公开网页检索范围。

## 证据边界

工作簿采用两种数值尺度。两臂人数和正文中位数共同支持 `0.577%` 的十倍小数位解释；公开工作簿各分析区没有可供比对的共同病人编号，因此人数复得并不证明每位参与者的分组身份或阈值代码。DIPPER 的补表与正文方向一致，哪一分析版本生成补表需查原程序及数据冻结记录。本次核查不否定两项试验的总体结论，也不认定作者动机。公开检索覆盖有限，不主张全球首报。
