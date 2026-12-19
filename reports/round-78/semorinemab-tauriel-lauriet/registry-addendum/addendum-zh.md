# R78 补证｜Semorinemab Ⅱ期阶段标注所配登记为Ⅰ期

## 发现

1. 《中国药科大学学报》2024 年第 55 卷第 6 期，穆峣等《阿尔茨海默病药物研发最新进展》表 3（刊页 819、PDF 第 4 页）将 RO7105705 的“研发阶段”列为“Ⅱ期临床(失败)”，同一行的唯一“NCT编号”是 **NCT02820896**。该登记为 **Ⅰ期、实际登记入组 74 人**，登记主要结局属于安全评价。Semorinemab 的 TAURIEL 与 LAURIET 两个Ⅱ期试验分别为 **NCT03289143（457 人）**、**NCT03828747（272 人）**，分别评价 73 周 CDR-SB 和 49/61 周 ADAS-Cog11、ADCS-ADL。见[期刊公开原页表 3](https://jcpu.cpu.edu.cn/cn/article/doi/10.11665/j.issn.1000-5048.2024010202)、[刊版 PDF 第 4 页](https://jcpu.cpu.edu.cn/fileZGYKDX/journal/article/zgykdx/2024/6/2024010202.pdf#page=4)、[Ⅰ期登记](https://clinicaltrials.gov/study/NCT02820896)、[TAURIEL 登记](https://clinicaltrials.gov/study/NCT03289143)、[LAURIET 登记](https://clinicaltrials.gov/study/NCT03828747)及[LAURIET 原文引言](https://doi.org/10.1212/WNL.0000000000207663)。
2. 同表另七行的登记阶段均涵盖期刊阶段，RO7105705 为唯一跨期配号行。美国与欧盟的 TAURIEL 结果登记在 2021 年 1 月 15 日截止口径下，第三臂不良事件率均为 **94.7%（132 人，整数复算为 125 例）**；[JAMA Neurology 原文表 2](https://doi.org/10.1001/jamaneurol.2022.1375) 的该臂同名结果为 **124/132，93.9%**。见[欧盟试验登记 2017-001800-31 结果页安全结局](https://www.clinicaltrialsregister.eu/ctr-search/trial/2017-001800-31/results)与[美国结果登记](https://clinicaltrials.gov/study/NCT03289143?tab=results)。

## 同表正对照

| 期刊表 3 的药物 | NCT编号 | 表列阶段 | 该编号登记阶段 |
|---|---|---|---|
| ACI-35 | NCT04445831 | Ⅱ | Ⅰ/Ⅱ |
| AADvac-1 | NCT02579252 | Ⅱ | Ⅱ |
| JNJ-63733657 | NCT04619420 | Ⅱ | Ⅱ |
| RO7105705 | NCT02820896 | Ⅱ（失败） | Ⅰ |
| UCB0107 | NCT04867616 | Ⅱ | Ⅱ |
| PNT001 | NCT04096287 | Ⅰ | Ⅰ |
| E2814 | NCT04971733 | Ⅰb/Ⅱa | Ⅰ/Ⅱ |
| LU AF87908 | NCT04149860 | Ⅰ | Ⅰ |

## 复核

- `python3 verify.py` 从期刊 HTML 中公开的 `article_meta_data` 提取表 3 的列与行，从十个登记记录取期数。其中 `Ⅱ` 可匹配 `Ⅰ/Ⅱ`；若表列同时有两期，则登记须覆盖两期。下载文件地址、字节 SHA-256 和登记更新时间列在 [results.json](results.json)。缓存重跑：`python3 verify.py --cache <公开原件目录>`。
- 出版 PDF（10 页）SHA-256：`6f64734c013b9766f5790180cce4a3c7211db2d4fcbd086367055f324153be04`。按 `pdftoppm -f 4 -l 4 -singlefile -r 130 -png 原刊.pdf 刊页819` 渲染；第四数据行的阶段和登记号位于同一基线。期刊网页 HTML 的表 3 提供独立抽取方式。
- 排重范围：以 DOI、表号、RO7105705、NCT02820896 组合检索原刊勘误、PubPeer、Blacklight 与既有 Med 报告（2026-12-19 UTC）。该具体配号问题以本次原版核对记录为准。

## 解读边界

“研发阶段”可以描述药物项目当时达到的最高阶段；即使如此，行内的唯一编号也无法定位该Ⅱ期结果。本项记录的是表格的阶段与试验编号之间的关系，不推断编写过程或研究者意图。欧盟与美国登记可能共享申办方原始数据；一致的登记数值不是第三份独立患者数据。登记与原刊的统计截止、事件清理、纳入规则可能有别。两项Ⅱ期试验的不同人群和各自的疗效结果按主报告分开解释。
