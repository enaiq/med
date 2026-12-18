# MCUR1 大鼠研究：第 4 周的 16 条开放场记录也出现在回补实验中

## 核实的问题

1. **补图 S8e 的 16/16 条第 4 周记录，四项指标逐一对应补图 S7d 的两个组。** [作者工作簿](https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM3_ESM.xlsx)中，S8e 的 GFP 组 8 条记录对应 S7d `GFP+mCherry` 组 9 条中的 8 条；S8e 的 `ShMCUR1` 组 8 条对应 S7d `ShMCUR1+mCherry` 组 10 条中的 8 条。每对记录的中心停留时间、中心活动距离、中心穿越次数、总距离均相同，共 **64/64 项**。[逐格对应表](matches.csv)
2. **两处图注赋予这些观测两种分析角色。** [补充材料第 11–14 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM1_ESM.pdf#page=11)：S7b/d 展示敲低与回补的两阶段实验，S7d 列出四个组合组别；S8e 展示敲低后第 2、4、5、6 周的比较，按两个组别标注。第 4 周是两图共用完整数值的观察点。[分组和各周计数](results.json)

## 原始资料与比较规则

Sun 等，*Signal Transduction and Targeted Therapy* 11, 528（2026），[论文 DOI](https://doi.org/10.1038/s41392-026-02985-x)，[PubMed](https://pubmed.ncbi.nlm.nih.gov/43113625/)。[期刊主办方](https://www.nature.com/sigtrans/partner)为四川大学华西医院。[正文](https://pmc.ncbi.nlm.nih.gov/articles/PMC13820792/)用 S7 讨论恢复 MCUR1 后的行为变化，用 S8e 讨论敲低后的持续性。[原刊 PDF 第 12、14 页](https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM1_ESM.pdf#page=12)给出两图组别及图例；图 S7b 的时间轴绘有先后两次处理。

以开放场四项指标的顺序组成一条记录，数值从作者工作簿 XML 作为十进制数读取。按各指标栏的组名及组内行序连结，仅用四项齐全的行。再将 S7d 的全部 39 条记录与 S8e 的全部 61 条完整记录交叉比较，共 **2,379 对**。另外 3 个组内行缺少一项指标，原坐标记在[结果文件](results.json)。匹配到的 16 个四元组各自唯一。[逐一核对脚本](verify.py)

| S8e 观察周 | 四项齐全的记录（两组合计） | 与 S7d 的完整匹配数 |
|---|---:|---:|
| 第 2 周 | 16 | 0 |
| 第 4 周 | 16 | 16 |
| 第 5 周 | 14 | 0 |
| 第 6 周 | 15 | 0 |

这 16 条中的两例：S8e 的 GFP 组第 1 行与 S7d 的 GFP+mCherry 组第 1 行均为 `2.4 秒、0.161 米、3 次、1.832 米`；S8e 的 ShMCUR1 组第 3 行与 S7d 的 ShMCUR1+mCherry 组第 4 行均为 `36.3 秒、1.857 米、11 次、7.718 米`。两组第 4 周中心停留时间均值分别复得 **6.9000 秒、27.6250 秒**，与[补充统计表](https://pmc-oa-opendata.s3.amazonaws.com/PMC13820792.1/41392_2026_2985_MOESM1_ESM.pdf) S8e 项相符。

## 证据用途与复算

汇总两项分析时，宜将 S8e 第 4 周的观测与 S7d 相应两组视为有重叠的数据呈现。确认实验单位的关系，可以对照动物编号、行为测试日期和纳入各组的规则；两个图各自的检验仍以各自设计和样本量为准。

运行 `python verify.py --out check` 即可读取固定版本工作簿并生成两份结果；已有原件可加 `--xlsx 文件名`。源文件字节数、SHA-256、纳入及排除坐标见[复算结果](results.json)。[排重清单](prior-checks.json)记录了 Blacklight、Metascience Observatory 数值复制和随机数导出表、Handmer 调查、Crossref、PubMed、Evidence Guide 及公开网页检索范围。

## 证据边界

这些数值可以来自有意共用的动物、对照或测试记录。工作簿按组排列，没有逐鼠编号，四维数值相同确定的是公开记录重叠，并非动物身份或单独的行为轨迹文件。时点和简写组名的关系需要原始记录说明。此处不能据以判断重复使用是否违反设计、统计结论是否改变或作者动机。公开检索覆盖有限，本报告不主张全球首报。
