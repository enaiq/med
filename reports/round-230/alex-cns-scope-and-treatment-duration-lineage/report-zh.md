# ALEX：缓解时长标签与脑转移亚组的分母

## 核实的问题

1. **《协和医学杂志》的 28.1／10.8 月对应中位治疗持续时间；同段 HR 0.45 低于区间下限 0.47。** [李国雨、何明，2021，§1.1](https://xhyxzz.pumch.cn/article/doi/10.3969/j.issn.1674-9081.2020.00.019)把这对中位数列为缓解持续时间（mDOR），并列 **0.45［0.47，0.68］**。[Mok 等正式更新](https://www.annalsofoncology.org/article/S0923-7534%2820%2939796-9/fulltext)将同一对数字列作中位治疗持续时间；[段引 ASCO 2020 作者摘要](https://ascopubs.org/doi/10.1200/JCO.2020.38.15_suppl.9518)的安全性结果亦明列这一角色。
2. **《中国肺癌杂志》脑转移亚组句中的 9.4%／41.4% 对应全随机人群。** [刊页722的 ALEX 段](https://pmc.ncbi.nlm.nih.gov/articles/PMC6885421/)在脑转移亚组句中同时列这对进展率及 **27.7／7.4 月**。[ALEX 首报](https://www.nejm.org/doi/abs/10.1056/NEJMoa1704795)和[加拿大审评表8](https://www.cda-amc.ca/sites/default/files/pcodr/pcodr_alectinib_alecensaro_nsclc_1stln_fn_cgr.pdf#page=61)中，前一对是全组 **152／151 人**的 12 月 CNS 累积进展率；[Gadgeel 正式分析](https://doi.org/10.1093/annonc/mdy405)中，基线 CNS 转移者为 **16.0%／58.3%**（64／58 人）。**27.7／7.4 月**则是该基线亚层的研究者评估全身无进展生存期。[申办方原始汇总](https://www.roche.com/investors/updates/inv-update-2018-08-20)。

## 同源对照

ALEX（NCT02075840）纳入≥18岁患者；下列两臂依次为阿来替尼／克唑替尼。

| 分析层 | 人数 | 12 月 CNS 累积进展 |
| --- | ---: | ---: |
| 全随机 | 152／151 | 9.4%／41.4% |
| 基线有 CNS 转移 | 64／58 | 16.0%／58.3% |
| 基线无 CNS 转移 | 88／93 | 4.6%／31.5% |

全身无进展生存另有首报 12 月全组数字 **68.4%／48.7%**；《协和医学杂志》同段的 5 年总生存 **62.5%／45.5%** 对应 Mok 更新。[《循证医学》原刊的全人群标注](https://www.jebm.cn/fileXZYX/journal/article/xzyx/html/2019/1671-5144-19-4-225.html)；[Mok 结果](https://www.annalsofoncology.org/article/S0923-7534%2820%2939796-9/fulltext)。运行 `node verify.mjs` 核对字段、人数与印刷舍入边界；精确位置见 [出处](sources.md)。

## 证据边界

国内 HR 与区间只核刊印值。不推断正确的缓解持续时间、表述成因或作者意图，不以全组累计发生率重估亚组。已有不同英文更正与相邻试验见 [查重记录](prior.json)。
