# CALGB 30610／RTOG 0538：两份会议报道的组别配对与生活质量时点

## 已核实的刊载差异

1. **同场会议的两份报道把相同的两组 2 年、5 年生存率反向归组。** 《肿瘤瞭望》2021 年 7 月对 ASCO 摘要 **8505** 的报道给 A 组 **56%、34%**，B 组 **58%、29%**；IASLC 的 ILCN 2021 年 6 月报道同场发言，把 **58%、29%** 列给 A 组、**56%、34%** 列给 B 组。A、B 对应两文的 QD、BID 组名。[《肿瘤瞭望》首段][CN21]；[ILCN 的摘要号与生存率段][ILCN]。
2. **医脉通的 2026.V2 指南资讯把生活质量概括为「常规组生活质量评分更好」。** 该句省略量表与时点。作者的 CALGB 70702 生活质量子研究有 **417 名参与者**，将第 12 周列为主要时点。同一分量表 **FACT-L TOI** 的相对基线变化，A／B 组第 3 周为 **−2.9／−7.6**，第 12 周为 **−7.6／−2.8**；A−B 从 **+4.7** 转为 **−4.8** 分。[医脉通，放疗分割方式小节][MED]；[作者正式摘要，Methods／Results][QOL]。

## 版本对照

医脉通所列中位总生存 **30.5／28.5 月**、HR **0.94［0.75–1.17］**、**P=.591** 与 ILCN 所报 2021 年会议版本一致。2023 年 JCO 正式论文报告 **30.1／28.5 月**、HR **0.94［0.76–1.17］**、**P=.594**；分析人数 A／B 为 **325／313**，合计 **638**。梅斯医学的 2023 年原刊转述核对为同一新版。[医脉通][MED]；[2021 年会议报道][ILCN]；[JCO 首篇完整报告，Results][JCO]；[梅斯医学该次转述][CN23]。

## 复核范围

试验登记为 `NCT00632853`，[历史登记 Eligibility][CT] 列最低年龄 18 岁。会议两份资讯的归组对读限于各自刊字，原会议版本的正确归组另待原件确证。生活质量差额只对应上述分量表与时点；417 指子研究参与人数。固定审阅树、公开先例检索与证源位置见 [evidence.json](evidence.json)。本轮范围为出版与转述字段；个人资料、临床实施和意图均在范围之外。复算：`python3 verify_calgb30610.py`。

[CN21]: https://www.ioncol.com/article/NewsInfo.aspx?id=6587
[ILCN]: https://www.ilcn.org/high-dose-once-daily-thoracic-radiotherapy-did-not-improve-os-in-limited-stage-sclc/
[MED]: https://guide.medlive.cn/guideline/36379
[QOL]: https://researchconnect.upstate.edu/en/publications/quality-of-life-outcomes-in-patients-participating-in-the-calgb-3/
[JCO]: https://pubmed.ncbi.nlm.nih.gov/36623230/
[CN23]: https://www.medsci.cn/article/show_article.do?id=6661e556536e
[CT]: https://clinicaltrials.gov/study/NCT00632853?a=114&tab=history
