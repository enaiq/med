# 公开出处、定位与复算输入

| 标签 | 正式公开来源 | 使用范围与落点 |
|:--|:--|:--|
| CN-1 | 杨等，《临床泌尿外科杂志》2024;39(7):571起，DOI [10.13201/j.issn.1001-1420.2024.07.002](https://lcmw.whuhzzs.com/article/doi/10.13201/j.issn.1001-1420.2024.07.002)；[正式PDF](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-7-571.pdf) | [印573页](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-7-571.pdf#page=3) §1.3分位表示与Cox、表1三组分档、§2.2正文；[印574页](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-7-571.pdf#page=4) 表2同三时点、§2.5中70与30；[印575页](https://lcmw.whuhzzs.com/data/article/lcmw/preview/pdf/lcmnwkzz-39-7-571.pdf#page=5) 表4、5与讨论，[3]，[17]，[26]见末尾书目。仅读取原刊公开文字和数字表。 |
| CN-1a | Sasaki等 *Medical Sciences* 2021，DOI [10.3390/medsci9020024](https://pubmed.ncbi.nlm.nih.gov/33918590/) | CN-1书目[3]。正式摘要的根治术前治疗、研究类型；不用于疗效估算。CN-1书目[17]的指南身份可从原目录核对。 |
| US-1 | Pollack等 *The Lancet* 2022;399:1886–1901，DOI [10.1016/S0140-6736(21)01790-6](https://www.sciencedirect.com/science/article/pii/S0140673621017906)；[UC学术档案公开作者稿§Results，第8页](https://escholarship.org/content/qt8j15f39r/qt8j15f39r_noSplash_12f08af1b9f7053e1075b1f81ef0d8bb.pdf#page=8) | CN-1书目[26]。三组随机及合格流量，期中与最终FFP，组差10.4/16.5/6.1及对应标准误。 |
| US-1a | [NRG Oncology：RTOG 0534正式试验记录](https://www.nrgoncology.org/Clinical-Trials/Protocol/rtog-0534/)，NCT00567580 | Primary Objective：生化失败、临床失败、任何原因死亡；核预设主要终点名称。 |
| US-2 | [The ASCO Post，2022-05-17刊文](https://ascopost.com/articles/2022/05-may/addition-of-adt-and-pelvic-lymph-node-radiotherapy-to-salvage-prostate-bed-radiotherapy-after-prostatectomy/) | Results：五年70.9/81.3/87.4；分别标作2–1为16.5、3–1为10.4、3–2为6.1；分析分母和原文对应。 |
| CN-2 | 《中国癌症杂志》2026前列腺癌指南 [10.19401/j.cnki.1007-3639.2026.09.010](https://www.china-oncology.com/zh/article/doi/10.19401/j.cnki.1007-3639.2026.09.010/) | §4.3.2，印937页，SPPORT的三组五年数及PFS命名。R155及R42同一指南的其它小节已办，本文核其不同的终点。 |

## 复核

```sh
python3 verify.py > /tmp/r171-results.json
diff -u results.json /tmp/r171-results.json
python3 verify_prior.py PATH_TO_TWO_PUBLIC_BIBLIOGRAPHIC_CSVS
```

`verify.py` 使用Python标准库，读 `source-values.json` 中公开印值，依次输出九种样本分位秩、三分层、配对边际、百分比、末位放宽的Cox区间检查，以及SPPORT组差和样本流向。复算配对仅为可行的合成边际；不涉及实际个体资料。

`prior.json` 固定库基线、检索式、实际实读邻篇、已有公开披露和所核两份书目CSV的目录；脚本仅搜索元数据中的DOI、题名和原始落点。两份公开书目原档供独立读者选择自行获取。未获取的材料或未索引的评论均不在排查覆盖内。
